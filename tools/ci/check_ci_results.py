#!/usr/bin/env python3
"""Checks the test results of the GitHub CI (.github/workflows/ci.yml) as a whole: every ctest test of
the build ran in exactly one shard (tools/ci/run_test_shard.sh), passed or was skipped, and the skipped
tests are exactly those listed in tools/ci/expected_skips.tsv. A gate whose Fortran reference file is
missing skips and looks green in ctest; here it fails.

Usage: python3 -I -B tools/ci/check_ci_results.py --test-list TESTS.json --expected-skips SKIPS.tsv JUNIT...
  TESTS.json  ctest --show-only=json-v1 of the build (every registered test)
  SKIPS.tsv   the expected skips: test<TAB>reason per line, '#' comment lines, a header row "test<TAB>reason"
  JUNIT       the ctest --output-junit files of all shards
Output: one line per finding, then "OK: ..." or "FAILED: <n> findings".
  Findings: a test that ran in no shard or in several, failed, did not run for a reason other than a
  skip (a fixture that failed, a test program that was not built), is disabled, or is not in the test
  list; a skip that is not expected; an expected skip that did not happen (a stale row, delete it).
Exit status: 0 no finding, 1 findings, or refused ("error: <what>; <fix>": an unreadable or empty
  file, a malformed row), 2 bad arguments.
Environment: none read. Run time: well under a second.
Docs: docs/CONTRIBUTING.md, section "Continuous integration".
"""

import argparse
import json
import sys
import xml.etree.ElementTree as ElementTree
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

# ctest's JUnit status of a test that did not run, and the message of a test skipped by the
# SKIP_REGULAR_EXPRESSION that gtest_discover_tests sets ("[  SKIPPED ]"); other messages of a test that
# did not run name another reason ("Fixture dependency failed", "Unable to find executable").
NOT_RUN = "notrun"
SKIP_MESSAGE_PREFIX = "SKIP_"
SKIPS_HEADER = ("test", "reason")


class Refusal(Exception):
    """An input that cannot be checked, printed as "error: <what>; <fix>" with exit status 1."""


@dataclass(frozen=True, kw_only=True)
class TestResult:
    """One test case of a JUnit file: its name, ctest's status (run, fail, notrun, disabled), the
    message of a test that did not run, and the file it came from."""

    name: str
    status: str
    message: str
    source: str


def read_test_list(path):
    """The names of every test of `ctest --show-only=json-v1`."""
    try:
        tests = json.loads(Path(path).read_text(encoding="utf-8"))["tests"]
        names = [test["name"] for test in tests]
    except (OSError, ValueError, KeyError, TypeError) as error:
        raise Refusal(f"{path}: {error}; give the output of ctest --show-only=json-v1") from error
    if not names:
        raise Refusal(f"{path} lists no tests; give the output of ctest --show-only=json-v1 of a build with tests")
    return names


def read_expected_skips(path):
    """The test names of the expected-skips file (test<TAB>reason; '#' comments; a header row)."""
    try:
        lines = Path(path).read_text(encoding="utf-8").splitlines()
    except OSError as error:
        raise Refusal(f"{path}: {error}; give tools/ci/expected_skips.tsv") from error
    names = []
    for number, line in enumerate(lines, start=1):
        if not line.strip() or line.startswith("#"):
            continue
        cells = line.split("\t")
        if len(cells) != 2 or not all(cell.strip() for cell in cells):
            raise Refusal(f"{path}:{number}: not two non-empty tab-separated cells; write test<TAB>reason")
        if tuple(cells) != SKIPS_HEADER:
            names.append(cells[0])
    return names


def read_junit(path):
    """The test cases of one ctest JUnit file. The standard library's parser suffices: the files are
    ctest's own output of the same CI run (whoever could plant one could edit this script too), and
    Python's expat neither resolves external entities nor allows unbounded entity expansion."""
    try:
        root = ElementTree.parse(path).getroot()
    except (OSError, ElementTree.ParseError) as error:
        raise Refusal(f"{path}: {error}; give the files of ctest --output-junit") from error
    results = []
    for case in root.iter("testcase"):
        skipped = case.find("skipped")
        message = skipped.get("message", "") if skipped is not None else ""
        results.append(
            TestResult(name=case.get("name", ""), status=case.get("status", ""), message=message, source=str(path))
        )
    if not results:
        raise Refusal(f"{path} holds no test case; check that its ctest call selected tests")
    return results


def findings(test_names, expected_skips, results):
    """One line per finding (see the module documentation), in a fixed order."""
    lines = []
    runs = defaultdict(list)
    for result in results:
        runs[result.name].append(result)
    listed = set(test_names)

    for name in test_names:
        if name not in runs:
            lines.append(f"not run in any shard: {name}")
        elif len(runs[name]) > 1:
            sources = ", ".join(result.source for result in runs[name])
            lines.append(f"run in {len(runs[name])} shards: {name} ({sources})")
    for name in sorted(set(runs) - listed):
        lines.append(f"not in the test list: {name}")

    skipped = set()
    for result in results:
        if result.status == "run":
            continue
        if result.status == NOT_RUN and result.message.startswith(SKIP_MESSAGE_PREFIX):
            skipped.add(result.name)
        elif result.status == NOT_RUN:
            lines.append(f"did not run ({result.message or 'no reason given'}): {result.name}")
        else:
            lines.append(f"{result.status}: {result.name}")

    expected = set(expected_skips)
    for name in sorted(skipped - expected):
        lines.append(f"skipped, but not in the expected skips: {name}")
    for name in sorted(expected - skipped):
        lines.append(f"expected to skip, but did not (delete the row if that is right): {name}")
    return lines


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--test-list", required=True, type=Path, help="ctest --show-only=json-v1 of the build")
    parser.add_argument("--expected-skips", required=True, type=Path, help="tools/ci/expected_skips.tsv")
    parser.add_argument("junit", nargs="+", type=Path, help="the ctest --output-junit files of all shards")
    args = parser.parse_args(argv)
    try:
        test_names = read_test_list(args.test_list)
        expected_skips = read_expected_skips(args.expected_skips)
        results = [result for path in args.junit for result in read_junit(path)]
    except Refusal as refusal:
        print(f"error: {refusal}")
        return 1
    lines = findings(test_names, expected_skips, results)
    for line in lines:
        print(line)
    if lines:
        print(f"FAILED: {len(lines)} findings")
        return 1
    print(
        f"OK: {len(test_names)} tests in {len(args.junit)} JUnit files, each run once; "
        f"{len(expected_skips)} skipped as expected"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
