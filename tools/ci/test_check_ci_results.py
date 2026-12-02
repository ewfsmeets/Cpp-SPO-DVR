"""Tests of check_ci_results.py (tools/ci/; ctest CiResults.*), the check of the CI's test results.

Each test writes a test list (as ctest --show-only=json-v1), an expected-skips file and JUnit files (as
ctest --output-junit) into its scratch directory `work`, runs the tool on them and checks its exit
status, its finding lines and their count:
  test_passing_set          every listed test ran once, the one skip is expected: OK
  test_missing_test         a listed test in no JUnit file: one finding
  test_test_in_two_shards   a test in two JUnit files: one finding naming both files
  test_unexpected_skip      a skip not in the expected skips: one finding
  test_stale_expected_skip  an expected skip that ran: one finding
  test_failed_and_disabled  a failed and a disabled test: two findings
  test_not_run_for_another_reason  a failed fixture and a test program that was not built: two findings
  test_unlisted_test        a JUnit test that is not in the test list: one finding
  test_refusals             an empty JUnit file, a broken one, a test list without tests and a bad
                            expected-skips row: each refused ("error:", exit 1)
  test_arguments            a missing --test-list or JUnit file: exit 2
Usage: uv run python -I -B -m pytest -c tools/ci/pytest.ini --rootdir=tools/ci tools/ci
Environment: none read. Run time: about a second.
Docs: docs/CONTRIBUTING.md, section "Continuous integration".
"""

import json
import subprocess
import sys
from pathlib import Path

TOOL = Path(__file__).resolve().parent / "check_ci_results.py"
TESTS = ["Suite.A", "Suite.B", "Gate.Long"]
SKIP = ("notrun", "SKIP_REGULAR_EXPRESSION_MATCHED")
RUN = ("run", "")


def write_test_list(work, names):
    """A test list as ctest --show-only=json-v1 writes it (only the fields the tool reads)."""
    path = work / "tests.json"
    path.write_text(json.dumps({"kind": "ctestInfo", "tests": [{"name": name} for name in names]}), encoding="utf-8")
    return path


def write_skips(work, names):
    """An expected-skips file with a comment, the header row and one row per name."""
    rows = "".join(f"{name}\tskips without SPODVR_LONG_TESTS\n" for name in names)
    path = work / "expected_skips.tsv"
    path.write_text("# expected skips\ntest\treason\n" + rows, encoding="utf-8")
    return path


def write_junit(work, name, cases):
    """A JUnit file as ctest --output-junit writes it; cases: {test name: (status, skipped message)}."""
    lines = ['<?xml version="1.0" encoding="UTF-8"?>', f'<testsuite name="(empty)" tests="{len(cases)}">']
    for test, (status, message) in cases.items():
        lines.append(f'<testcase name="{test}" classname="{test}" time="0.1" status="{status}">')
        if status in ("notrun", "disabled"):
            lines.append(f'<skipped message="{message}"/>')
        if status == "fail":
            lines.append('<failure message="Failed"/>')
        lines.append("<system-out>output</system-out></testcase>")
    lines.append("</testsuite>")
    path = work / f"junit-{name}.xml"
    path.write_text("\n".join(lines), encoding="utf-8")
    return path


def run_tool(work, junit_files, tests=TESTS, skips=("Gate.Long",)):
    """Runs the tool; returns (exit status, output lines)."""
    command = [sys.executable, "-I", "-B", str(TOOL)]
    command += ["--test-list", str(write_test_list(work, tests)), "--expected-skips", str(write_skips(work, skips))]
    command += [str(path) for path in junit_files]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    return result.returncode, (result.stdout + result.stderr).splitlines()


def assert_findings(status, lines, count, *expected):
    """Exit 1, the FAILED line with `count`, and each expected text in some line."""
    assert status == 1, lines
    assert lines[-1] == f"FAILED: {count} findings", lines
    assert len(lines) == count + 1, lines
    for text in expected:
        assert any(text in line for line in lines), (text, lines)


def two_shards(work):
    """The passing set: Suite.A and Suite.B in one file, the expected skip in another."""
    return [
        write_junit(work, "quick", {"Suite.A": RUN, "Suite.B": RUN}),
        write_junit(work, "gates", {"Gate.Long": SKIP}),
    ]


def test_passing_set(work):
    status, lines = run_tool(work, two_shards(work))
    assert status == 0, lines
    assert lines == ["OK: 3 tests in 2 JUnit files, each run once; 1 skipped as expected"]


def test_missing_test(work):
    files = [write_junit(work, "quick", {"Suite.A": RUN}), write_junit(work, "gates", {"Gate.Long": SKIP})]
    status, lines = run_tool(work, files)
    assert_findings(status, lines, 1, "not run in any shard: Suite.B")


def test_test_in_two_shards(work):
    files = [*two_shards(work), write_junit(work, "again", {"Suite.B": RUN})]
    status, lines = run_tool(work, files)
    assert_findings(status, lines, 1, "run in 2 shards: Suite.B", "junit-quick.xml", "junit-again.xml")


def test_unexpected_skip(work):
    files = [
        write_junit(work, "quick", {"Suite.A": RUN, "Suite.B": SKIP}),
        write_junit(work, "gates", {"Gate.Long": SKIP}),
    ]
    status, lines = run_tool(work, files)
    assert_findings(status, lines, 1, "skipped, but not in the expected skips: Suite.B")


def test_stale_expected_skip(work):
    files = [
        write_junit(work, "quick", {"Suite.A": RUN, "Suite.B": RUN}),
        write_junit(work, "gates", {"Gate.Long": RUN}),
    ]
    status, lines = run_tool(work, files)
    assert_findings(status, lines, 1, "expected to skip, but did not (delete the row if that is right): Gate.Long")


def test_failed_and_disabled(work):
    files = [
        write_junit(work, "quick", {"Suite.A": ("fail", ""), "Suite.B": ("disabled", "Disabled")}),
        write_junit(work, "gates", {"Gate.Long": SKIP}),
    ]
    status, lines = run_tool(work, files)
    assert_findings(status, lines, 2, "fail: Suite.A", "disabled: Suite.B")


def test_not_run_for_another_reason(work):
    cases = {"Suite.A": ("notrun", "Fixture dependency failed"), "Suite.B": ("notrun", "Unable to find executable")}
    files = [write_junit(work, "quick", cases), write_junit(work, "gates", {"Gate.Long": SKIP})]
    status, lines = run_tool(work, files)
    assert_findings(
        status,
        lines,
        2,
        "did not run (Fixture dependency failed): Suite.A",
        "did not run (Unable to find executable): Suite.B",
    )


def test_unlisted_test(work):
    files = [*two_shards(work), write_junit(work, "extra", {"Suite.C": RUN})]
    status, lines = run_tool(work, files)
    assert_findings(status, lines, 1, "not in the test list: Suite.C")


def test_refusals(work):
    empty = work / "junit-empty.xml"
    empty.write_text('<?xml version="1.0"?><testsuite name="(empty)" tests="0"></testsuite>', encoding="utf-8")
    status, lines = run_tool(work, [*two_shards(work), empty])
    assert status == 1 and lines[0].startswith("error:") and "holds no test case" in lines[0], lines

    broken = work / "junit-broken.xml"
    broken.write_text("<testsuite><testcase", encoding="utf-8")
    status, lines = run_tool(work, [*two_shards(work), broken])
    assert status == 1 and lines[0].startswith("error:") and "junit-broken.xml" in lines[0], lines

    status, lines = run_tool(work, two_shards(work), tests=[])
    assert status == 1 and lines[0].startswith("error:") and "lists no tests" in lines[0], lines

    status, lines = run_tool(work, two_shards(work), skips=("Gate.Long\twith\ttabs",))
    assert status == 1 and lines[0].startswith("error:") and "expected_skips.tsv:3" in lines[0], lines


def test_arguments(work):
    junit = two_shards(work)[0]
    command = [sys.executable, "-I", "-B", str(TOOL), "--expected-skips", str(write_skips(work, [])), str(junit)]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    assert result.returncode == 2 and "--test-list" in result.stderr, result.stderr

    command = [sys.executable, "-I", "-B", str(TOOL), "--test-list", str(write_test_list(work, TESTS))]
    command += ["--expected-skips", str(write_skips(work, []))]
    result = subprocess.run(command, capture_output=True, text=True, check=False)
    assert result.returncode == 2 and "junit" in result.stderr, result.stderr
