"""Tests of morph_file.py (ctest FortranReference.MorphFile*), run as a program on files in the scratch directory
`work`:
  test_lines      the count line and one line per term: integers as integers, reals as the shortest decimal of the
                  double (an integer value of a real field becomes a real); PESMorphingMode "Fortran" accepted;
                  every committed input.json with PESMorphing reads
  test_refusals   not JSON (also a comment), not an object, no PESMorphing, an empty list, a term that is not an
                  object, a missing field, an unknown field, an index 1.0, a bool index, a real that is a string or
                  NaN, PESMorphingMode "Corrected": exit 1 with "error: <what>; <fix>" and no output file; an
                  output that cannot be written: exit 1 with its error; a bad command line: exit 2

Usage: uv run python -I -B -m pytest -c tools/fortran_reference/pytest.ini \
           --rootdir=tools/fortran_reference tools/fortran_reference/test_morph_file.py
Environment: none read. Run time: under a second. Docs: tools/fortran_reference/README.md.
"""

import json
import re
import subprocess
import sys
from pathlib import Path

import pytest

TOOLS_DIR = Path(__file__).resolve().parent
MORPH_FILE = TOOLS_DIR / "morph_file.py"
REFERENCE = TOOLS_DIR.parents[1] / "tests" / "reference"

TERM = {"n": 1, "m": 0, "J": 2, "mJ": 0, "maxZ": 3.0, "wdthZ": 0.5, "maxR": 1.5, "wdthR": 0.3, "cons": 0, "eps": 0.002}


def run(*arguments: object) -> tuple[int, str, str]:
    """(exit status, stdout, stderr) of morph_file.py with arguments."""
    result = subprocess.run(
        [sys.executable, "-I", "-B", str(MORPH_FILE), *map(str, arguments)], capture_output=True, text=True
    )
    return result.returncode, result.stdout, result.stderr


def input_file(work: Path, text: str) -> Path:
    """An input.json with the given text."""
    path = work / "input.json"
    path.write_text(text, encoding="utf-8")
    return path


def test_lines(work: Path) -> None:
    """Two terms: the count, then the integers as written and the reals as the shortest decimals (0.1 + 0.2 keeps
    its 17 digits); every committed input.json with PESMorphing reads."""
    second = dict(TERM, n=0, J=4, mJ=3, maxZ=0.1 + 0.2, cons=-0.02, eps=1e-05)
    path = input_file(work, json.dumps({"Title": "x", "PESMorphingMode": "Fortran", "PESMorphing": [TERM, second]}))
    output = work / "pesmorphparameters.dat"
    assert run(path, output) == (0, "", "")
    expected = "2\n1 0 2 0 3.0 0.5 1.5 0.3 0.0 0.002\n0 0 4 3 0.30000000000000004 0.5 1.5 0.3 -0.02 1e-05\n"
    assert output.read_text(encoding="utf-8") == expected
    committed = [
        file for file in sorted(REFERENCE.glob("*/input.json")) if "PESMorphing" in json.loads(file.read_text())
    ]
    for file in committed:
        status, _, err = run(file, work / f"{file.parent.name}.dat")
        assert status == 0, f"{file}: {err}"


def expect_refusal(work: Path, pattern: str, text: str) -> None:
    """morph_file.py exits 1 on an input.json with text, with "error: <what>; <fix>" matching pattern, and writes
    no output."""
    output = work / "refused.dat"
    status, _, err = run(input_file(work, text), output)
    if status != 1 or not re.search(rf"^error: .*{pattern}.*; [a-z]", err, re.MULTILINE):
        pytest.fail(f"exit {status}, no refusal matching {pattern!r}: {err}")
    assert not output.exists(), "a refused input wrote an output file"


def with_term(**changes: object) -> str:
    """An input.json text whose one term is TERM with changes (a value None removes the field)."""
    term = {key: value for key, value in dict(TERM, **changes).items() if value is not None}
    return json.dumps({"PESMorphing": [term]})


def test_refusals(work: Path) -> None:
    """Each refusal fires with its message; a bad command line exits 2."""
    expect_refusal(work, "is not a readable JSON file", '{"PESMorphing": [')
    expect_refusal(work, "is not a readable JSON file", '// a comment\n{"PESMorphing": []}')
    expect_refusal(work, "is not a JSON object", "[1, 2]")
    expect_refusal(work, "has no list of PESMorphing terms", '{"Title": "x"}')
    expect_refusal(work, "has no list of PESMorphing terms", '{"PESMorphing": []}')
    expect_refusal(work, "term 1 is not an object", '{"PESMorphing": [[1, 0, 2]]}')
    expect_refusal(work, "term 1 has no wdthR, eps", with_term(wdthR=None, eps=None))
    expect_refusal(work, "term 1 has the unknown field mj", with_term(mj=0))
    expect_refusal(work, "term 1: J = 2.0 is not an integer", with_term(J=2.0))
    expect_refusal(work, "term 1: n = True is not an integer", with_term(n=True))
    expect_refusal(work, "term 1: maxZ = '3.0' is not a finite number", with_term(maxZ="3.0"))
    expect_refusal(work, "term 1: eps = nan is not a finite number", with_term(eps=float("nan")))
    expect_refusal(work, "term 1: cons = False is not a finite number", with_term(cons=False))
    text = json.dumps({"PESMorphingMode": "Corrected", "PESMorphing": [TERM]})
    expect_refusal(work, "PESMorphingMode is 'Corrected'", text)
    status, _, err = run(input_file(work, with_term()), work / "missing" / "pesmorphparameters.dat")
    assert status == 1 and re.search(r"^error: cannot write .*; name a writable path", err, re.MULTILINE), err
    assert run()[0] == 2
    assert run(work / "input.json")[0] == 2
