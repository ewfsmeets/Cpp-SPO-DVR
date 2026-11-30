"""The Fortran PES morphing file of a reference case: writes pesmorphparameters.dat from the terms of the
case's input.json (key PESMorphing), for the Fortran runs of the scripts that stage a case
(reference_config.sh stage_inputs).

The Fortran (Potential.f90 MorphPotential, r1727: 1553-1876) morphs the PES when pesmorphparameters.dat is in its
run directory: the first line the number of terms, then one line per term "n m J mJ maxZ wdthZ maxR wdthR cons
eps", each read list-directed (the count at :1593, the terms at :1599-1601). The C++ takes the same terms from
input.json: PESMorphing, a list of objects with exactly these ten fields (n, m, J, mJ integers; the others numbers,
in the units of the file), and
the optional PESMorphingMode ("Fortran", the default, or "Corrected", which the Fortran cannot run). An integer
is written as an integer, a real as Python's repr of the double (the shortest decimal that reads back to the
same double), so gfortran's list-directed read and the C++ get the same values. The ranges of the terms
(0 <= J <= JMax, 0 <= mJ <= J, n and m) are left to the programs that read them.

input.json is read as plain JSON, as reference_config.sh json_value reads it: a reference case's input.json has
no comments (the C++ reader would accept them).

Usage: python3 -I -B tools/fortran_reference/morph_file.py INPUT_JSON OUTPUT
Exit status: 0; 1 with "error: <what>; <fix>" for a file that is not JSON with an object, no PESMorphing or an
empty one, a term that is not an object, a missing or unknown field, an index that is not an integer, a real
that is not a finite number, or a PESMorphingMode other than "Fortran"; 2 for a bad command line.
Environment: none. Run time: instant. Needs: Python 3 (standard library). Docs: tools/fortran_reference/README.md.
"""

import json
import math
import sys

# The fields of one term in the order of the Fortran read (Potential.f90 r1727:1601).
INTEGER_FIELDS = ("n", "m", "J", "mJ")
REAL_FIELDS = ("maxZ", "wdthZ", "maxR", "wdthR", "cons", "eps")
FIELDS = INTEGER_FIELDS + REAL_FIELDS
FORTRAN_MODE = "Fortran"  # the only PESMorphingMode the Fortran has


class Refusal(Exception):
    """A bad input.json or argument: the message is "<what>; <fix>"."""


def read_terms(path: str) -> list[dict]:
    """The PESMorphing terms of an input.json, with its PESMorphingMode checked."""
    try:
        with open(path, encoding="utf-8") as file:
            data = json.load(file)
    except (OSError, ValueError) as error:
        raise Refusal(f"{path} is not a readable JSON file ({error}); fix the file (no comments)") from None
    if not isinstance(data, dict):
        raise Refusal(f"{path} is not a JSON object; fix the file")
    mode = data.get("PESMorphingMode", FORTRAN_MODE)
    if mode != FORTRAN_MODE:
        raise Refusal(f'{path}: PESMorphingMode is {mode!r}; the Fortran runs only "{FORTRAN_MODE}"')
    terms = data.get("PESMorphing")
    if not isinstance(terms, list) or not terms:
        raise Refusal(f"{path} has no list of PESMorphing terms; add one or stage the case without morphing")
    return [checked_term(path, index, term) for index, term in enumerate(terms, start=1)]


def checked_term(path: str, index: int, term: object) -> dict:
    """One term, refused unless it has exactly the ten fields with values of their kind."""
    where = f"{path}: PESMorphing term {index}"
    if not isinstance(term, dict):
        raise Refusal(f"{where} is not an object; give it the fields {', '.join(FIELDS)}")
    missing = [field for field in FIELDS if field not in term]
    if missing:
        raise Refusal(f"{where} has no {', '.join(missing)}; add the field")
    unknown = [field for field in term if field not in FIELDS]
    if unknown:
        raise Refusal(f"{where} has the unknown field {', '.join(unknown)}; use only {', '.join(FIELDS)}")
    for field in INTEGER_FIELDS:
        value = term[field]
        if isinstance(value, bool) or not isinstance(value, int):
            raise Refusal(f"{where}: {field} = {value!r} is not an integer; write it without a decimal point")
    for field in REAL_FIELDS:
        value = term[field]
        if isinstance(value, bool) or not isinstance(value, (int, float)) or not math.isfinite(value):
            raise Refusal(f"{where}: {field} = {value!r} is not a finite number; fix the value")
    return term


def morph_lines(terms: list[dict]) -> list[str]:
    """The lines of pesmorphparameters.dat: the count, then one line per term."""
    lines = [str(len(terms))]
    for term in terms:
        values = [str(term[field]) for field in INTEGER_FIELDS] + [repr(float(term[field])) for field in REAL_FIELDS]
        lines.append(" ".join(values))
    return lines


def main(arguments: list[str]) -> int:
    if len(arguments) != 2:
        print("usage: morph_file.py INPUT_JSON OUTPUT", file=sys.stderr)
        return 2
    input_json, output = arguments
    try:
        lines = morph_lines(read_terms(input_json))
        try:
            with open(output, "w", encoding="utf-8") as file:
                file.write("\n".join(lines) + "\n")
        except OSError as error:
            raise Refusal(f"cannot write {output} ({error}); name a writable path") from None
    except Refusal as refusal:
        print(f"error: {refusal}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
