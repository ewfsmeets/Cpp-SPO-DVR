"""The checks and warnings of the PES morphing terms (PESMorphing), in the order of the C++: the error messages
are the C++'s; the warnings for cons and for an odd J are shorter.

Shadows: src/input/morphing_input.cpp (validate_morphing, check_one_term, morphing_warnings)

The program makes these checks after validate_input (build_config), as the Fortran's MorphPotential after
ValidateInput. Each `checks.error_if(violated, key, message)` line copies one check of the C++; the messages
name the term counted from 1. morph D2 (UseSymmetry refused) and morph D4 (widths > 0) are C++ only.
"""

from program.config import InputParameters, PesMorphTerm
from program.findings import Finding, FindingList


def validate_morphing(p: InputParameters) -> list[Finding]:
    """Every error of the PESMorphing terms (the program stops at the first one); none without PESMorphing."""
    checks = FindingList("validate_morphing")
    if not p.morphing_terms:
        return checks.findings
    # An absent or negative MJMax is JMax by now (json_input.py), as in the Fortran (InputNew.f90 ReadInput).
    checks.error_if(
        p.mj_max != p.j_max,
        "PESMorphing",
        f"MJMax = {p.mj_max} differs from JMax = {p.j_max}: the morphing needs MJMax = JMax (the Fortran: "
        '"cannot morph potentials with MjMax <> JMax")',
    )
    checks.error_if(
        p.use_symmetry,
        "UseSymmetry",
        "UseSymmetry = true is not supported with PESMorphing: the morphed terms need not have the symmetry of the PES",
    )
    for k, term in enumerate(p.morphing_terms, start=1):
        check_one_term(term, k, p, checks)
    return checks.findings


def check_one_term(t: PesMorphTerm, k: int, p: InputParameters, checks: FindingList) -> None:
    """The ERROR calls of MorphPotential for term k, in its order, then the widths (morph D4)."""
    j_max = mj_max = p.j_max  # the Fortran's mJmax is its JMax
    n_max, m_max = p.nx // 2 - 1, p.ny // 2 - 1
    term = f"term {k}: "
    checks.error_if(t.j > j_max, "PESMorphing", term + f"J = {t.j} > JMax = {j_max}")
    checks.error_if(t.j < 0, "PESMorphing", term + f"J = {t.j} < 0")
    checks.error_if(t.mj > t.j, "PESMorphing", term + f"mJ = {t.mj} > J = {t.j}")
    checks.error_if(t.mj < 0, "PESMorphing", term + f"mJ = {t.mj} < 0")
    checks.error_if(t.mj > mj_max, "PESMorphing", term + f"mJ = {t.mj} > MJMax = {mj_max}")  # cannot fire after these
    checks.error_if(
        t.n > n_max,
        "PESMorphing",
        term + f"n = {t.n} > nX/2 - 1 = {n_max} (the largest diffraction index along x)",
    )
    checks.error_if(
        t.m > m_max,
        "PESMorphing",
        term + f"m = {t.m} > nY/2 - 1 = {m_max} (the largest diffraction index along y)",
    )
    checks.error_if(t.n < 0, "PESMorphing", term + f"n = {t.n} < 0")
    checks.error_if(t.m < 0, "PESMorphing", term + f"m = {t.m} < 0")
    checks.error_if(
        not t.z_width > 0.0, "PESMorphing", term + f"wdthZ = {t.z_width:g} must be > 0 (the width of the weight in Z)"
    )
    checks.error_if(
        not t.r_width > 0.0, "PESMorphing", term + f"wdthR = {t.r_width:g} must be > 0 (the width of the weight in r)"
    )


def morphing_warnings(p: InputParameters) -> list[Finding]:
    """The WARN calls of MorphPotential: cons < -1, eps < -1, an odd J of a homonuclear molecule."""
    warnings = FindingList("morphing_warnings")
    for k, t in enumerate(p.morphing_terms, start=1):
        term = f"PESMorphing term {k}: "
        if t.cons < -1.0:
            warnings.warning(
                "PESMorphing",
                term + f"cons = {t.cons:g} is less than -1: the coefficient changes sign where cons W < -1",
            )
        if t.eps < -1.0:
            warnings.warning("PESMorphing", term + f"eps = {t.eps:g} hartree bohr² is less than -1: are you sure?")
        if p.homonuclear and t.j % 2 == 1:
            warnings.warning("PESMorphing", term + f"J = {t.j} is odd, but the molecule is homonuclear")
    return warnings.findings
