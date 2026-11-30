# Deviations from the Fortran code

Every known difference between the C++ program and the Fortran reference (upstream 5.24 at svn
r1727, built with `-O3`: [validation.md](validation.md#reference-data)): Fortran bugs that the C++
fixes, Fortran quirks that it reproduces on purpose, features that were not ported, and places
where the Fortran computes in quad precision while the C++ uses double. The port started from 5.19,
which gives the same results as the reference for its features; where the two versions differ, the
entry says so. Add every new deviation here. The fine-analysis bugs are described in detail in
[fortran_bugs/fine_analysis.md](fortran_bugs/fine_analysis.md); the gates that bound the numerical
differences are in [validation.md](validation.md).

Entries that other files cite carry an ID: an area and a number (SCM D5, analysis D2, physics Q1). Define one as
a list item that starts with the ID and an anchor, e.g. `- morph D1<a id="morph-d1"></a>: …`; `Docs.Consistency`
(check decision-ids) fails on a citation of an undefined ID. A new area needs its prefix in `ID_PREFIX` of
`tools/check_docs.py`, otherwise its citations are not checked.

The module guides explain the differences in context, each in a section "Differences from the Fortran code":
[grids](../src/grids/README.md#6-differences-from-the-fortran-code-and-why),
[potentials](../src/potential/README.md#6-differences-from-the-fortran-code-and-why),
[surface symmetry](../src/symmetry/README.md#9-differences-from-the-fortran-code),
[gas phase](../src/gasphase/README.md#5-differences-from-the-fortran-code-and-why),
[propagation](../src/propagation/README.md#8-differences-from-the-fortran-code-and-why). This file is the
complete list; where the two disagree, this file is right and the guide is stale.

## Input, run modes and features not ported

- `nZSpecular` read depends on `nproj` before `ProjOp` is read (always uses default 2), so the
  Fortran always reads it as the specular grid size. C++: the same (a required key); ProjOp must be 2.
- flux Q1<a id="flux-q1"></a>: resolved upstream in r1714. Up to r1713 the Fortran stopped when
  `EMaxFluxAna .RLT. EMaxWP` (message `'EMaxFluxAna < EMinWP'`): it rejected every flux energy range that ends
  inside the wave packet and accepted ranges beyond it. r1714 checks the range the way the C++ always did
  (error if EMaxFluxAna > EMaxWP, tolerant) and adds EMinFluxAna > EMaxWP and EMaxFluxAna < EMinWP, which the
  C++ now has too. No deviation remains. Details and a demonstration:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#flux-q1-emaxfluxana-is-checked-the-wrong-way-round).
- flux Q2<a id="flux-q2"></a>: resolved upstream in r1719. Up to r1713 the Fortran rejected only
  `deltaEFluxAna < 0` (plain `<`), so ΔE = 0 passed and `FluxAnalyzor.f90 setupFluxAnalyzor` divided by it (a
  garbage energy count, no flux results). r1719 rejects `deltaEFluxAna <= 0.0` (exact); the C++ check, tolerant
  before, is exact now too. No deviation remains. Details:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#flux-q2-a-zero-deltaefluxana-passes-the-check).
- Not ported (yet): the flux analysis (`FluxAnalyzor.f90`). `doFluxAnalysis = true` stops a
  propagating run (new or restart) with exit code 3 once the input checks have passed;
  analysis-only (`onlyAnalysis`) and potential-only (`Potential`) runs accept the keys and ignore them.
  A port was validated against the Fortran and reverted (2026-11-14): with ProjOp 2 the Fortran's
  flux leaves out the initial channel. Findings, tests and what was tried:
  [flux_analysis_findings.md](flux_analysis_findings.md).
- `transform.f90 InitGenComplexTransform` silently returns on an invalid nφ (not a valid FFT size,
  or below 2·MJMax + 1), leaving the transform unset. C++: an input error naming `MJMax`
  (`src/grids/angular_grid.cpp`).
- `tolsp` (`TolSp`) has no default in `globaldata.f90` (uninitialised if absent). C++: required key.
- `nZSpecular < nZ` is not checked by Fortran (out-of-bounds zgrid access). C++: hard error.
- <a id="mjmax-zero"></a>Kept on purpose (Fortran semantics reproduced): `MJMax <= 0` ⇒ the basis/grid uses MJMax = JMax
  (`setupdvr.f90`/`transform.f90` "MjMax < 1"), while ValidateInput checks |MJIn| ≤ |MJMax| with the
  raw value. `VAna < 1` and absent `JAna` are replaced by the program-determined open-channel limits
  (`GasPhase.f90`).
- <a id="not-ported-pes-cache"></a>Not ported: `.pes` file caching (`ReadPesFromFile`/`WritePesToFile`); the potential is always
  computed. Also rejected (NotSupportedError): `PESMixingAlfa`.
  `FullSMatrix`, which the Fortran only prints, is accepted and ignored.
- <a id="not-planned-pes-mixing-and-r-cut-off"></a>Not planned (the Fortran has no code to port):
  `SystemMix` (+`SystemID2`, `SystemMixCoeff`; the Fortran reads and checks them, but has no mixing
  code) and `UseRCutOff` (silently forced off by Fortran `ProcessInput`). C++: rejected
  (NotSupportedError) when switched on (`SystemMix: true`, `UseRCutOff: true`) or given
  (`SystemID2`, `SystemMixCoeff`, `RCutOff`).
- <a id="not-ported-by-decision"></a>Not ported by decision (not needed in the C++): the MPI code (`MPI_*.f90`, the `USE_MPI` blocks;
  OpenMP and the GPU backend instead), the platform files `*_hack.f90` (thread queries, flush,
  timer), the ESSL and SCSL FFT paths of `ffts.f90`, and the old input reader `Input.f90` (dead:
  `preprocessoptions.inc` defines `__USE_NEW_INPUT_FORMAT__`, so `InputNew.f90` reads the input).
- <a id="input-file"></a>Input file: JSON ([input_schema.md](input_schema.md)) instead of `DVR.inp`, with the Fortran's
  field names. The keys are case-sensitive (the Fortran upper-cases every name,
  `inputfields.f90 inp_VerifyFieldName`), and an unknown key is an error (the Fortran stores an
  unknown key that carries a type, `Name : REAL : value;`, and never reads it). An input error
  exits with status 2; the Fortran's `errortrap.f90 AbortWithError` stops with status 0
  ([fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#the-demonstration-runs)).
- <a id="output-not-reproduced"></a>Output not reproduced: the mean rotational and diffraction energies per final v (Fortran stdout,
  `Analyzor.f90 smatrix_combine`, and fil10, `probaf`), which the C++ computes (`combine_s_matrix`)
  but does not write: it writes the means over all v; and the CPU time per operator
  (`CpuTimings.f90 PrintCpuTimes`, stdout and fort.99): the C++ prints the times of the potential,
  the propagation and the fine analysis. `DoDump` (the gas-phase states in `debug_asyp.dat`) is
  accepted and ignored: the C++ always writes them to `gas_phase_states.dat`.

## Surface symmetry, lattice and the ported PESs

- <a id="surface-symmetry-deviations"></a>Surface symmetry, deviations: the Fortran switches `UseSymmetry` off with a warning for C2v and
  C4v (complete but never validated code) and has no code for C3v/C3; C++ supports all five
  (gates for those: C++ with vs without symmetry). In the C++, a usable group with no operation but
  the identity (e.g. nφ not a multiple the group needs) is an input error. The Fortran's warning for
  nX or nY = 1 (`C6vSurfaceSymmetry.f90`: symmetry switched off) is never reached: both codes reject
  1 earlier as an FFT size. Representatives differ from the Fortran
  regions (triangle A / 1, rectangle A): equal values up to PES rounding. The PES self-check (θ, Z and r at grid points, x, y, φ anywhere; until 2026-11-09 θ was sampled anywhere too, which could reach geometries the grid never uses)
  (`SymmetryTolerance`, default 1e-5 eV) is not in the Fortran. Native checkpoint format 2 adds
  the number of φ points to the restart parameters.
- <a id="diffraction-order"></a>Diffraction order: derived from the reciprocal lattice (nearest-neighbour step distance,
  `SurfaceLattice::diffraction_order`) instead of the Fortran per-point-group table
  (`getDiffractionOrder`, which stops for other groups); identical integers for all Fortran
  groups (exhaustive test).
- <a id="persson-pes-quirk"></a>Persson PES quirk, kept: coordinates are converted with 0.529167 Å/bohr, the lattice constant
  with cboan 0.529177, so the PES has period cc/0.529167 ≠ alat (1.9e-5 relative). Symmetric about
  the origin, but not periodic on the grid: with UseSymmetry the self-check fails (hundreds of eV
  deep in the wall, ~4 meV with VMax 10 eV); the Fortran would use the map silently.
- Dai-Light PES property, kept: V jumps to the gas-phase value at Z ≥ zasymp = 15 (the surface
  terms are still ~1e-4..1e-3 eV at 14.99).

## Absorbers

- Giving both `ZOptEnergy` and `ZOptFactor` (same for R/ZSp) is an error (Fortran silently ignores
  the factor).
- absorber D1: resolved upstream in r1718 for `ZOptEnergy`, `ROptEnergy`, `ZSpOptEnergy` and
  `ZSpOptLowEnergy`: an energy ≤ 0 is an input error in both codes (an exact `<=`). Up to r1713 the Fortran
  accepted an energy of 0, then computed no strength and kept the factor's default
  (`globaldata.f90 SetupGlobalDataModule`, e.g. 4.38e-3 hartree for ZOpt), so it absorbed without saying so;
  the C++ gave strength 0. `ZOptLowEnergy` keeps the tolerant `.RLT. 0` check: an energy of 0 stays valid
  there and means no absorption in both codes (the low-Z default strength is 0). Details:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#absorber-d1-an-absorber-energy-of-0-keeps-the-default-strength).
- absorber D2<a id="absorber-d2"></a>: an absorber whose reduced length L/λ is exactly 1, the first point of the
  Vibók–Balint-Kurti table, matches no interval of `MyFunctions.f90 getACoeffOptPotential` (the
  test is `xtab(i) < L/λ ≤ xtab(i+1)`, and L/λ < 1 is the clamp branch). The Fortran then returns
  its uninitialised local `asel`; the C++ returns 0 (no absorption) and warns that the absorber is
  off (`optical_potential_strength`, tests `Input.AbsorberD2ReducedLengthOneGivesStrengthZero`,
  `Report.AbsorberWarningAtTheFirstTablePointAndNearTheEnds`). Outside the table (L/λ < 1 or > 15)
  both codes take the table's end value and warn with L/λ; only the C++ warning names the absorber
  (its energy key), in the Fortran's order (`InputNew.f90 ProcessInput`).
- The low-Z absorbers of upstream 5.24 (keys `ZOptLow…`, `ZSpOptLow…`; `InputNew.f90 ReadInput`,
  `Absorption.f90 SetupAbsorpPot`). The Fortran's silent cases are errors here; details and
  demonstrations: [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#the-low-z-absorbers-of-upstream-524).
  - low-Z D1: Start > End is an error (the Fortran leaves the absorber off without a message).
  - low-Z D2: Start = End is an error. Up to r1713 the Fortran switched on a zero-length absorber (a grid
    point equal to Start got 0·(0/0) = NaN, and the wave function became NaN); since r1717 it leaves the
    absorber off without a message.
  - low-Z D3: an incomplete set of keys (only one of Start and End, or the energy or factor
    without them) is an error (the Fortran leaves the absorber off without a message).
  - low-Z D4: the set-up output shows the absorbers' own values. The Fortran's printout
    (`InputNew.f90 PrintInput`) chooses between energy and coefficient by the high-end
    `ZOptEnergy`, and its specular block prints the scattering grid's values. The index ranges
    printed here are the points inside (the Fortran's `Setup.f90` prints the last point below
    Start, and its index loop never tests the first grid point).
  - Kept (not deviations): Start ≥ ZStart and End ≤ Zana are compared exactly, with the Fortran's
    plain `<` and `>`; the energy check is tolerant (`.RLT.`), as in the Fortran. Where the
    specular low-end and high-end absorbers overlap, the low-end value replaces the high-end one
    (the Fortran's assignment order). The specular Z factors are applied at every Z point, as 5.24
    does (`Absorption.f90 PerformEXPOpticalOpSpec`); outside the absorbers the factor is exactly 1.
  - C++ only: the set-up warns when a grid point lies on different sides of an absorber's
    strongest end in the two codes (low end: Start; high end: End). The grid points differ by an
    ulp (the quad-precision entry below), so there one code multiplies by exp(−1.5·A·dt) and the
    other by 1. The set-up recomputes the Fortran's point in quad precision (`fortran_grid_point`,
    `src/grids/spatial_grids.cpp`, with `__float128`).
- The check `ZSpOptStart < ZAsymptotic` is unreachable (implied by the Z0 checks); kept for parity.

## Rounding: quad-precision sites and libmvec

- `-fdefault-real-8` also promotes `DOUBLE PRECISION`, `DFLOAT`, `DBLE` and `…d0` literals to
  REAL(16) (quad precision). Expressions such as `rmin + dfloat(i-1)*delr` (Setup.f90 grids) are
  therefore evaluated in quad and rounded once to double, i.e. correctly rounded (verified: the
  Fortran r grid differs from plain-double `rmin + i*dr` by 1 ulp at 13 of 56 points). Accepted by
  the project as within numerical limits: C++ keeps plain double grids. Effect on gate 1: vasy table
  agrees to ≤1e-14, the full 6D potential to ~5e-14 relative (gate tolerance 1e-13).
  The same applies to every momentum quantity in Setup.f90 (lines ~129–131, 454–525): delkz,
  delksp, delkr, the kinetic energies ekinz/ekinr/ensp used in exp(−iT·dt), and zk/rkg/zksp. These
  are ~1 ulp off in C++ too (≈1e-12 phase after 7000 steps): first suspect if a propagation gate
  drifts. When porting any routine, look for `DFLOAT`, `DBLE`, `…d0` literals and
  `DOUBLE PRECISION`; all are quad precision in this build.
- gfortran `-O3` vectorises some loops with glibc libmvec (`_ZGVbN2v_exp/sin/cos/acos`, up to a
  few ulp from the scalar functions): `angulargrid.f90` acos (θ grid), `legendre.f90`
  AssociatedLegendre exp, and the cos/sin of exp(−iV·dt) in `Potential.f90`
  PerformEXPInteractionOp, and the cos/exp of `PESForCu111Persson.f90` (Dai-Light and the hard
  wall are scalar). C++ uses the scalar functions, so these agree only to a few ulp.
  Real`**`integer is libgcc `__powidf2` (repeated squaring): use `fortran_integer_power`, not
  `std::pow`.
- More quad-precision sites (same policy, plain double in C++): `erot = dfloat(j(j+1))/(...)`
  (GridEnergies.f90; in practice bitwise equal), the CAP profiles `vimag/vimar/vimas` and their
  low-end counterparts (complex × `dfloat(nabpow+1)` → complex(16), Absorption.f90), `scalFacX/Y = sqrt(delx/dfloat(nx))`
  (KineticOp.f90), `kinx(nx/2+1)` (GridEnergies.f90) and `conx/conxy` in TwoGrids.f90
  (MomentumShifting.f90 computes the same phase with integer `(ix-1)`, i.e. in double).
- Analysis quad-precision sites (plain double in C++): `the_time = tottym + dfloat(propStep -
  nstep)*dtlan` (Main.f90) and `ensctr = enrgi + dfloat(ien-1)*denrgy` (Analyzor.f90 SetupAnalysis).

## Analysis, restart and non-finite results

- Kept on purpose (`Analyzor.f90 BalintKurtiCoeffs`): with a fixed specular analysis surface the BK
  coefficient of the initial channel is *replaced* by the specular-grid projection (the
  scattering-grid part of that channel is discarded). Its S-matrix phase then refers to that line
  (analysis D2). The phase of S is set to 0 when Re S = 0
  (`smatrix_combine`), even if Im S ≠ 0.
- <a id="fortran-restart-bug"></a>Fortran restart bug, fixed: `anlyTol` and `oldValZanly` are neither saved in fort.9 nor
  recomputed on a restart (uninitialised while the dynamic specular surface is not yet fixed).
  C++ native checkpoints store the full surface state; reading Fortran files recomputes anlyTol
  from the input's initial wave packet and sets oldValZanly = izanlySpecChan (what a continuous
  run has). A Fortran restart reconstructs the BK times as istep·deltat. Both C++ readers check the
  analysis-surface index of the file (in a native checkpoint also its previous value) against the specular grid
  before they read the scattering wave and refuse a file whose index lies off it (exit 4, naming the file); the
  Fortran reads `FixedZAnalysisSpec, izanlySpecChan` unchecked (`WaveFunction.f90 ReadWaveFunc`).
- <a id="non-finite-results"></a>Non-finite results (C++ only): when a number of the scattering results of the
  on-the-fly or the fine analysis (an energy, an S-matrix element, a probability, a phase, a sum or a mean energy)
  is NaN or infinite, the C++ still writes every output file, prints a "Non-finite result" line naming the first
  such number of each result set, and exits with code 5 (README "Exit codes"; `src/analysis/non_finite.hpp`). The
  Fortran has no such check (no `ieee_is_nan` or `ieee_is_finite` in its sources) and writes such results without
  notice.
- Fine analysis, fixed (`docs/fortran_bugs/fine_analysis.md`): `smatrix_calc` (nread 2, non-NAG)
  uses ATAN instead of ATAN2 and takes the signs of Re/Im S separately from the linear
  interpolation. Only S and phases at the analysis energies are affected (probabilities: P
  interpolated linearly, unaffected). C++: P linear, phase = arg of the linearly interpolated S.
  5.19 also interpolated Im S with `s2_imag - s1_real` (should be `s1_imag`); the reference has
  that typo fixed (svn r1713), so gate 5 emulates only the ATAN and sign handling. Fortran
  nen95 = 1 reads out of bounds (C++: no interpolation for nen95 < 2); ndatol < 2 gives an FFT
  length 1 (C++: error).
- <a id="fine-analysis-kept"></a>Fine analysis, kept: truncation to ndused = largest FFT length <= records (trapezoid, end
  weight 1/2, so not equal to the on-the-fly rectangle sum); open channel if kz^2 >= 0 (on the
  fly: > 0); interpolation index by plain `>=` while the range check is tolerant; a channel
  closed at E_z but open at a neighbouring grid point keeps its small interpolated P (in the
  sums); nen95 = 0 gives a warning and no results. On a grid point the Fortran ensctr (quad
  precision) may choose the neighbouring interval. Deviations: Fortran ignores the fort.22
  header (C++ checks it, and that records lie every dtAna from t = 0); `alsoAnalysis` in
  Fortran replaces the on-the-fly results, C++ writes both (`fine_analysis/`). The transform is
  one zero-padded FFT with trapezoid weights instead of hlftrf's two (anti-)Hermitian FFTs
  (equal to rounding, tested).
- analysis D1<a id="analysis-d1"></a>: resolved upstream in r1715–r1719: NrOfEs < 2 is an input error in both
  codes. Up to r1713 the Fortran accepted 0 and 1: with 0 it computed no S-matrix at all, with 1
  `InputNew.f90 ProcessInput` divided by zero in `denrgy = (EMaxWP-EMinWP)/(nenrgy-1)`, and the run reported NaN
  energies and P_reaction = 1. The same change makes NrOfEs = −95 (`Constants_NEN95`, collision energies on the
  grid of multiples of π/tEnd) an input error; the C++ no longer has that choice. Details and a demonstration:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#analysis-d1-nrofes--0-and-1-pass-the-check).
- analysis D2<a id="analysis-d2"></a>: the phase of the initial state's S-matrix elements (the elastic element and
  the vibrationally inelastic specular ones) is referred to the line where those coefficients are measured, the
  specular analysis line Z_sp once it is fixed, not to Zana. The Fortran's fine analysis removes the free outgoing
  phase at `ZAnalysis` for every channel (`Analyzor.f90 probaf`), as its on-the-fly analysis (`smatrix_calc`) did
  up to r1719, so its elements of that state carry an extra e^{ik(Z_sp − Zana)}: several radians in every
  reference case, and run-dependent with the dynamic line. Upstream r1720 refers the on-the-fly elements to Z_sp
  as the C++ does; the reference is r1727, and gate 4 compares them, phases included. So the deviation remains in
  the fine analysis only. |S| and every probability are the same in both codes. The C++ fix: `measurement_line`
  (`src/analysis/s_matrix.cpp`), used by the on-the-fly and the fine analysis; an analysis-only run reads Z_sp
  from the checkpoint in RestartDir. Gate 5 analyses the Fortran's BK file without a checkpoint, i.e. with the
  Fortran's convention, to compare with its fort.25. Tests: `ElasticPhase.HardWallElasticElementIsTheExactReflection`
  (the hard-wall elastic element against the exact 1D reflection, with the phase referred to Zana as negative test),
  `SMatrix.InitialStatePhaseRefersToTheSpecularLine`. Details: [fortran_bugs/elastic_phase.md](fortran_bugs/elastic_phase.md).
- analysis D3<a id="analysis-d3"></a>: VIn = nR − 1 is an input error. Without VAna the gas phase analyses at most
  nR − 1 vibrational levels (v = 0 to nR − 2: `GasPhase.f90 SetupAsympWF` stops the open-level search at
  `iv == nr`, C++ `count_open_vibrational_levels`), and the levels are sorted with EMaxWP > 0, so with
  VIn = nR − 1 every level is open and the initial one is still left out of the analysis. The Fortran (r1727)
  accepts that input and then analyses no initial level (read from the code; the case of bug 2 in
  [fortran_bugs/analysis_limits.md](fortran_bugs/analysis_limits.md)); with VAna given, its r1726 check VIn ≥ VAna
  already rejects it. The C++ also checks after the gas phase that the initial state is analysed
  (`compute_gas_phase`, `AnalysisBasis`; unreachable for a valid input). Tests:
  `Checks/InputViolation.IsRejected/AnalysisD3VInIsTheLastLevel`, `Input.AnalysisD3VInBelowTheLastLevelIsValid`,
  `GasPhase.PostConditionsThrow`, `AnalysisBasis.InitialStateOutsideTheBasisThrows`.
- analysis D4<a id="analysis-d4"></a>: dtAna or dtAve just below a multiple is an input error when the program's
  truncation (Fortran `nanspo = INT(dtAnalysis/dtlan)`, `nave = INT(dtAverages/dtAnalysis)`) would break the run.
  The Fortran's checks are tolerant (1e-12), so dtAna in the band below dtStep gives nanspo = 0 (the Fortran stops
  with SIGFPE, the C++ looped forever), dtAve in the band below dtAna gives nave = 0 (SIGFPE in both), and a
  truncated nanspo stops the run before tEnd unless nStep is a multiple of it. The C++ rejects these cases
  (`validate_input`: the zero counts by the ratios themselves, the multiple of nStep by the truncated count;
  since analysis D5 the last one is left only where D5's relative and the propagation time's absolute 1e-12 add up
  over the steps of a dtStep near 1e-12, e.g. dtStep 1.0000001e-12, dtAna 2.0000002000018e-12, nStep 200001), and ratios
  beyond the int the program counts in (dtAna / dtStep with nStep = 0, dtAve / dtAna, dtFrames / dtAna above
  2147483647). dtAve just below m·dtAna (m − 1 analyses per average) stays allowed. Details and demonstration runs:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#analysis-d4-dtana-or-dtave-just-below-a-multiple).
  Tests: `Checks/InputViolation.IsRejected/AnalysisD4*`, `Checks/InputViolation.IsRejected/DtFramesAboveIntMaxAnalyses`,
  `Input.AnalysisD4DtAnaEqualToDtStepIsAccepted`, `Input.AnalysisD4RatioJustAboveNStepIsOneAnalysisStep`,
  `Input.AnalysisD4DtAveJustBelowAMultipleIsAccepted`, `Input.AnalysisD4CountsAtTheIntBoundAreValid`.
- analysis D5<a id="analysis-d5"></a>: dtAna must be a whole multiple of dtStep, in every run (new, restart,
  analysis-only, potential-only, write2DPES). The Fortran only checks that the propagation time is a whole multiple
  of dtAna and then truncates nanspo = INT(dtAnalysis/dtlan): dtAna 5 with dtStep 2 analyses every 4 a.u. while its
  output says "analysed every 5", and a decimal ratio such as 2.4 / 0.8 = 2.9999999999999996 counts one step less.
  The C++ refuses a ratio that exceeds its truncation by more than a relative 1e-12 (`validate_input`): 2.4 / 0.8,
  2.5 and 2.4 are refused, 0.9 / 0.3 (exactly 3.0) is accepted, so nanspo · dtStep equals dtAna to a relative 1e-12
  for every accepted input. Relative, not an absolute 1e-12 on dtAna as the Fortran's comparison operators use, which
  would accept a ratio of 2.45 at dtStep 1.1e-12 and, above dtAna ≈ 8192 where one ulp exceeds 1e-12, refuse a whole
  ratio whenever the product does not round to dtAna (13107.4 / 0.1 = 131074 exactly). The truncation
  itself is kept. It replaces the weaker check that applied only with dtFrames or NormBudget. A BK or restart file of
  an earlier run with such a ratio can no longer be read (an onlyAnalysis run or a restart gives the same input
  error). Details and the demonstration run:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#analysis-d5-dtana-not-a-whole-multiple-of-dtstep). Tests:
  `Checks/InputViolation.IsRejected/AnalysisD5*`, `Input.AnalysisD5WholeRatiosAreValid`,
  `Input.AnalysisD5RefusesTheRatioWithOrWithoutPlotKeys`; the designer's `tests/test_validate.py`.

## Fortran bugs in the physics and the input checks

- physics Q1<a id="physics-q1"></a>: with `UseSwitching` the asymptotic potential V_asy is the PES at
  ZmaxSwitch (`H2SurfaceSystem.f90` line 426 passes the switched zasymp), while the switch blends V towards the PES at
  the unswitched asymptotic Z (`Potential.f90 switchPotentialToGasPhase`): V steps at ZmaxSwitch, and the asymptotic
  states are those of the wrong potential (+8.8 to +10.9 meV for the Dai–Light cases switched at 6–8 bohr). Kept: the
  C++ computes the same (`src/potential/potential_grid.cpp`), so the gates compare the same thing. Deviation: with
  `UseSwitching` and no `ZmaxSwitch` key the Fortran keeps the PES's asymptotic Z (the key is not pre-registered and
  `GetRealField` leaves zasymp unchanged), the C++ takes the default 8.0 (`src/input/process.cpp` `build_config`);
  `cu111_dailight_small` without its `ZmaxSwitch` line stops in the Fortran (ZAna < ZAsymptotic) and runs in the C++.
  Details and a demonstration: [fortran_bugs/physics_q1_switching.md](fortran_bugs/physics_q1_switching.md).
- physics Q2<a id="physics-q2"></a>: a Fortran restart (fort.8, fort.22) is not checked against the run it continues.
  With another dtAna the old BK records keep their times but get the new weight (`Analyzor.f90
  GetSMatrixElemsOfOldRun`); tStart is not compared with the end of the earlier run; another analysis basis reads the
  old records with the new sizes. The S matrix is wrong without a message (hard wall: sums of the probabilities up to
  5.2 instead of 1). The C++ refuses such restarts (exit code 4): `src/io/fortran_files.cpp` checks fort.22's sizes,
  dtAna, labels and record sizes, `src/app/run.cpp` tStart. Details: [fortran_bugs/physics_q2_restart.md](fortran_bugs/physics_q2_restart.md).
- physics Q3<a id="physics-q3"></a>: PES morphing (`Potential.f90 MorphPotential`, run when `pesmorphparameters.dat`
  exists) projects V onto the basis J ≤ JMax at every (Z, r) even for terms that change nothing (41 meV in the
  barrier region of `cu111_dailight_small`, up to 0.29 eV at Z ≥ 2 bohr), applies `cons` k = 2, 4 or 8 times for
  zero indices, and runs out of bounds with `UseSymmetry`. The C++ reproduces (a) and (b) in its default mode,
  `PESMorphingMode: "Fortran"`, which gates 1–4 compare with the reference; the `"Corrected"` mode fixes both
  (morph D3); (c) is refused (morph D2).
  Details: [fortran_bugs/physics_q3_morphing.md](fortran_bugs/physics_q3_morphing.md); the feature:
  [pes_morphing.md](pes_morphing.md).
- input Q1<a id="input-q1"></a>: ROptStart ≤ RStart passes the Fortran's checks, leaves `nrchsp`/`nrchmi` unset (0)
  and makes the specular r absorber write outside `SpecWave`; the r1727 run stops with SIGABRT. The C++ starts the
  absorber at the first r point and runs. Details: [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#input-q1-an-r-absorber-from-the-first-r-point).
- input Q2<a id="input-q2"></a>: `UseSymmetry` with `nPhisOptimal` and a C3v or C3 potential stops the Fortran
  ("unknown symmetry!", `CxvSurfaceSymmetry.f90 getCxvNumPhisSmallestMultiple`); without `nPhisOptimal` it switches the
  symmetry off. The C++ supports these groups (a multiple of 6 or 3 φ points). Details:
  [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#input-q2-nphisoptimal-with-a-c3v-or-c3-potential-stops-the-run).
- input Q3<a id="input-q3"></a>: the checks tEnd = tStart + nStep·dtStep and "nStep·dtStep a multiple of dtAna" use
  the absolute tolerance 1e-12, so decimal steps fail at large times (dtStep 0.7, nStep 21000, tEnd 14700). Kept: the
  C++ has the same checks. Details: [fortran_bugs/input_checks.md](fortran_bugs/input_checks.md#input-q3-the-time-checks-reject-valid-decimal-steps).

## Other: ProjOp 1, the analysis-point clamp, the gas phase

- <a id="projop-1"></a>ProjOp = 1 (Fortran `CheckOneGridContinuation`/`ProceedWithOneGrid`) is not ported (legacy
  option); the input reader rejects it.
- Kept on purpose (`Analyzor.f90 FindNewAnalysisPoint`): the clamp of `izanlySpecChan` to `nschmi`
  is overwritten on the next line, and reaching `izanly` fixes the surface without leaving the
  loop. The rest norm of the averages depends on this dynamic analysis surface.
- Reference-case property (not a bug, same in Fortran): the FGH grid is periodic, so the decay of
  ψ_v below r_min wraps around to r_max (ψ_00(r_max) ≈ 7e-4, a ~1e-7 plateau in between). The r
  absorber (ROptStart = 4.55) removes this tail, ≈ 5e-8 of norm per 10 a.u. of propagation.
- Gas-phase eigensolver: the Fortran diagonalises the FGH Hamiltonian with its own Jacobi rotations (`jacobi.f90
  JacobiTransformMatrix`, called from `FourierGridHamiltonian.f90 GetEigenvaluesAndEigenvectors`), the C++ with
  LAPACK `dsyevd` (`src/linalg/lapack_eigensolver.cpp`, behind the `SymmetricEigensolver` interface). Both then take
  the states in order of energy, give each the Fortran's sign (the first local maximum of |ψ| seen from the last
  grid point is positive) and normalise it (`src/gasphase/fourier_grid_hamiltonian.cpp`). The two algorithms round
  differently: gate 2 allows 1e-12 relative on the energies and 1e-10 on ψ of the analysed levels (1e-10 on the
  energies of the others); the margins: [validation.md, gate 2](validation.md#gate-2-gas-phase-rovibrational-states). On the thesis grid the
  initial-state energy differs by 1.2e-15 hartree
  ([validation_thesis_fig5_3_dz](validation_thesis_fig5_3_dz/README.md)).

## CRP library (`src/crplib/`, SystemID `CRPlibrary`)

The port of the Fortran CRP library (`CRPlibrary.dir/`, docs/crp_library.md). V and the analytic
gradients are bitwise equal to the Fortran library on the synthetic test data sets
(`tests/crplib/`), except where listed.

- Kept on purpose (Fortran semantics reproduced):
  - The C6v atom-surface Fourier table (`CRP_C6v_AtomSurface.f90 FOUR3D`) has the truncated DATA
    literals `0.666666666666667` and `1.333333333333`: it is the inverse of its site basis only to
    8.4e-14, so the atom PES misses its own data at the sites by ~1e-13 relative.
  - `ORIGEN`/`ORIGEN2` fold with `INT(ori)` and `INT(ori - 1)` for negative values: a point at an
    exact negative lattice coordinate lands on the far edge of the cell (u = 1, not 0). Equal
    values by periodicity, different rounding.
  - The library's own unit factors (`UnitConversion.f90`: 27.2113961 eV/Hartree, 0.529177249 Å/bohr)
    and their composition `x * ((1/c_in) * c_out)`; SPO-DVR converts the PES (eV) back with
    chaev = 27.2114, so data given in Hartree are scaled by 27.2113961/27.2114.
  - C4v `MURO`: a negative first interlayer spacing is a relative value (z = −IS(1)·a/√2), but it is
    unit-converted as a length like every spacing.
  - The cos/sin(π/3) and cos(π/2) that gfortran folded at compile time are hexadecimal literals
    (`crplib/constants.hpp`); they equal the run-time values on this machine (tested).
- Errors (DataError) where the Fortran misbehaves silently or crashes: a missing file of a used
  molecular cut (the Fortran skips it and later evaluates an unallocated spline), wrong numbers of cuts
  (atom: exactly 7/10 for C6v/C3v, else uninitialised or out-of-bounds sums), spline tables with
  fewer than 4 points (`DSPLIN` writes `cm(0)`) or more than 999 (`SPLIN2D` stops), grids that are
  not strictly increasing, an unknown symmetry string (the atom PES continues with garbage),
  ZsoMin > ZsoMax, cut file names longer than 50 characters (truncated by `CHARACTER(50)`), a
  `<data set>.dat` file (multi-PES branch, empty in the Fortran), C3v with fewer than 4 layers or
  Disp1 ≠ 0 and C4v with fewer than 2 layers. A folded coordinate beyond ±2·10⁹ lattice constants
  (`INT` overflow) is an EvaluationError. Equal ZsoMin and ZsoMax are accepted (as in the Fortran).
- Kept on purpose: a listed extra cut (beyond the ones the interpolation uses) may lack its file.
  The Fortran skips it (`INQUIRE EXIST`): no data, no limit on Rmin, Rmax, Zmin; so does the C++,
  with a warning. The real SRP48 data set (`potentials/H2Cu111SRP_C3v.dir`) lists two such cuts.
- CRP D4: a few-ulp difference. With CutsInterpolation = F the Fortran subtracts the atom
  potentials from the cuts using cos θ, cos φ computed by gfortran's vectorised libmvec
  (`_ZGVbN2v_cos`); the C++ uses `std::cos`. That is a few ulp of the data values, carried into
  every result. On the synthetic reference sets: |ΔV| ≤ 4.4e-16 Hartree, |ΔF| ≤ 2.7e-15
  Hartree/bohr at under 12 % of the points; on the real SRP48 data set (data up to 77 Hartree)
  up to 1.9e-14 at a few points. The tests compare to 4e-15·max(unit·S, |value|), S the largest
  |data| in Hartree (at least 1). A scratch build calling `_ZGVbN2v_cos` was bitwise equal
  everywhere, also on the real data set (2026-11-11). CutsInterpolation = T data sets are bitwise
  equal.
- In the program (SystemID `CRPlibrary`, `src/potential/crp_potential.*`): `CRPlibDataSet` is
  required and is an error with another SystemID (the Fortran reads and ignores it). Data-set
  paths longer than 50 characters work: the Fortran opens `CRPData` with the full path but every
  other file through the `CHARACTER(50)` `PES%DataSet`, so it fails there. The library's STOPs
  (exit status 0 in the Fortran) and data-set errors are input errors naming `CRPlibDataSet`
  (exit status 2); an evaluation error names the grid point. The setup output reports the clamped
  r and Z grid points and the (Z, r) points where the library silently returns V = 0 (CRP D2). With `UseSymmetry` the potential of C3v and C4v data sets
  is computed on the symmetry-reduced grid (the Fortran switches the symmetry off for them); it
  differs from the full potential by rounding (docs/crp_library.md "Speed").
- CRP D2: the silent V = 0 outside the data, reproduced and reported. Where the molecule's (r, Z)
  lies outside a cut grid below ZsoMax, or r outside `VH2.dat` above it, and where a C4v atom lies
  above the last z of its cuts, the library returns V = 0 (and F = 0) without a message; the QD
  wrapper then gives −VH2(r_last). The C++ computes the same values, and the setup output counts
  these (Z, r) points (docs/crp_library.md "Outside the data"; inputs/README.md: keep the count 0).
- Kept on purpose: for a vertical molecule (θ = 0 exactly) RRINTII/RRINT set dθ/dX = dθ/dY = 0,
  but the sin 2θ terms of the hollow and t2 site functions give V a lateral slope there; the x and
  y gradient components miss it (z is right). Irrelevant for SPO-DVR (V only; no θ grid point is 0).
- Molecular cut files whose rows repeat r or Z inconsistently: the Fortran keeps the last row's
  values for the grid but subtracts the atom potentials (CutsInterpolation = F) at each row's own
  (r, Z); the C++ uses the final grid values for both. Identical for consistent files.
- Not ported: the C4v 1D splines of the atom cuts (computed but never evaluated by the Fortran).

## SCM distorted-surface PES (`src/potential/scm/`, SystemID `CRPDistrtSurface`)

The port of the Fortran's distorted-surface correction (`DistortedSurfacePES.dir/`), complete
except position-file version 1 (SCM D5) and the `.pes` cache (SCM D11): the readers of its two data
files, the parameter file and the slab position file
(`scm_files.*`, tests `tests/test_scm_io.cpp`), the correction ΔV itself (`scm_correction.*`,
tests `tests/test_scm_correction.cpp`), and the potential, SystemID `CRPDistrtSurface`
(`scm_crp_potential.*`: V = CRP(u/s, v/s) + ΔV; tests `tests/test_scm_potential.cpp`), with its
input keys ([input_schema.md](input_schema.md)), its set-up checks and report (`scm_diagnostics.*`,
`report/potential_report.*`; tests `tests/test_scm_diagnostics.cpp`, `tests/test_report.cpp`) and
its identity in the restart files and analysis.json ([output_files.md](output_files.md); tests
`Restart.Scm*`, `AnalysisFiles.ScmIdentityRoundTrip`). Gates 1–4 compare the program with the
reference in the case `scm_cu111_srp48_small`, on the CPU and the GPU ([validation.md](validation.md)).
How to use it: [scm.md](scm.md). Values and atoms read from the example files
and from synthetic multi-configuration files, and ΔV at every point of the four reference runs (the
example slab with rescaling on and off, synthetic slabs of versions 3 and 2), are bitwise equal to
the reference's (the r1727-3d00331 objects driven by `tools/fortran_reference/scm_driver/`; tests
`tests/scm/`), also in the fast-math build. ΔV has no deviation from the Fortran. On the example
runs (768 points), the system parameters are bitwise the Fortran's, V is the Fortran's within the
CRP's tolerance (the few-ulp difference of the CRP library, scalar cos against libmvec, see "CRP
library" above; 4.4e-14 of max(|V_CRP|, 1 eV), tolerance 3e-13), and V − V_CRP within 0.91 of its
rounding bound, ε/2·(|V| + |V − V_CRP|) summed over both codes
(`tests/scm/test_scm_potential_reference.cpp`).
Open physics questions: [scm_open_questions.md](scm_open_questions.md).

- SCM D1: the SystemID's spelling. The Fortran selects the PES case-insensitively
  (`H2SurfaceSystem.f90`, `.SEQ.`) but reads the SCM keys, and sets `EnabDistSurfPES` (default
  false, `globaldata.f90`), only for the exact spelling `CRPDistrtSurface`
  (`InputNew.f90 ReadInput`, `.EQ.`). With another spelling `Potential.f90` never calls
  `SetupDistPESModule`: the parameter file and the slab's atoms are never read, and ΔV = 0 (its
  atom loop runs zero times). Only the header of the default slab file `./SlabPos.dat` is read
  (`InitialiseDistPESModule`; the run stops if that file is missing or not FCC111), and its a_T
  still rescales the grid and the CRP's (u, v) (`EnableSurfExpan` defaults to true); there is no
  message. The C++ matches the SystemID case-insensitively everywhere, and an SCM key with any
  other SystemID is an error naming it. Tests: `Input.ScmD1KeysOnlyWithCrpDistrtSurface`,
  `ScmCrpPotential.ScmD1FactoryIsCaseInsensitive`.
- SCM D2: surface symmetry. The potential's point group is the CRP data set's, which the Fortran
  also uses for `UseSymmetry`: it switches the symmetry off for C3v ("not implemented"; with `nPhisOptimal` it
  stops instead, input Q2) and would
  symmetrise the distorted potential of a C6v data set (a latent bug: the distorted slab has no
  symmetry). The C++ keeps the CRP's point group (input checks, report) and rejects
  `UseSymmetry: true` with `CRPDistrtSurface`, naming it. Test: `Input.ScmD2UseSymmetryRejected`.
- SCM D3: ΔV in the gas-phase potential V_asy. The Fortran evaluates V_asy at (0, 0, z_asymptotic, r,
  π/2, 0) with ΔV in the runs that compute the potential, but without it in an analysis-only run
  (`onlyAnalysis`, nread = 2), which skips `SetupDistPESModule` (`Potential.f90`); its `.pes` cache is
  never read (SCM D11). The C++ includes ΔV in V_asy in every run mode, and stops with an error
  naming `PosFilepath` (exit code 2, after the set-up report and before the 6D potential) when ΔV
  changes V_asy at any of its points (V ≠ V_CRP there): a slab atom that reaches the gas phase would
  make the gas-phase states depend on the slab. So every run the C++ accepts has the same V_asy in
  both codes and in every run mode. A write2DPES run stops before this check, as the Fortran stops
  before it computes V_asy: the `asymptotic_potential.dat` it writes (only the plots' energy
  reference; the Fortran writes none) is not checked. With `UseSwitching` the same check covers the points where the
  switch takes its V_gas, at the PES's own zasymp (`Potential.f90 switchPotentialToGasPhase`; ΔV is
  in it in both codes, but it must not depend on the slab either). The set-up report also gives the
  largest |V − V_CRP| on the plane Z = z_asymptotic over the grid's (x, y, θ, φ) and its
  r < ROptStart, with a warning above 1 meV. The example slab on the grid of `crp_cu111_srp48_small`
  from Z = 0.5 bohr: unchanged at all 96 points (48 at z_asymptotic = ZmaxSwitch = 11.9 bohr, 48 at the
  data set's zasymp = 12.28 bohr; the highest kept atom lies at 0.94 bohr, the pair functions reach
  10.46 bohr), 4.841e-05 eV on the plane (potential-only run, 2026-11-14). Tests:
  `ScmDiagnostics.ScmD3ChangedAsymptoticPointsAreAnError`, `.ScmD3SwitchGasPhasePointsAreChecked`,
  `.ScmD3NanIsAnError`,
  `.ScmD3ExampleLeavesTheAsymptoticPotentialUnchanged`, `.ScmD3RaisedAtomIsAnError` (the example's
  origin atom raised to z = 2 bohr), `.ScmD3RaisedAtomStopsEveryRunMode`.
- SCM D4: the units of ΔV, kept. The Fortran converts ΔV from hartree with the precise factor
  (`/ Constants_eV2Ha`, 0.036749308286; `DistortedSurfaceWrapper.f90 GetCRPDistSurfPotential`) and
  the program then converts V back to hartree with the legacy 27.2114 (`Potential.f90`), so ΔV
  carries a net factor 1 − 1.27e-7; the CRP term leaves the CRP library in eV with its own
  27.2113961. The C++ does the same, bitwise (`units::precise.hartree_to_ev`, a division). Tests:
  `ScmPotentialReference.ScmD4ValueIsCrpPlusDeltaVInEvBitwise`, `.DeltaVTermWithinItsRoundingBound`
  (with the legacy factor instead, 354 of the 384 points of each example run fail).
- SCM D5: position-file versions. The Fortran reads versions 1, 2 and 3 (`SCM_IO.f90 ReadSCMSlab`);
  version 1 generates the ideal lattice from the order of the atoms, with bugs (an INTEGER bulk
  layer spacing, `uCelly` used for `uCellx`, two layers hard-coded). The C++ reads version 3 (the
  example file) and version 2; version 1 is an error naming `PosFilepath` that advises version 3.
  Test: `ScmPositionFileErrors.ScmD5OnlyVersions3And2`.
- SCM D6: where the Fortran continues silently, the C++ stops with an error or does not cut:
  - a configuration number (`PosFileSlabNum`) ≤ 0: the Fortran reads configuration 1 (its skip
    loop in `ReadSCMSlab` runs zero times). Test: `ScmPositionFileErrors.ScmD6ConfigurationAtLeast1`;
  - `MaxNumSurfAtoms` ≤ 0 in a version 2 file: the Fortran uses no atom, ΔV = 0 everywhere. Test:
    `ScmPositionFileErrors.ScmD6MaxNumSurfAtomsAtLeast1`;
  - a version 2 configuration without an atom of layers 1–2: the Fortran's `ReadSCMSlab` (CASE(2))
    has no zero-atom check, so ΔV = 0 (version 3 stops in both, "No atoms in SCM range"). Test:
    `ScmPositionFileErrors.ScmD6Version2ConfigurationWithoutLayer1Or2Atom`;
  - a layer index ≤ 0: the Fortran keeps the atom and indexes `Pars(0)`, out of bounds. The C++
    checks every atom of the configuration read, also one outside the cut-off. Test:
    `ScmPositionFileErrors.ScmD6LayerAtLeast1`;
  - P17 ≥ P18 in the parameter file: `SCM_Types.f90 Setup_3Body_Rydberg_Par` clamps r with
    IF/ELSE IF and no check, so every r ≥ P17 becomes P18. Test:
    `ScmParameterFileErrors.ScmD6ClampRangeMustBeIncreasing`;
  - the file paths: the Fortran cuts them at 100 characters (the `CHARACTER(100)` arguments of
    `InitialiseSCMModule`); the C++ uses them in full. Test: `ScmFiles.ScmD6LongPathsAreNotTruncated`;
  - the slab's lattice constant a_T (line 3 of the position file) ≤ 0 with `EnableSurfExpan`: the
    Fortran uses it unchecked as the lattice constant of the grid and in s = a_T/a₀
    (`SCM_Wrapper.f90 SetSCMCRPParameters`); the C++ stops, naming `PosFilepath` (without
    rescaling a_T is not used). Test: `Input.ScmD6SlabLatticeConstantPositiveWhenRescaling`.
- SCM D7: `DistortedPESMode` 1 (SCM) only, as in the Fortran, which stops for any other value
  ("Unknown mode for distorted PES", `InputNew.f90 ReadInput`, exit status 0); the C++ names the
  key. Test: `Input.ScmD7OnlyMode1`.
- SCM D8: the Fortran's checks of the parameter file's first line, kept. It must start with
  `VERSION` in columns 1–7 (case-sensitive); the version is read list-directed from column 8.
  Without the tag the Fortran assumes version 1 and rejects it ("not (yet) supported"), as every
  version other than 2. The C++ rejects the same files, naming `SCMParFilepath`. Tests:
  `ScmParameterFileErrors.ScmD8VersionTag`, `.ScmD8OnlyVersion2`.
- SCM D9: the slab against the CRP lattice, a check the Fortran does not have. ΔV subtracts the
  pair energies of the slab's ideal atoms, so they must be the lattice the CRP potential describes.
  The C++ requires the ideal top layer on the CRP lattice (a₀, skew angle γ, a site at the origin,
  z = 0) and, with a C3v data set, the ideal second layer one interlayer spacing lower under the
  site (1/3, 1/3) of the CRP's fcc stacking (a mirrored stacking would swap the fcc and hcp
  hollows in the subtracted term); a C6v data set describes one layer, so only the top layer is
  checked. The distance of each ideal atom from its site is computed when the potential is built
  (`scm_diagnostics.*`, kept for the report): above 1e-5 bohr a warning, above 1e-3 bohr an error
  naming `PosFilepath`; the set-up report prints the largest deviation and the warning. The example slab lies within 1.2e-6 bohr of the SRP48 lattice (its file
  uses bohr = 0.529177210903 Å, the CRP library 0.529177249 Å: 7.2e-8 relative, at 15.8 bohr from
  the origin). The synthetic slabs of the Fortran reference runs have their ideal atoms on their own
  lattices (4.95 and 4.85 bohr): the Fortran accepted them with the SRP48 data set, the C++ refuses
  them. Tests: `ScmLatticeCheck.*`, `ScmCrpPotential.ScmD9ExampleSlabIsOnTheSrp48Lattice`,
  `Input.ScmD9IdealAtomsOnTheCrpLattice`, `ScmPotentialReference.SyntheticSlabsAreNotOnTheCrpLattice`.
- SCM D10: the jump of V at the cell edges, reproduced. The x, y grid repeats one distorted cell, so
  V steps where the periodic copies meet ([scm_open_questions.md](scm_open_questions.md) Q2). The C++
  computes V as the Fortran does and its set-up report gives the jump |V(t·a, 0) − V(t·a, a)| and
  |V(0, t·a) − V(a, t·a)| at Z = 2.25, 3 and 4 bohr, r = 1.95 and 1.4 bohr, θ = 90°, 12 points t per
  edge and 12 φ (15° steps): the largest, and the largest where both sides lie below min V_asy +
  EMaxWP + 0.5 eV (accessible). The example on the grid of `crp_cu111_srp48_small` (EMaxWP 0.9 eV)
  at (2.25, 1.95) bohr: 1.10 eV, 0.61 eV where accessible (potential-only run, 2026-11-14). Q2's
  0.68 eV is the jump with both sides below the gas phase + 1.5 eV on its own sampling; with that
  margin over min V_asy and its 15° φ steps the C++ finds 0.700 eV, and the jump of Q2's figure pair
  ((2a/3, 0) | (2a/3, a), φ = 0) is 0.68 eV within 0.005 eV (test). Tests:
  `ScmDiagnostics.ScmD10JumpOfAKnownRamp`, `.ScmD10ExampleJumpNearTheBarrier`.
- SCM D11: no `.pes` cache. The Fortran writes the PES of an SCM run to a `.pes` file with six extra
  SCM records, and looks for it in a later run, but in 5.24 never reads it: the lookup name uses
  `ParameterVersion` 0, which `SetupSCMModule` sets only later (an upstream bug), and a renamed copy
  is refused too (version 2 ≠ 0). The C++ has no `.pes` cache: every run computes the potential.
  `tools/fortran_reference/extract_pes.py`, which reads the Fortran's `.pes` for gate 1, detects the
  six records by counting records and copies them into `#` lines of `pes_reference.txt`; any future
  `.pes` import must refuse SCM files whose six records do not match the input. Tests:
  `ScmDiagnostics.ScmD11PotentialOnlyRunWritesNoPesCache`, `FortranReference.ExtractPesScmRecords`.
- SCM D12: `SCMParFilepath` and `PosFilepath` are required. The Fortran defaults to
  `./params.dat` and `./SlabPos.dat` (`globaldata.f90`); a stray file in the working directory
  would be picked up without a message. Paths are relative to the working directory, as
  `CRPlibDataSet`. Test: `Input.ScmD12PathsRequired`.
- SCM D13: `HomoNuc: false` is an error with `CRPDistrtSurface`. The Fortran places the two atoms
  symmetrically about the grid point (`SCM_Wrapper.f90 ConvertCoMToXYZ`), the centre of mass only
  for equal masses; whether HD is meant this way is an open question to the authors. (The same
  question applies to `CRPlibrary` with HD.) Test: `Input.ScmD13HomoNucFalseRejected`.
- SCM D14: slab size and surface. The Fortran requires nz ≥ 2 (`UsedLayers .GT. SlabAtomSize(3)` in
  `ReadSCMSlab`); so does the C++, which also requires nx, ny ≥ 1 in version 3 (the Fortran
  multiplies the three sizes: two negative ones give a positive atom count). Not checked by the
  Fortran: an FCC111 slab with a CRP data set that is not hexagonal; the C++ requires a C3v or C6v
  data set with `CRPDistrtSurface`, naming `CRPlibDataSet`. Tests:
  `ScmPositionFileErrors.ScmD14NzAtLeast2NxNyAtLeast1`, `Input.ScmD14HexagonalDataSet`.
- SCM D15: deep holes where the CRP clamps Z or r, reproduced. The CRP library clamps Z below its
  Zmin and r outside Rmin .. Rmax (0.47, 0.76 and 4.35 bohr for SRP48; it evaluates Z < Zmin + 1e-12
  at Zmin + 1e-12, r < Rmin + 1e-12 at Rmin + 1e-12 and r > Rmax − 1e-12 at Rmax − 1e-12), while ΔV
  uses the true Z and r (`SCM_Wrapper.f90 GetSCMPotential`), so V has holes of hundreds of eV in both
  regions ([scm_open_questions.md](scm_open_questions.md) Q3). The C++ computes the same V, and its
  set-up report gives the lowest V − V_CRP over the grid points of the 6D potential in two disjoint
  sets that together hold every point where the CRP clamps (with the library's own comparisons):
  - the Z planes below Zmin, at the r the CRP does not clamp: a warning when the Z grid starts below
    Zmin; advice: ZStart ≥ Zmin, or `ImposeVMin`. The example on the grid of
    `crp_cu111_srp48_small` from ZStart = −0.55 bohr (7 planes): −335 eV at Z = −0.55 bohr, r = 2.0
    bohr, θ = 57.4° (potential-only run, 2026-11-14);
  - every Z plane at the r the CRP clamps (below Rmin or beyond Rmax): one report line, with whether
    a point beyond Rmax lies inside the r absorber (the grid points where it is applied:
    ROptStart ≤ r ≤ ROptEnd, none with nR = 1), but no warning, because grids usually reach beyond
    Rmax: the r absorber lies at large r (the example's at 4.2–9.8 bohr). Only the grid's first φ is
    scanned (every (x, y) and θ): all φ would cost about as much as the 6D potential. The example
    from ZStart = 0.5 bohr: −232 eV at Z = 1.55 bohr, r = 5.8 bohr, θ = 57.4°, beyond Rmax inside
    the r absorber (potential-only run, 2026-11-14).

  Tests: `ScmDiagnostics.ScmD15LowestBelowZminOfAKnownHole`, `.ScmD15ScansSplitAtTheLibrarysClamp`,
  `.ScmD15LowestOutsideTheRRangeOfAKnownHole`, `.ScmD15EmptyRAbsorber`, `.ScmD15ExampleHolesBelowZmin`.
- Reader differences without an ID (tests in `ScmPositionFile.*` and `ScmParameterFileErrors.*`):
  - Not reproduced: version 3's temporary arrays in the Fortran hold nx·ny·2 atoms, so a file with
    more atoms of layers 1–2 inside the cut-off overflows them; the C++ has no such limit.
  - Version 2: the Fortran keeps atoms of layers below the second and skips them in the potential
    loop (`SCM_Potential.f90 SCM_SurfInteract_3Body`, before any arithmetic); the C++ drops them
    while reading. The same ΔV; only the atom count differs.
  - Kept: the atoms start on line 4 even when a header statement spans lines (the Fortran reads
    the header, re-opens the file and skips three records); the cut-off test is
    ((x² + y²) + z²) < c² on the distorted position, as in the Fortran (other forms, among them
    the FMA contractions of a fast-math build, decide boundary atoms differently).
  - The shared list-directed reader (`src/fortran_text/`) rejects input that gfortran accepts:
    repeat counts, null values, `/`, NaN and Infinity, and an exponent without its letter
    (`1.0+3`, which gfortran reads as 1000). It cuts neither line 1 of the parameter file at 100
    characters nor `SlabFileTag` and `SlabSurfStruct` at 80 (`CHARACTER(80)`), and compares the
    structure without blank padding: a quoted `'FCC111 '` passes the Fortran's check
    (`GetSurfaceParameters`) but not the C++ one.

## PES morphing (`src/potential/potential_morphing.*`, key `PESMorphing`)

The port of `Potential.f90 MorphPotential` (upstream since 5.21): at every (Z, r) of the interaction region V is
expanded in spherical harmonics times plane waves of the (x, y) grid, chosen coefficients are scaled and shifted with
Gaussian weights in Z and r, and V is transformed back, after the PES and before the switching and the limits, as in
the Fortran. The default mode reproduces the Fortran, physics Q3 (a) and (b) included; gates 1 and 2 compare it with
the reference in `cu111_dailight_morph_small`, `_oblique` and `_hetero`, gates 3 and 4 in `cu111_dailight_morph_short`
([validation.md](validation.md)). How to use it: [pes_morphing.md](pes_morphing.md).

- Kept (Fortran semantics): the checks of the terms are those of `MorphPotential`, in its order: MJMax = JMax, then
  J ≤ JMax, J ≥ 0, mJ ≤ J, mJ ≥ 0, mJ ≤ MJMax (cannot fail after the others; kept), n ≤ nX/2 − 1, m ≤ nY/2 − 1,
  n ≥ 0, m ≥ 0; and its warnings: cons \< −1, eps \< −1, an odd J with a homonuclear molecule. The Fortran compares
  `Setup_MjMax`, which points to the input value `mjmaxw` (`globaldata.f90`): an absent `MJMax` (default −1) or a
  negative one has become JMax in `InputNew.f90 ReadInput`, an explicit 0 has not and fails, in both codes. The Fortran
  stops on these errors with exit status 0 (`ERROR` → `AbortWithError` → `STOP`), the C++ with exit code 2. Tests:
  `Checks/MorphingViolation.IsRejected/*`, `Input.PesMorphingWithMJMaxAbsentOrNegativeIsValid`,
  `Input.PesMorphingWarnings`.
- morph D1<a id="morph-d1"></a>: input keys instead of a file. The Fortran morphs when the run directory holds
  `pesmorphparameters.dat` (no input key); the C++ reads the same ten fields per term from `PESMorphing` (a list of
  objects) and the mode from `PESMorphingMode`, so the terms are part of the input, the restart identity and the output
  files (`analysis.json`, `run_info.json`). A
  `pesmorphparameters.dat` in the working directory is ignored with a warning. Tests: `Input.PesMorphingIsRead`,
  `Input.PesMorphingFortranFileIsReportedAsIgnored`.
- morph D2<a id="morph-d2"></a>: `UseSymmetry` is refused (an input error). The Fortran's morph loops run over all
  nX·nY (x, y) points while the potential holds only the representatives, so they read and write out of bounds
  (physics Q3 (c), from reading the code; not run). Test: `Checks/MorphingViolation.IsRejected/UseSymmetry`.
- morph D3<a id="morph-d3"></a>: the `Corrected` mode, an option (`PESMorphingMode: "Corrected"`); the default,
  `"Fortran"`, reproduces the Fortran. Corrected transforms back only the change of the chosen coefficients and adds it
  to V, so V where no term acts stays bitwise unchanged (physics Q3 (a) fixed), and applies `cons` once per distinct
  coefficient (Q3 (b) fixed); the k-fold `eps` of zero indices, the authors' convention, is kept. Tests:
  `PotentialMorphing.CorrectedZeroTermLeavesThePotentialBitwise`, `.IsotropicConsOnceCorrectedEightTimesFortran`,
  `.CorrectedEpsTermsMatchTheClosedForm`.
- morph D4<a id="morph-d4"></a>: `wdthZ` and `wdthR` must be positive (an input error). The Fortran divides by them
  without a check: a zero width gives NaN weights, a negative one a weight of the wrong sign (inferred from the
  formula of `RWeight`, `ZWeight`; not run). Tests: `Checks/MorphingViolation.IsRejected/WidthZZero`, `/WidthZNegative`,
  `/WidthRZero`, `/WidthRNegative`.
- morph D5<a id="morph-d5"></a>: not ported: when the run directory also holds `plot_pes.dat` (six lines of
  minimum and maximum of x, y, θ, φ, Z, r), the Fortran writes the morphed V (before switching) in that box to
  `PES_plotting_data.dat`. The C++ writes V on the grid with `writePotential` and `PlotSites`
  ([output_files.md](output_files.md)).
- morph D6<a id="morph-d6"></a>: errors of the round trip. The Fortran stops with `ERROR` ('Imaginary part of the
  potential is non-zero') inside its OpenMP loop when a back-transformed value has |Im| > 1e-12 (exit status 0). The
  C++ checks the same limit at the same place (the θ-weighted values), finishes the parallel loop and throws, naming
  the lowest failing (Z, r) point, the same at any thread count. A non-finite V is refused before the transform, with
  its (Z, r) point (the Fortran's check, `ABS(aimag(...)) > 1e-12`, is false for a NaN, so the NaN would spread through
  the transform to every value of the point; inferred, not run). Test:
  `PotentialMorphing.NonFinitePotentialIsAnError`.
- morph D7<a id="morph-d7"></a>: the `.pes` cache. The Fortran morphs inside `computeThePES`, which runs only when no
  cached `.pes` file is read, and the cache name (`GetPESStringName`: grids, lattice, JMax, MJMax) does not record the
  morph: a run with a morph file that finds a cache skips the morph, and a cache written by a morphing run is read
  as the PES by later runs without one (from reading the code; not run). The C++ has no cache
  ([Not ported: `.pes` file caching](#not-ported-pes-cache)) and always morphs.

## Upstream changes after 5.19

The port started from 5.19; the reference is now 5.24 at svn r1727. The port status of every
upstream change since 5.19 (ported, a deviation listed here, or not ported, and what such an input
does in the C++ today) is in [upstream_sync.md](upstream_sync.md).
