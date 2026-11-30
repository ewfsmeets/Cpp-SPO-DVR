# Upstream sync

The Fortran SPO-DVR code continues upstream. This page names the upstream commit the C++ port is
up to speed with: every upstream change up to that commit has been reviewed, its port status is
in the table below, and the Fortran reference data of the regression tests come from it
([validation.md](validation.md#reference-data)). The port started from version 5.19.

| Item | Value |
|---|---|
| Upstream repository | the git-svn mirror of the SPO-DVR SVN trunk (Leiden), branch `master`; a local clone (`SPODVR_FORTRAN_MIRROR`; how to get it: [tools/fortran_reference/README.md](../tools/fortran_reference/README.md#getting-the-fortran-code)), updated with `git pull` and never built in |
| Upstream commit | `3d003315c155ca8e85d90ae3e14d80357c83793e` |
| svn revision | r1727 |
| Date | 2026-11-23 |
| Version | 5.24 plus the fine-analysis sign fix of r1713 (`s1_real` → `s1_imag` in `Analyzor.f90 smatrix_calc`) and the input-check and analysis fixes of r1714–r1727 (below) |
| Reference install | `r1727-3d00331`, built with `-O3` ([tools/fortran_reference/README.md](../tools/fortran_reference/README.md)) |

The pin itself lives in
[tools/fortran_reference/reference_config.sh](../tools/fortran_reference/reference_config.sh)
(`FORTRAN_BUILD_COMMIT`, `FORTRAN_BUILD_SVN`); `tools/check_docs.py` (check `upstream-pin`) fails
when this page names another commit or svn revision, or when the runs use another install than
the pinned build (`FORTRAN_REF_ID` ≠ `FORTRAN_BUILD_ID`).

## Newer upstream commits

With `SPODVR_FORTRAN_MIRROR` set to the local clone of the mirror:

```bash
git -C "$SPODVR_FORTRAN_MIRROR" pull                                               # update the mirror
git -C "$SPODVR_FORTRAN_MIRROR" log --oneline 3d00331..master                      # commits after the pin
git -C "$SPODVR_FORTRAN_MIRROR" diff -w 3d00331 master -- sources.dir/SOURCES.dir  # their source changes
```

On 2026-11-23 the mirror's `master` was `3d00331` itself: no newer commit. Each newer change gets a
row below; moving the reference to a newer commit follows the recipe in
[tools/fortran_reference/README.md](../tools/fortran_reference/README.md#moving-the-reference-to-a-newer-upstream-commit).

## Port status of the upstream changes since 5.19

5.19 is git `601d833` (svn r1572, 2023-07-13). Up to `dce0ecc` (r1713), 43 commits changed
`sources.dir/SOURCES.dir` (`git -C "$SPODVR_FORTRAN_MIRROR" log --oneline 601d833..dce0ecc -- sources.dir/SOURCES.dir`),
and 10 more up to `3d00331` (r1727; the first rows of the table below);
many source files changed only by the GPL 3 license header (f52dbf3, 2025-09-19). For inputs that
use only 5.19 features, the operators, absorber formulas, input defaults and file formats are
unchanged: built with `-O3`, 5.24 reproduces the 5.19 results bitwise on every gate case (checked
2026-11-11), except the signs that the `s1_imag` fix changes and the stdout labels. The status is
one of:

- **ported**: the C++ does what the reference does;
- **deviation**: the C++ does it differently on purpose; the ID is defined in
  [fortran_deviations.md](fortran_deviations.md);
- **partly ported**: the last column says which parts the C++ has and which not yet;
- **not ported**: the last column says what such an input does in the C++ today, or why the
  change does not concern the C++ ("not relevant");
- **not planned**: decided not to port; [port_status.md](port_status.md) gives the reason.

The last two rows are 5.19 features the port lacks, listed for completeness: the flux analysis
waits for a new design ([flux_analysis_findings.md](flux_analysis_findings.md)); [port_status.md](port_status.md)
gives the status of each of the others.

| Upstream change | Commit, date | Status | In the C++ today |
|---|---|---|---|
| Analysis limits: the highest analysed j searched from `jin`, not 0 (`GasPhase.f90 SetupAsympWF`) | 3d00331 (r1727), 2026-11-23 | **ported** | `highest_open_rotational_level` (`src/gasphase/gas_phase.cpp`); [fortran_bugs/analysis_limits.md](fortran_bugs/analysis_limits.md) |
| Analysis limits: `JIn >= JMax`, `VIn >= VAna`, `JIn >= JAna` are input errors (were `>`; `InputNew.f90 ValidateInput`) | ed825d2 (r1726), 2026-11-23 | **ported** (plus **deviation** analysis D3: VIn = nR − 1 is an input error) | input errors (exit code 2), the same messages |
| Stdout label `(nproj = 2)` → `(nproj = 1)` of the specular tolerance line | 8c2b3fe (r1725), 2026-11-22 | **not ported** | not relevant: the C++ prints no such line; the reference comparison maps it (`LABELS_R1725` in `tools/fortran_reference/refdata.py`) |
| ChangeLog entries only | a4f5c85, a831105, 380e938, a04bf2d (r1721–r1724), 2026-11-21/22 | **not ported** | not relevant |
| On-the-fly S matrix: the initial state's phase (every v) referred to the fixed specular analysis line instead of ZAnalysis (`Analyzor.f90 smatrix_calc`, `zRef`) | a338f5d (r1720), 2026-11-21 | **ported** (the C++ did so before: [analysis D2](fortran_deviations.md#analysis-d2), which now concerns the fine analysis only) | the same elements; gate 4 compares them with `fortran_fort25.txt` |
| `deltaEFluxAna <= 0.0` an input error (exact; was `< 0`) | 040459b (r1719), 2026-11-19 | **ported** (was [flux Q2](fortran_deviations.md#flux-q2)) | the same check |
| Absorber energies: `ZOptEnergy`, `ROptEnergy`, `ZSpOptEnergy`, `ZSpOptLowEnergy` `<= 0.0` input errors (exact; were `.RLT. 0`); `ZOptLowEnergy` keeps `.RLT. 0` | a2562fd (r1718), 2026-11-19 | **ported** (was absorber D1) | the same checks |
| Low-Z absorbers switched on only for Start < End (was ≤) | 020c39a (r1717), 2026-11-19 | **ported** (Start = End stays an input error: **deviation** low-Z D2) | Start = End is an input error, as before |
| `NrOfEs < 2` an input error, also for NrOfEs = −95 (the `Constants_NEN95` exception removed) | 815f871, 8650592, 040459b (r1715, r1716, r1719), 2026-11-19 | **ported** (was [analysis D1](fortran_deviations.md#analysis-d1)) | the same check; the C++ no longer has the −95 energy choice |
| Flux input checks: `EMinFluxAna > EMaxWP`, `EMaxFluxAna < EMinWP` and `EMaxFluxAna > EMaxWP` added, the reversed check `EMaxFluxAna < EMaxWP` removed | b817834 (r1714), 2026-11-19 | **ported** (was [flux Q1](fortran_deviations.md#flux-q1)) | the same checks |
| `RStart = 0` rejected (`InputNew.f90 ValidateInput`: `.RLE.` instead of `<`) | 9761502, 2025-11-25 | **ported** | `RStart ≤ 0` is an input error (exit code 2), with the 1e-12 tolerance of `.RLE.` (`src/input/validate.cpp`) |
| Fine-analysis interpolation of Im S: `s1_real` → `s1_imag` (`Analyzor.f90 smatrix_calc`) | dce0ecc, 2026-11-09 | **ported** | fixed in the C++ before upstream, together with the two other interpolation bugs, which the reference keeps ([fortran_bugs/fine_analysis.md](fortran_bugs/fine_analysis.md)) |
| Optical potentials at the low end of the Z grid, scattering and specular (keys `ZOptLow…`, `ZSpOptLow…`) | c441b95 and fixes, 2025-09-12 to 09-14 | **ported** (its input checks: **deviations** low-Z D1–D4) | on the CPU and the GPU; gates 3 and 4 compare it with the reference in the case `cu111_dailight_short_lowz` ([validation.md](validation.md#gate-3-the-low-z-absorbers)); the Fortran's silent cases are input errors (low-Z D1–D3) |
| PES morphing (`Potential.f90 MorphPotential`): no input key, runs when `pesmorphparameters.dat` is in the run directory | 27d57d6, 2024-02-01 (tool acc06c9) | **ported** (**deviations** morph D1–D7; Fortran behaviour kept in the default mode: [physics Q3](fortran_bugs/physics_q3_morphing.md) (a), (b)) | the input keys `PESMorphing` (the file's ten fields per term) and `PESMorphingMode` (`"Fortran"`, the default, or `"Corrected"`, which fixes physics Q3); a `pesmorphparameters.dat` is ignored with a warning; `UseSymmetry` is refused. Gates 1 and 2 compare it with the reference in `cu111_dailight_morph_small`, `_oblique` and `_hetero`, gates 3 and 4 in `cu111_dailight_morph_short` ([validation.md](validation.md#gate-1-pes-morphing)). Use: [pes_morphing.md](pes_morphing.md) |
| Distorted-surface (SCM) CRP potential, SystemID `CRPDistrtSurface` (keys `DistortedPESMode`, `SCMParFilepath`, `PosFilepath`, `PosFileSlabNum`, `EnableSurfExpan`, `SCMCutoff`) | 41e39e5, 2023-09-05 (example files c472cfe) | **ported** (**deviations** SCM D1–D3, D5–D7, D9, D11–D14; Fortran behaviour kept: SCM D4, D8, D10, D15) | the potential (V = CRP + ΔV), its input keys ([input_schema.md](input_schema.md#scm-keys-systemid-crpdistrtsurface)), the set-up report and the SCM identity in the restart files and analysis.json, on the CPU and the GPU; gates 1 to 4 compare it with the reference in the case `scm_cu111_srp48_small`, gates 1 and 2 also with rescaling off ([validation.md](validation.md#gate-1-the-scm-distorted-surface)). Not ported: position-file version 1 (an input error, SCM D5) and the `.pes` cache (SCM D11). Use: [scm.md](scm.md); open physics questions: [scm_open_questions.md](scm_open_questions.md) |
| PESes `H2W110` (H₂/W(110), vdW CRP) and `HW110` (H/W(110)) | 947d613, 2024-06-24; 8ed9de3, 2025-09-17; fixes to 2025-11-28 | **not ported** | unknown system ID (input error, exit code 2); the data files are in `potentials/H2W110.dir` |
| Build: `GNU.mk` `O3FLAGS = -Ofast -mtune=native -march=native` instead of `-O3` (fast-math and FMA) | 3b3a8c0, 2026-02-05 | **not ported** | not relevant: the C++ uses strict floating point without FMA; the reference install is built with `-O3` ([validation.md](validation.md#reference-data)) |
| Averages: the norm, ⟨Z⟩ and ⟨r⟩ reductions with `SCHEDULE(STATIC,1)` (`Averages.f90`) | 8c6d5b6, 8abe04a, 2024-02 | **not ported** | not relevant: the C++ sums in its own fixed order; the 5.24 averages of the five propagation cases of the 2026-11-11 comparison equal the 5.19 ones ([validation.md](validation.md#reference-data)) |
| OpenMP `DYNAMIC` → `STATIC,1` in `SplitOperator`, `KineticOp`, `WaveFunction`, `Potential`, `FluxAnalyzor` | 7ec514c, 2024-02-07 | **not ported** | not relevant: independent loops, results unchanged |
| Specular Z absorber loop over all Z points (`Absorption.f90`) | be75c78, 2025-09-13 | **ported** | the specular Z factors are applied at every Z point on the CPU and the GPU; for inputs without a low-Z absorber the results are unchanged (the factor is exactly 1 outside the absorbers) |
| FFTs through oneMKL (Intel compiler builds) | a614a65, 2023-09-06 | **not ported** | not relevant: FFTW builds are unchanged, and the C++ has its own FFT layer (oneMKL's FFTW3 interface or FFTW) |
| FFT wrappers: typed dummies, the in-place r2c/c2r and real-to-real paths of `fftw_2_scs.f90` now stop with an error, an allocation fix of the strided real FFTs in `ffts.f90` | 4834d19, 2025-09-21; 3862347, acd72f0, 2023-12 | **not ported** | not relevant: the C++ has its own FFT layer, and 5.24 built with `-O3` reproduces the 5.19 results bitwise |
| PES4Cu100 (`H2Cu100PES4`) and the NAG library removed; fixed-format compiles dropped; make files renamed (`GFORTRAN.mk` → `GNU.mk`) | 6b5c2cf, 2023-09-06; 11ed220, 5fe2c9d | **not ported** | not relevant: never ported (`H2Cu100PES4` is an unknown system ID) |
| Stdout labels and columns (absorber lines, lattice "U/V" labels, grid start and end indices, the NAG and MKL lines) | 293f410 and others, 2025-09 | **not ported** | not relevant: the gates read none of the changed lines; the reference comparison maps them (`LABELS_519_TO_524` in `tools/fortran_reference/refdata.py`) |
| Dead code removed (`MyFunctions.f90 LengthOfVectorSquared`, `TransToCoordSystem`) | ab47c48, 2026-10-25 | **not ported** | not relevant |
| Flux analysis (`FluxAnalyzor.f90`: reaction probability at r_c, its (x, y) density, flux restart files); already in 5.19 | — | **not ported** (its input checks: **deviations** flux Q1, flux Q2) | a propagating run (new or restart) with `doFluxAnalysis: true` stops with exit code 3 once the input checks have passed; analysis-only and potential-only runs ignore the flux keys. A port was validated and reverted (2026-11-14): with ProjOp 2 the Fortran's flux leaves out the initial channel ([flux_analysis_findings.md](flux_analysis_findings.md)) |
| Other 5.19 features: the `.pes` potential cache, ProjOp 1, MPI, the data-file PESes | — | **not ported** (ProjOp 1 and MPI: **not planned**) | the potential is always computed (a `.pes` file is ignored); ProjOp 1 is rejected ([fortran_deviations.md](fortran_deviations.md)); OpenMP only; the other PESes are unknown system IDs (their data files are in `potentials/`) |
| write2DPES (a 2D cut of the PES, then stop); already in 5.19 | — | **ported** | `pes_cut_2d.dat`; the keys, defaults and checks as `InputNew.f90` |

<details>
<summary>Details of the new upstream features (keys, defaults, quirks)</summary>

- **Low-Z optical potentials** (`InputNew.f90 ReadInput`, `Setup.f90`, `Absorption.f90`).
  - Keys: `ZOptLowStart`, `ZOptLowEnd`, and `ZOptLowEnergy` or `ZOptLowFactor`; the same four as
    `ZSpOptLow…` for the specular grid. They are not pre-registered, so a `DVR.inp` needs
    `Name : REAL : value;`.
  - Switched on only when Start and End are both given with Start < End (Start ≤ End up to r1716);
    then Start ≥ ZStart, End ≤ ZAna and Energy or Factor are required, with `ZOptLowEnergy` ≥ 0 (to
    1e-12, `.RLT.`) and `ZSpOptLowEnergy` > 0 (exact, since r1718).
  - At the same Z the low-end value overwrites a high-end absorber value instead of adding to it.
- **PES morphing** (`Potential.f90 MorphPotential`, examples in upstream `tools.dir/morphing`).
  - It scales or shifts FBR coefficients (J, mJ, n, m) with Gaussians in Z and r, after V is
    computed and before the switching, and needs MjMax = JMax. The file holds the number of terms, then one line
    `n m J mJ maxZ wdthZ maxR wdthR cons eps` per term; a second file `plot_pes.dat` makes it write the morphed V
    in a box to `PES_plotting_data.dat` (not ported, morph D5).
  - From reading the code: it runs before the `.pes` cache is written, the cache name does not
    record it (morph D7), and its loops assume the full (x, y) grid (`UseSymmetry`; morph D2, physics Q3 (c)).
- **SCM** (`DistortedSurfacePES.dir`, SystemID `CRPDistrtSurface`): a CRP data set plus a
  parameter file and a file of surface atom positions. The keys are read only for that SystemID.
  In the CRP library it adds only an accessor for the interlayer spacings (`CRP_QD_Wrapper.f90`).
- **H2W110, HW110** (`H2W110PES-vdW.f90`, `HonW110PES-vdW.f90`): C2v; they read their data files
  from `potentials/H2W110.dir`. HW110 builds on the H₂ PES.

</details>
