# Validation against the Fortran code

The C++ program is checked against the original Fortran program (upstream SPO-DVR 5.24 at svn
r1727, built with `-O3`: [Reference data](#reference-data)) by five acceptance gates. Each gate is
a regression test in `tests/` that compares the C++ results with Fortran output stored in
`tests/reference/<case>/`; see the README section "Testing" and [CONTRIBUTING.md](CONTRIBUTING.md#testing) for how to run them.

**Tolerances.** Values that the Fortran prints in E/F format (e.g. E15.8, mantissa 0.dddddddd) are
compared to half a unit in the last printed digit, not with a fixed relative tolerance (for
0.147E+01 the last digit is worth 3.4e-8 relative). Tables are read from the dedicated output files
(e.g. `averages.out`): the stdout contains other tables in the same format. Where a tolerance is
max(half a printed unit, floor), raising the floor changes nothing while the printed unit binds.

**NaN.** A NaN on either side (C++ or Fortran) fails every gate. The largest deviations and the
reference scales are reduced with a maximum that keeps NaN (`nan_aware_max` in
`tests/comparison.hpp`; `std::max(x, NaN)` returns x), and each check on them fails for NaN
(`NaN ≤ tolerance` is false). Negative tests: `tests/test_comparison_helpers.cpp`.

Known differences between the two programs (Fortran bugs fixed in C++, quirks kept on purpose,
quad-precision sites) are listed in [fortran_deviations.md](fortran_deviations.md).

<a id="production-grid"></a>**Production grid.** The gates use small grids. A full thesis calculation (`inputs/thesis_fig5_3_dz`,
Dai–Zhang PES, 7000 steps, 435 rotational functions) was run with the Fortran, the C++ CPU and the
C++ GPU code and compared state by state, with criteria written before the comparisons:
[validation_thesis_fig5_3_dz](validation_thesis_fig5_3_dz/README.md). With the default (strict)
GPU build the S matrix of its propagation agrees with the Fortran's to 3.5e-13 (norm-weighted
relative; both runs' BK coefficients through the same C++ analysis), and all 111 reaction
probabilities lie within half a unit of the Fortran's 7th printed digit. That Fortran run used 5.19; on the
same grid, the potential and the first 40 steps of 5.24 built with `-O3` are bitwise identical to
5.19's (checked 2026-11-11), so the comparison holds for the current reference too.

## Reference data

The Fortran output in `tests/reference/`, `tests/crplib/reference/` and `tests/scm/reference/` (the
CRP and SCM driver outputs) comes from one build, the
reference install `r1727-3d00331`: upstream 5.24 plus the fine-analysis sign fix of svn r1713 and the
input-check and analysis fixes of r1714–r1727 (git `3d00331`, svn r1727), the commit the port is up to speed
with ([upstream_sync.md](upstream_sync.md)).

- **Why `-O3`:** the upstream default (`-Ofast -mtune=native -march=native`) brings fast-math and
  FMA (CPU-dependent results; the computed machine epsilon underflows to 0, so the code falls back
  to 1e-12). With `-O3`, 5.24 is bitwise identical to 5.19 on every gate case of 5.19 features
  (checked 2026-11-11).
- **Provenance:** the install's `BUILDINFO.tsv` (copies in `tools/fortran_reference/buildinfo/`)
  and a `MANIFEST.tsv` per case (`ctest -R ReferenceManifest`). Build, regenerate, compare, bump:
  [tools/fortran_reference/README.md](../tools/fortran_reference/README.md).
- **5.19** (install `v5.19`: symlinks into the unmodified 5.19 distribution) is the archive, kept
  for the thesis record.

### Reference history

| Period | Fortran build | Reference data |
|---|---|---|
| until 2026-11-06 | 5.19 (svn r1572), gfortran 13 build of 2026-10-26, `-O3` | generated, mostly at 16 threads |
| from the GCC 15 switch (2026-11-06) | 5.19 rebuilt with gfortran 15 | kept; the rebuild reproduces them except the Dai–Light BK files (≤ 8.3e-13 of the gate-4 scale) and last digits of fort.25 |
| since 2026-11-12 | 5.24 r1713 `-O3` (install `r1713-dce0ecc`), gfortran 15, 4 threads | all regenerated (`regenerate_all.sh`) and compared with `refdata.py compare … --expected tools/fortran_reference/expected/r1713.tsv`. Identical: the averages of all 5 propagation cases, the potentials and gas-phase states, the hard-wall BK files, the CRP driver outputs, fine-analysis fort.10 and fort.3. Changed by the toolchain (gfortran 13 → 15 and its run-time libraries): the Dai–Light BK files by ≤ 8.3e-13 (short), 4.1e-13 (short_sym), 1.1e-14 (small) of the gate-4 scale, the propagation fort.25 (read by no test), stdout probabilities below 1e-20 by ≤ 1e-21. Changed by the r1713 fix: the signs of Im S and of the phase in the fine-analysis fort.25. Stdout labels |
| since 2026-11-23 | 5.24 r1727 `-O3` (install `r1727-3d00331`), gfortran 15, 4 threads | all regenerated and compared with `refdata.py compare … --expected tools/fortran_reference/expected/r1727.tsv`: 993 of 1022 files identical (every BK file, averages, potential, gas phase, fine-analysis output, CRP and SCM driver output). Changed by r1720: in the propagation `fortran_fort25.txt` of the six cases whose specular analysis line becomes fixed, the initial state's rows (every v) rotate by −k_v (Z_sp − Zana), \|S\| and P unchanged (class `initial_phase`; hardwall_short identical, its line never fixes). Changed by r1725: the stdout label `(nproj = 1)`. Removed before the switch: the gate-5 variant `fine_nen95` (NrOfEs −95 is an input error since r1719) |

With the switch the C++ follows 5.24 twice: `RStart ≤ 0` is rejected (5.19: only `< 0`), and
gate 5 emulates the interpolation with 5.24's `s1_imag`; the unit tests `FortranInterpolationBugs.*`
keep the 5.19 model with its `s1_real` typo ([fortran_bugs/fine_analysis.md](fortran_bugs/fine_analysis.md)).

## Gates

Every gate passes on the r1727 reference data; the test counts and run times of the last full run are in the
[README](../README.md#testing). The tests that skip there are the five long tests and
`CrpLib.Cases/FortranMoleculeSurface.GasPhase/"c6v_pairwise_angstrom"`, which has no gas-phase reference. The
long tests (`SPODVR_LONG_TESTS=1 ctest -R 'Long($|\.)'`, [CONTRIBUTING](CONTRIBUTING.md#long-tests)) run the
7000-step cases, the negative tests of the low-Z and SCM gates and the CRP cluster-pruning check; the CUDA
tests run gates 3 and 4 on the GPU (7000-step BK within 8.5e-13 (hard wall) and 9.3e-13 (Dai–Light) of the
scale, measured 2026-11-12). Margins below without a date were measured on the r1713 data or later; the r1727
data differ from those only as [Reference history](#reference-history) lists.

Main reference case: `tests/reference/hardwall_small/DVR.inp` (Fortran input), with the Fortran
output next to it; the corrugated Cu(111) cases are in their own directories.
**All gate values below are specific to the parameters in that `DVR.inp`** (grids, masses, JMax, …).
If `DVR.inp` changes, the Fortran reference must be regenerated and the gate values updated; the
C++ regression tests must use the equivalent JSON input (`tests/reference/hardwall_small/input.json`)
derived from exactly the same parameters.

| Gate | Compares with the Fortran | Tolerance | Test suites |
|---|---|---|---|
| [1: potential](#gate-1-potential) | 1a V_asy(r); 1b the 6D potential and the angular grid; 1c the write2DPES cut | 1a 1e-14, 1b 1e-13, both of max(\|V\|, 1 eV) (hard wall: relative; CRP SRP48 3e-13, SCM 1e-12, PES morphing block-scaled); 1c half a printed unit plus 1b's | `RegressionHardWall`, `RegressionPes`, `RegressionPesScm`, `RegressionPesCut` |
| [2: gas phase](#gate-2-gas-phase-rovibrational-states) | the rovibrational energies and wave functions; the analysis limits | analysed levels: energy 1e-12 relative, ψ 1e-10; others 1e-10 relative; limits equal | `RegressionHardWall`, `RegressionPes` |
| [3: propagation](#gate-3-propagation) | the initial wave packet, the averages table, where the specular line fixes | half a printed unit (\|ψ(k)\|: at least 1e-14) | `RegressionPropagation`, `CudaRegressionPropagation` |
| [4: on-the-fly analysis](#gate-4-on-the-fly-analysis) | the per-energy blocks, the BK coefficients, the fort.25 rows, the analysis limits | half a printed unit (reaction probability: at least 1e-11 absolute); BK 1e-10 of max(max\|c\|, 1e-4); fort.25 printed digits plus 1e-10 of max(S_scale, 1e-3) | as gate 3 |
| [5: fine analysis](#gate-5-fine-analysis) | the Fortran's onlyAnalysis output on its own BK file | half a printed unit; fort.25 S against an emulation of the Fortran's interpolation | `RegressionFineAnalysis` |

### Gate 1: potential

Tests: `tests/test_regression_hardwall.cpp`, `tests/test_regression_pes.cpp`. Gate 1a:
the gas-phase potential V(r) at Z = zasymp, θ = π/2 (the Fortran table "INFO FROM SETTING UP THE
ROVIBRATIONAL ASYMPTOTIC POTENTIAL"). Gate 1b: the 6D potential (hartree, before the −dt
premultiplication) against the Fortran's `.pes` file (`pes_reference.txt`: V(Z, r) for the hard
wall, which depends on nothing else; a subsample of the 6D grid for the other cases), and the
angular grid. Gate 1c (`RegressionPesCut`, in `tests/test_regression_pes.cpp`): the write2DPES cut,
V(r, Z) of the PES itself (eV, no switching, no VMin/VMax) at a fixed x, y, θ, φ over every r and
scattering-grid Z point, against the Fortran's 2dpes.dat (`pes_cut_<k>.dat`,
`run_pes_cut_reference.sh`), for each cut of the case's `pes_cuts.json`.

#### Gate 1: the hard wall

V(r) at Z = zasymp = 7.0 (r = 0.8 … 9.05, 56 points) reproduced to ~1e-14 relative
(full 6D potential ~1e-13, see the quad-precision sites in fortran_deviations.md). Sanity:
V(r = 1.4) = 0 exactly. With GCC 15 and plain `-ffast-math` the fast-math builds
(`SPODVR_FAST_MATH`) failed the V(r) table by 1.6e-14 (at r index 5); since NaN and inf are kept
(`-fno-finite-math-only`, 2026-11-15) `build-fast` passes it, as the default build does.

#### Gate 1: the corrugated Cu(111) cases

Corrugated Cu(111) cases (`tests/test_regression_pes.cpp`, gates 1 and 2):
cu111_dailight_small (with switching 6..8), cu111_persson_small, cu111_dailight_short_sym (the Fortran symmetric .pes,
expanded through symmetryIndex by extract_pes.py, vs the C++ gather) and cu111_dailight_oblique (JMax 3, odd j:
the odd-parity angular grid; 6D 1.7e-14): all pass, vasy ≤ 9e-16,
6D ≤ 3.6e-14 of max(|V|, 1 eV); computed (x, y) points 10 = 10 (C6v triangle 1).

#### Gate 1: the CRP library

The same gates for the CRP library (SystemID `CRPlibrary`) on the synthetic data sets of its
tests (pairwise model; `tests/crplib/reference/<sym>_pairwise/dataset`):
`crp_c6v_synthetic_small`, `crp_c3v_synthetic_small` (6 × 6) and `crp_c4v_synthetic_small`
(8 × 8), with r and Z partly outside the data (clamped) and switching 6..8: all pass, vasy
bitwise, 6D ≤ 3.0e-14 of max(|V|, 1 eV) (the grids' quad-precision ulps, as on [the hard wall](#gate-1-the-hard-wall)).
With `UseSymmetry` (C++ only for C3v and C4v; the subgroup usable with nφ = 10) the same cases
against the full Fortran potential: 6D ≤ 5.7e-14.
On the real CRP data set (H₂/Cu(111) SRP48, `potentials/H2Cu111SRP_C3v.dir`):
`crp_cu111_srp48_small` (the upstream input on coarse grids, VMax imposed): vasy 7.7e-16, 6D
1.5e-13 of max(|V|, 1 eV) with and without `UseSymmetry`. This case allows 3e-13: CRP D4
on data up to 77 Hartree (1.5e-14 with gfortran's libmvec cos, checked 2026-11-11). Gate 1b
clips the reference at VMin/VMax: the Fortran writes its .pes file before it imposes them.

#### Gate 1: the SCM distorted surface

SCM distorted-surface PES (SystemID `CRPDistrtSurface`): `scm_cu111_srp48_small` (gates 1–4;
`crp_cu111_srp48_small` from ZStart 0.5 bohr ≥ the CRP's Zmin, plus the example slab of
`potentials/H2Cu111SRP_C3v.dir` rescaled to the CRP lattice) and
`scm_cu111_srp48_small_rescaling_off` (gates 1, 2). Vasy 7.7e-16 (ΔV = 0 there, SCM D3). Gate 1b
allows 1e-12 of max(|V|, 1 eV): V_CRP and ΔV reach ±125 eV where V is a few tenths of an eV, and
their absolute differences do not shrink with V. The 42620 compared points show no cancellation
(1.39e-13 and 1.33e-13 at V_CRP 0.47, ΔV 0.59 eV); the 1e-12 rests on the whole .pes (3.94 M
points; 2026-11-15, .pes of the 8222b8d runs, extract_pes.py at stride 1, C++ Release build):
2.98e-13 (margin 3.4) and 3.41e-13 at V = −0.22 = 125.23 − 125.44 eV, 1.5e-13 scaled by max(|V|,
|V_CRP|, |ΔV|, 1 eV). The terms are checked separately at identical points (`tests/scm`: ΔV
bitwise, V_CRP within 3e-13). On that grid V − ΔV is up to 1.14e-12 of max(|V_CRP|, 1 eV) from
the C++ V_CRP (r = 8.6 bohr, ΔV −329 eV): ΔV one ulp lower in r (the Fortran's grid is
quad-rounded) moves by −1.42e-12 eV (unscaled: 7.5e-13, −7.50e-13 eV). Small errors fail
(`RegressionPesScmNegative`): P17/P18 read as Å at 35244 points, θ, φ swapped once at 39499,
1.01× the tolerance at the largest |V| there only; 0.99× at the worst point passes.

#### Gate 1: PES morphing

PES morphing (`PESMorphing`, [pes_morphing.md](pes_morphing.md)), in the default mode `"Fortran"` (the only one
the Fortran has; the reference scripts write its `pesmorphparameters.dat` from input.json with
`tools/fortran_reference/morph_file.py`): `cu111_dailight_morph_small` (`cu111_dailight_small`, JMax 4, with five
terms: zero indices with `cons`, odd mJ, odd J, n and m up to 2), `cu111_dailight_morph_oblique`
(`cu111_dailight_oblique` with the same kind of terms: JMax 3, the homonuclear grid of odd JMax, every stored θ
mirrored) and `cu111_dailight_morph_hetero` (`HomoNuc` false, HD masses: the full θ grid), gates 1 and 2. The
morph re-expands all of V at a (Z, r) point, so the rounding of the point's largest |V| (the repulsive wall, |V|
of order 1e4 hartree: 1.7e4 in the Fortran subsample of cu111_dailight_small) reaches every value there; both codes do so, and the last bits of their wall
values differ (the quad-precision grid points of [the hard wall](#gate-1-the-hard-wall)). Gate 1b of these cases allows
max(1e-13·max(|V|, 1 eV), 64·ε·max|V| of the (Z, r) point), ε = 2.2e-16 (`block_scaled_floors`,
tests/pes_gate.hpp; the user's decision, 2026-11-30). Measured against r1727 (2026-11-30, C++ Release builds with
oneMKL and with FFTW; "per point": |ΔV|/max(|V|, 1 eV); "block": |ΔV|/(ε·max|V| of the point)):

| Case | FFT | Points | Per point: max | Points above 1e-13 | Block: max, median, q99, q99.9 |
|---|---|---|---|---|---|
| morph_small | oneMKL | 46861 | 3.86e-12 | 20 | 26.49, 0.33, 9.35, 19.29 |
| morph_oblique | oneMKL | 47005 | 3.98e-12 | 22 | 25.95, 0.56, 10.27, 19.45 |
| morph_hetero | oneMKL | 46916 | 8.18e-13 | 29 | 25.77, 0.35, 9.80, 19.62 |
| morph_small | FFTW | 46861 | 4.49e-12 | 19 | 25.96, 0.070, 9.47, 19.29 |
| morph_oblique | FFTW | 47005 | 2.67e-12 | 21 | 25.95, 0.55, 10.27, 19.39 |
| morph_hetero | FFTW | 46916 | 1.00e-12 | 19 | 26.46, 0.088, 9.67, 19.78 |

The per-point rule alone fails at 19–29 of about 47 000 points; the block ratio stays below 26.5 (margin 2.4).
FFTW gives similar maxima: the cause is the spread of the wall's last bits, not the FFT library.
Negative tests (`RegressionPesMorphNegative`, on `cu111_dailight_morph_small`): morphing off, the `Corrected`
mode instead of the Fortran's, and n and m swapped fail at 46 861 (every point), 46 861 and 6452 points, with
largest scaled differences 1.83, 1.83 and 0.075 (more than 1e11 times the tolerance; counts pinned, 2026-11-30).

#### Gate 1c: the write2DPES cut

Gate 1c on hardwall_small, cu111_dailight_small, cu111_persson_small, crp_cu111_srp48_small and
scm_cu111_srp48_small, two cuts each (the Fortran defaults x = y = 0, θ = 90°, φ = 0; and
x ≈ 0.3 alat, y ≈ 0.1 blat, θ = 37°, φ = 113°; the hard wall's V depends on neither, so its two cuts
hold the same values), 5280–9856 points per cut, each Fortran file's header (x, y, θ, φ to its 10
decimals) checked against the cut it should be: every V within half a
printed unit of the e15.8 value plus `potential_tolerance_of(case)` × max(|V|, 1 eV) (the printed
half unit binds: the worst points are at 0.989–0.990 of the tolerance, i.e. the C++ agrees with all
8 printed digits); r and Z within half a printed unit plus 1e-14 bohr (the Fortran's Z = 0 point,
rounded from quad precision, is printed 0.41633363E-16, where the C++ has exactly 0). Measured 2026-11-20. Negative tests (`RegressionPesCutChecks`): one Fortran
value moved by one printed unit away from the C++ value fails at exactly that point, a NaN at exactly
that point, and the angles handed to the PES in degrees (a porting slip) fail at most points of the
Dai–Light cut 2. Gate 1c checks V to its 8 printed digits; the tight check is this C++-only one: a
cut at a grid point and a DVR node (in degrees) equals the potential grid of cu111_dailight_small at
its 5656 points with Z ≤ ZminSwitch within 1e-13 of max(|V|, 1 eV), and x and y swapped fails at
exactly the points where the grid differs.

### Gate 2: gas-phase rovibrational states

The tests of gate 1 also compare the energy and wave function of every (v, j) level (Fortran `GasPhase.f90` /
`FourierGridHamiltonian.f90`) against the Fortran's full-precision dump
`debug_asyp.dat` (`run_setup_reference.sh` sets `DoDump`): the analysed levels to 1e-12 relative
(energy) and 1e-10 absolute (ψ), the other levels to 1e-10 relative (energy); LAPACK against
the Fortran's Jacobi ([fortran_deviations.md](fortran_deviations.md)). Measured on hardwall_small
(2026-11-15): 1.3e-14 and 8.7e-15. The 6-digit printed table (e.g. e(0,0) = 0.258378 eV,
e(1,0) = 0.762842 eV) is checked by the unit test `GasPhase.ReferenceCaseSixDigitValues`.
The other cases of gate 1 run the same comparison (`RegressionPes.Gate2RovibrationalStates`).
The analysis limits the Fortran set-up prints (`nana`, `nstata`, `inchna`; RotDifBasis.f90) equal the C++
analysis basis built on that gas phase (`RegressionPes.Gate2AnalysisLimits` and
`RegressionHardWall.Gate2AnalysisLimits`, every case with a `fortran_setup_stdout.txt`); gates 4 and 5 compare all five limits (`jana` and `nviba` too) of every run.

### Gate 3: propagation

`tests/test_regression_propagation.cpp` (and `tests/cuda/test_cuda_regression.cpp` on the GPU) compares the
initial wave-packet block (norm, |ψ(k)| values, iLow/iHigh, norm inside) and the averages table (time, norm, ⟨Z⟩,
⟨r⟩, rest norm) against the Fortran output (stdout; averages from averages.out), to all printed
digits: |C++ − Fortran| ≤ half a unit in the 8th mantissa digit of E15.8 (the Fortran is not
patched). The |ψ(k)| values (k = 0, grid edge, maximum) allow max(half a printed unit, 1e-14): at
k = 0 or the edge they can be FFT rounding noise (user's decision 2026-11-15; looser for the edge
value, which had a fixed 1e-15; `EXPECT_MOMENTUM_EQ`, tests/propagation_reference.hpp). Every case also compares
where the specular analysis line becomes fixed with the Fortran's printed "fixed at Z" (half a printed unit;
never fixed in hardwall_short, in both codes). Status: all pass. The gate-4 margins of the Dai–Light, low-Z, SCM and morphing cases are given
with each case below; those of the hard wall under [gate 4](#gate-4-on-the-fly-analysis).

#### Gate 3: the hard wall

Default case `tests/reference/hardwall_short` (same as hardwall_small but 1000 steps); the full 7000-step
hardwall_small run only with `SPODVR_LONG_TESTS=1`. Passes for hardwall_short (21 rows) and the full
hardwall_small run (7000 steps, 141 rows; worst 0.989645 of half a printed unit). The hard wall has no
θ/φ/x/y coupling, so gate 3 only checks that the angular transform and x/y FFTs act as the identity there;
their correctness rests on the analytic unit tests (test_angular, test_propagation).

#### Gate 3: the Dai–Light cases at normal incidence

On the 60° cell (C6v): `cu111_dailight_short` (1000 steps, default), `cu111_dailight_short_sym` (C6v
UseSymmetry, nPhisOptimal: nφ 12), `cu111_dailight_small` (7000 steps, long; also fine analysis, gate 5
`Gate5DaiLight`). Full Dai–Light run (7000 steps): averages worst 0.986583 of half a printed unit, BK (1400
records) 6.41e-13 of max|c| = 0.265, probabilities within half a unit (worst 0.989415) except the reaction
probability (see [gate 4](#gate-4-on-the-fly-analysis)). The 1000-step Dai–Light cases: BK 6.25e-12 (short) and 6.288e-12 (short_sym) of the
scale, against the tolerance 1e-10. Run times of `cu111_dailight_small`:
[performance.md](performance.md#fortran-vs-c-full-dailight-run-8-threads-2026-11-05). The fast-math build
(`SPODVR_FAST_MATH`) moved the reaction probability to 2.0e-12 / 5.3e-12 from the Fortran (old floor 1e-12):
floor raised to 1e-11; not the default build.

#### Gate 3: oblique incidence with J > 0

`cu111_dailight_oblique` (default, CPU and GPU; gates 1–5) is `cu111_dailight_short` with JIn 1, MJIn −1, JMax =
MJMax = 3 (10 rotational states, the odd-parity angular grid, mJ ≠ 0), EParallel 0.1 eV and PhiParallel 17° (the
momentum shift and the oblique channels), and tEnd 2100 a.u. (1050 steps): its specular line fixes at Z = 10.88 in
both codes (the C++ at t = 1610 a.u.; the Fortran prints no time, only the line, between its 1600 and 1700 a.u.
averages), so the run is a code test, not a converged S matrix (a missing reference file fails its tests).

#### Gate 3: the low-Z absorbers

The low-Z absorbers came with upstream 5.23. `cu111_dailight_short_lowz` (default, CPU and GPU) is
`cu111_dailight_short` plus `ZOptLowEnergy` 0.005 eV and `ZSpOptLowFactor` 4e-4 hartree, both
from ZStart = −2 to Zana = 8. Each matters on its own (C++ runs with one removed, 2026-11-12):
without the scattering one the averages move by 3.3e4 printed half units and the BK coefficients
by 9.6e3 gate tolerances, without the specular one by 3.1e6 and 5.5e5 (the summed probabilities
by only 1.2 and 2.6e3 half units: gate 4 sees the scattering one in the BK coefficients).
Margins (CPU / GPU): averages 0.976 / 0.976, probabilities 0.989 / 0.991 of half a printed unit,
BK 5.3e-12 / 2.3e-12 of the scale. The packet stays at Z ≳ 2 by t = 2000 (below Z = 2 then: 2e-11
of the specular, 3e-8 of the scattering norm; C++ checkpoint, 2026-11-12), so the gate exercises
the weak part of the profile (≤ 36 % of its peak); the strong end at Start is covered by
`PropagationTables.LowZAbsorberProfileIsTheMirroredFormula`, the legacy eV→hartree factor of the
strength by `Input.LowZAbsorberStrengths`. Negative test (Long suite: its outcome changes only
with the input or the reference; a code regression fails the gate itself)
`LowZGateFailsWithoutTheScatteringAbsorberLong`: without that absorber the C++ misses the
Fortran by 3.3e4 half units and 9.6e3 BK tolerances.

#### Gate 3: the SCM distorted surface

SystemID `CRPDistrtSurface`: `scm_cu111_srp48_small` (default, CPU and GPU; the case is
described with its [gate 1](#gate-1-the-scm-distorted-surface)), 3000 steps, so that the wave reflected by the
surface reaches Zana (before t = 3600 every BK coefficient is below 1e-4, the floor of the scale). Margins (CPU /
GPU): averages 0.986 / 0.986, probabilities 0.988 / 0.988 of half a printed unit, BK 5.9e-13 /
5.1e-13 of the scale 0.075. Negative test (Long suite) `ScmGateFailsWithoutTheCorrectionLong`:
with the CRP term alone (ΔV removed, the lattice kept) the C++ misses the Fortran by 7.8e9 half
units and 1.4e10 BK tolerances (2026-11-15).

#### Gate 3: PES morphing

`cu111_dailight_morph_short` (default, CPU and GPU) is `cu111_dailight_short` on the morphed PES of
`cu111_dailight_morph_small` (1000 steps; the case is described with its [gate 1](#gate-1-pes-morphing);
`RegressionPropagation.Gate3DaiLightMorphShort`, `CudaRegressionPropagation.Gate3DaiLightMorphShort`; a missing
reference fails them). Margins (CPU / GPU, 2026-11-30): averages 0.990 / 0.990 of half a printed unit, BK
6.2e-12 / 2.6e-12 of the reference scale (max |c| 3.0e-3), fort.25 1.5e-13 / 7.8e-14 of max(|S|, 1e-3).

### Gate 4: on-the-fly analysis

The same tests and runs as gate 3 compare every value printed in the
Fortran per-energy blocks (`Analyzor.f90` smatrix_combine: total energy, trans energy, trans energy in z,
total momentum, sum, reaction probability, the three average energies, P(v) with av edif and av erot,
P(v, j, mJ) and, with writeRDProbs, P per diffraction order; tests/analysis_reference.hpp) to half a unit in
the last printed digit (values below 1e-20 are noise and compared absolutely; a printed E-format zero is
exact, since E-format prints a nonzero value with a nonzero mantissa), every BK coefficient of every analysis step (`fortran_fort21.bin`) to 1e-10 of
max(max|c|, 1e-4) (exception: the reaction probability = 1 − sum is compared to
max(half a printed unit, 1e-11) absolute, the accuracy of the sum it is derived from; decided
after cu111_dailight_small: 2.9e-6 printed to 7 digits differed by 3.6e-13; floor
raised from 1e-12 to 1e-11 for the fast-math build (5.3e-12), see
tests/analysis_reference.hpp), and
the blocks of a Fortran run split by a restart
(`fortran_restart_stdout.txt`, tools/fortran_reference/run_restart_reference.sh).
Every row must match a C++ state (the rotation block's irot is the C++ rotational index + 1), and per
energy block the rows of each section number what the Fortran's print rule gives for the C++ run: nviba
P(v) rows, nviba · nana P(v, j, mJ), one order header per (v, j, mJ) with E ≥ E(v, j) and mdifa + 1 rows
under each header. An average energy is a ratio of two sums of \|S\|²: it is compared where the printed
probability it divides by (P(v), or the sum of the printed P(v) for the three totals) exceeds 5e-15. The
printed P(v) of every gate-4 and gate-5 case are either rounding noise, at most 9.4e-30 (hardwall_short,
whose averages differ by up to 7.2e5 half printed units, av erot 4.4 % apart), or at least 2.8e-14
(cu111_dailight_oblique), where every average passes within its printed rounding (worst 0.98 of half a unit
below P(v) = 1e-11); 5e-15 lies in that gap (measured 2026-11-24). Skipped rows are counted, and a skipped
C++ average must still be finite. The analysis limits the
Fortran prints (`jana`, `nviba`, `nana`, `nstata`, `inchna`) equal the C++ analysis basis.
Status: all pass. Full hard-wall run (hardwall_small, 7000 steps): energy blocks worst 0.989451
of half a printed unit, BK (1400 records) 6.36e-13 of max|c| = 0.409; Fortran restart run
worst 0.99. In hardwall_short all BK coefficients are
rounding noise (≤ 2e-15, the packet has not reached Zana), hence the scale floor 1e-4.

#### Gate 4: the S-matrix rows of fort.25

Since the reference is r1727 (2026-11-24) the gate also compares every S-matrix row of the Fortran's on-the-fly
`fortran_fort25.txt` (tests/fort25_reference.hpp; r1720 refers the initial state's phase to the specular
analysis line, as the C++ does). The tolerances add the Fortran's printed digits and a code term
c · max(S_scale, 1e-3), c = 1e-10, S_scale the case's largest \|S\|:

- S: \|S_C++ − S_F\| within the printed half units of Re S and Im S (combined; a printed zero is exact) plus
  the code term;
- P: within its printed half unit plus the code term's effect on \|S\|²;
- the phase: within its printed half unit plus code term / \|S\| (the Fortran prints the phase of its
  unrounded S), compared where that bound is at most 1e-3 rad, i.e. \|S\| ≳ 1e3 times the code term (31624
  of the 41536 rows of cu111_dailight_short, 36534 of cu111_dailight_small, 20353 of the 35264 of
  cu111_dailight_oblique, none in hardwall_short); a C++
  phase must be finite on every row;
- each block's printed total energy.

The code term was measured on every case with the CPU, the GPU and both fast-math builds: the largest
difference beyond the printed digits is 5.99e-12 of max(S_scale, 1e-3), in hardwall_short with the fast-math
CPU build (its elements are all rounding noise, \|S\| ≤ 2.4e-15, so the floor 1e-3 binds); 1.1e-12 in the
Dai–Light cases with fast-math, at most 2.1e-13 with the default builds. c = 1e-10 is the smallest power of 10
with a margin of 10 over 5.99e-12. cu111_dailight_oblique, added later, was measured with the default builds
only: 4.0e-14 (CPU) and 4.5e-14 (GPU). Where \|S\| is large (cu111_dailight_small, scm_cu111_srp48_small) the
printed digits bind on every row. Counts: the rows read equal the Fortran's print rule (the open channels,
E_total > E(v, j)) applied to the C++ run and an independent count of the file's row lines; every row matches
an open C++ state of its block's diffraction order; the number of phases compared is pinned per case. A run with
a single diffraction order is refused: the Fortran then prints one block header per v for all rotational
states. Negative check on the same run: the initial state's phase referred to Zana (the Fortran's convention up
to r1719) fails exactly the rows r1720 changed (50 per Dai–Light case, 51 in hardwall_small, 21 in
scm_cu111_srp48_small; none in hardwall_short, whose line never fixes); against the r1713 reference files the
C++ fails exactly those rows and the Zana convention none (measured once, 2026-11-24).

### Gate 5: fine analysis

`tests/test_regression_fine_analysis.cpp` runs the C++ fine analysis on the Fortran's
own BK file (hardwall_small `fortran_fort21.bin`); Fortran reference from unmodified
onlyAnalysis runs (`tools/fortran_reference/run_fine_analysis_reference.sh`, variants full,
truncated (tEnd 13860), small (tEnd 800), empty (tEnd 100, nen95 = 0) in
`hardwall_small/fine_<variant>/`; full also on the BK files of cu111_dailight_small (`Gate5DaiLight`) and
cu111_dailight_oblique (`Gate5DaiLightOblique`: 210 records, 10 energies)). The variant with NrOfEs −95 (analysis energies on fine-grid points) was
removed with r1719, which makes −95 an input error; no Fortran-compared case has its energies on grid points
any more, and the on-grid interpolation is covered by unit tests (`LocateOnGrid.NeighboursAndClamps`,
`InterpolateSMatrix.GridPointsAndLinearProbability`). Compared to half a printed unit: AsympInfo numbers,
probaf table, all of fil10 and unit 3 (spectrum), the interpolated per-energy blocks and
fort.25 probabilities; fort.25 Re S / Im S / phase against an emulation of the reference's
interpolation, whose ATAN and sign bugs 5.24 keeps (see fortran_deviations.md), and the analysis limits.
Every value is compared or skipped with a named, counted reason, and the counts equal the Fortran's write
rules (`expected_fine_counts`, tests/fine_analysis_reference.hpp; e.g. `Gate5Full`: 12545 fil10 values,
31200 of unit 3, 9904 fort.25 rows). Re S, Im S and the phase of a fort.25 row are skipped where both grid
elements around its energy are below 1e-8 of the largest \|S\| (pinned per variant: 9856 of 9904 rows in
full and truncated, 7629 of 7728 in small, 4131 of 39232 in `Gate5DaiLight`, 8066 of 29504 in
`Gate5DaiLightOblique`; the hard wall populates few states). Every other row is compared, also the 22 rows of
`Gate5DaiLightOblique` whose interpolated Re S or Im S lies within 4.9e-13 of zero (the Fortran takes their
sign separately; they compare like the others). Each fort.25 row must be an open channel (E_total > E(v, j),
the print rule of the counts), each block's printed total energy is compared, and a printed E-format zero
is exact. A fallback to the
neighbouring interval's emulation for energies on a grid point matched better 0 times on every variant
(2026-11-24) and was removed. The committed variants require their files: a missing one fails
(`RegressionFineAnalysis.MissingRequiredReferenceFails`). The gate analyses
the Fortran's BK file without a checkpoint, so every phase refers to Zana as in the Fortran
(fortran_deviations.md, analysis D2). Status: all
pass (worst 0.990127 of half a printed unit, in `Gate5DaiLight`).

#### Without the Fortran: the exact hard-wall reflection

Independent of the Fortran, `ElasticPhase.HardWallElasticElementIsTheExactReflection` compares the
elastic element of a hard-wall run (hardwall_small with JMax 2, i.e. 6 rotational states (JMax 0 is an input
error since r1726), and 2 × 2 (x, y) points, 7000 steps, ≈ 20 s at 8 threads) with the exact 1D reflection amplitude (Numerov) at
0.25–0.55 eV: phase within 1e-2 rad, \|S\| within 4e-3 (measured 6.24e-3 rad and 1.85e-3: the time-step
error and the norm not yet across the line at tEnd); the phase referred to Zana (the Fortran's fine analysis,
and its on-the-fly analysis up to r1719) fails at all 31 energies.

### A note on the angular quadrature

The associated Gauss-Legendre quadrature for |mJ| > 0 is dead code in the Fortran
(`setupdvr.f90` forces `SymmetryInPhi = .FALSE.`, so only mJ = 0 is used). The rotational
basis uses `legendre.f90 AssociatedLegendre` instead (C++ `associated_legendre`), tested
analytically (closed forms, orthonormality, cos²θ matrix elements, transform round trip).
