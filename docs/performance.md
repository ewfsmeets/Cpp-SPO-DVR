# Performance: build options, libraries, reproducibility

## Build options (CMake)

| Option | Default | Meaning |
|---|---|---|
| `SPODVR_USE_MKL` | `ON` | Use Intel oneMKL if found (`MKLConfig.cmake`; `MKLROOT` or `/opt/intel/oneapi/mkl/latest`). oneMKL then provides BLAS/LAPACK (the system libraries are not linked). Always the **sequential** oneMKL: the program calls it from its own OpenMP threads. |
| `SPODVR_FFT_LIBRARY` | `AUTO` | Implementation of the FFTW3 API: `AUTO` (oneMKL's FFTW3 interface if oneMKL is found, else FFTW), `MKL`, `FFTW`. With `FFTW` and oneMKL both present, FFTW is linked first so that the `fftw_*` symbols resolve to it. |
| `SPODVR_ARCH` | `x86-64-v3` | Value for `-march`. `x86-64-v3` (AVX2) runs on any recent x86-64 CPU; `x86-64-v4` (AVX-512) or `native` for a specific machine. Results of our own code do not depend on it (no FMA contraction). |
| `SPODVR_PGO` | `OFF` | Profile-guided optimisation, see below. |
| `SPODVR_FAST_MATH` | `OFF` | Experimental: `-ffast-math -fno-finite-math-only` instead of the flags below (FMA contraction, reassociation, reciprocals; NaN and inf keep their meaning). Changes results at ~1e-12 on the gate grids and by 7.8e-12 on the thesis grid; passes the gates with the reaction-probability floor of 1e-11 (with plain `-ffast-math` and GCC 15 the hard-wall V<sub>asy</sub> table failed by 1.6e-14 against 1e-14; since NaN and inf are kept it passes). Details and the known test failures: [below](#the-fast-math-build-spodvr_fast_math). Native restart files are not interchangeable with the default build (README "Continuing a run (restart)"). Speed experiments only. |
| `SPODVR_POISON_UNINITIALISED` | `OFF` | Debug: fill uninitialised `AlignedVector` elements with NaN (any read before write then shows up as NaN). |
| `SPODVR_SANITIZE` | empty | Debug: a `-fsanitize=` list for every C++ file and test, e.g. `address,undefined,float-cast-overflow` (the `build-asan` variant, [CONTRIBUTING.md](CONTRIBUTING.md#build-variants)); needs `SPODVR_LTO=OFF` and no CUDA. |
| `SPODVR_LTO` | `ON` | Link-time optimisation (`-flto`) of the C++ code in Release builds. `OFF` for quicker links or sanitizer builds; the results stay the same (the hard-wall test case gives bitwise identical output files with and without, 2026-11-22). |
| `CMAKE_BUILD_TYPE=Release` | | `-O3` plus link-time optimisation (unless `SPODVR_LTO` is `OFF`). |

Floating-point flags (always): `-ffp-contract=off -fno-fast-math` (results comparable with the Fortran
code and independent of the CPU), plus `-fcx-fortran-rules -fno-math-errno -fno-trapping-math`, which
change no result but let GCC vectorise (complex multiplication without the C99 NaN-recovery call is
exactly the gfortran semantics). Never use `-ffast-math`/`-Ofast` or FMA contraction in production
builds: they change the results (measured below; `SPODVR_FAST_MATH` exists only for experiments).
The CRP library, its list-directed reader and the SCM sources keep the strict flags in every build,
also with `SPODVR_FAST_MATH` (CMake `spodvr_crplib_fp`, `spodvr_strict_objects`).

### The fast-math build (`SPODVR_FAST_MATH`)

- **Flags:** the C++ code gets `-ffast-math -fno-finite-math-only -fcx-fortran-rules` (plus
  `-march`); the CRP library, its reader and the SCM sources keep the strict flags. The CUDA kernels
  get `--use_fast_math --extra-device-vectorization` (for FP64 only the FMA contraction matters),
  the host side of the `.cu` files `-ffast-math,-fno-finite-math-only`.
- **NaN and inf are kept** (`-fno-finite-math-only`, the user's decision of 2026-11-15). Plain
  `-ffast-math` implies `-ffinite-math-only`: GCC may then assume that no value is NaN or inf and
  fold `std::isnan(x)` to false, which disables the NaN checks of the tests (`nan_aware_max`) and of
  the program's self-checks. A side effect: GCC defines `__FAST_MATH__` only with all of
  `-ffast-math`, so glibc's `math-vector.h` no longer declares its vector (libmvec) variants and
  `cos`/`sin` stay scalar calls.
- **Known test failures** (full ctest of `build-fast`, 2026-11-15, GCC 15.2, `-march=native` on
  the Ryzen 7 5800X, with the commit that added `-fno-finite-math-only`): of 809 tests 795 passed,
  8 failed and 6 were skipped (the long tests and one CRP case, as in the default build). All 8
  compare exact values; no NaN test fails, and every regression gate passes. On 2026-11-20 (840 tests) a ninth, the
  energy-resolved sums' exact-value test, joined them (below). `build-cuda-fast`
  (same date and commit) fails the same 8 of its CPU tests; its 24 GPU tests (`-R Cuda`) pass, the
  2 long ones skipped.
  - `PropagationTables.FftScaleFactors`: dz/√(2π) and dr/√(2π) are 1 ulp off (presumably the
    division becomes a multiplication by the reciprocal, `-freciprocal-math`).
  - `PotentialGrid.SwitchingToGasPhase`: the switched potential is 1–2 ulp off the formula
    evaluated in the test (EXPECT_EQ).
  - `SpatialGrids.FindsTheGridPointsThatAnAbsorbersStrongestEndSplits` and
    `Report.LowZD4PrintsEachAbsorbersOwnValues`: grid point 30 (ZStart + 30·dZ) rounds differently,
    so it no longer lies on the other side of the absorber's end than the Fortran's point: no split
    is found and no warning printed.
  - `PropagationTables.LowZAbsorberOverwritesTheHighEndWhereTheyOverlap`: a grid point on the
    boundary of the overlap falls inside it (9 overlapping points instead of 8).
  - `RegressionPesScmNegative.TestPotentialWithTheOwnDeltaVIsTheProgramsBitwise`: the test's own
    V_CRP + ΔV (`ScmPotentialWithDeltaV` in the test source, compiled with fast-math) differs in
    the last bits from the program's (`src/potential/scm/`, always strict) at 6895 points. Since
    the PES tests run as suites ([CONTRIBUTING: Selecting tests](CONTRIBUTING.md#selecting-tests)),
    ctest reports this as the failure of the test `RegressionPesScmNegative`; its output names the
    failing case.
  - `EnergyResolved.AccumulatorEqualsTheSumByHand` (since 2026-11-20): the accumulator's sum + value · phase · dt
    and the test's own sum, compiled with fast-math, associate the products differently; 88 of the 204 compared
    elements differ in the last bits (equal to the printed digits).
  - `PotentialOperator.PrecomputedAndOnTheFlyExponentialsAreBitwiseIdentical` and
    `SymmetricPotentialOperator.BitwiseEqualToTheExpandedPotential` (on-the-fly case only): the
    on-the-fly exp(−iV dt) path is compiled differently from the precomputed one; they differ by up
    to 1.1e-15 on values of order 1 (measured 2026-11-15). With plain `-ffast-math` they did not
    fail.
  - `PlotRuns.pes_cut` (`test_cut_equals_the_site_potential_at_its_node`) and `PlotRuns.potential`
    (`test_hard_wall_equals_its_formula`), the plot tool's checks of `pes_cut_2d.dat` and `potential/` on the
    fixture runs: the cut's Z grid points differ by an ulp from those of `potential/` (both computed
    as ZStart + i·dZ, compiled differently), and the hard wall's V misses its formula by more than
    1e-15 of (d + |V_Z|). Full ctest of `build-fast` on 2026-11-20 (at the commit that adds the
    frames): of 873 tests 857 passed, 10 failed (all of the above but
    `EnergyResolved.AccumulatorEqualsTheSumByHand`, which was added later that day) and 6 were skipped;
    `build-cuda-fast`'s 30 GPU tests (`-R Cuda`) pass, the 2 long ones skipped.
  - With plain `-ffast-math` 21 tests failed (2026-11-15, the same sources in another build
    tree): the NaN tests (GCC folded `std::isnan` to false), most of the above, and
    `RegressionHardWall.Gate1AsymptoticPotentialTable` and
    `SpecularOperator.AppliesTheZFactorsAtEveryZPoint`, which now pass. The measurements of the
    fast-math build below (2026-11-05 to 11-08) were made with plain `-ffast-math` and have not been
    repeated.

### Profile-guided optimisation (11–16 % less time on the medium grid, 2026-10-26)

```bash
cmake -S . -B build-pgo -G Ninja -DCMAKE_BUILD_TYPE=Release -DSPODVR_PGO=GENERATE -DSPODVR_PGO_DIR=$PWD/pgo
cmake --build build-pgo
./build-pgo/spodvr <representative input.json> --threads <N>   # a short run (tens of steps) is enough
cmake -S . -B build-pgo -DSPODVR_PGO=USE
cmake --build build-pgo
```

Results are bitwise identical to the normal build. After changing sources, generate a new profile:
GCC treats a profile that no longer matches a function as an error (`-Wcoverage-mismatch`).

### Running a oneMKL build

The executable records the absolute path of the oneMKL libraries (its RUNPATH), so a copy finds
them where they were at build time. Where oneMKL lives elsewhere, put the libraries on the library
path, e.g. `source /opt/intel/oneapi/setvars.sh`
or `LD_LIBRARY_PATH=/opt/intel/oneapi/mkl/latest/lib`. The program prints the libraries it uses in its
header line.

## Reproducibility

- Results never depend on the number of OpenMP threads (fixed work units, fixed summation order,
  identical per-thread FFT plans).
- **oneMKL code path (CNR)**: unless the environment variable `MKL_CBWR` is set, the program selects
  `MKL_CBWR_AUTO`: oneMKL uses the best code path for the CPU (e.g. AVX2 here, AVX-512 on newer
  machines) with fixed blocking and deterministic reductions. Results are then identical from run to
  run on the same machine, but may differ in the last bits between machines with different vector
  extensions. For identical results across machines set `MKL_CBWR=AVX2` (or `COMPATIBLE`), at some
  cost in speed on AVX-512 machines. The active branch is printed in the program header.
- Builds with different FFT libraries (oneMKL vs FFTW) or LAPACK libraries differ in the last
  digits: ≤ 1e-14 relative in short runs (table at the end), 1.2e-13 in the norm after the 1000
  steps of hardwall_short ([cuda.md](cuda.md) "Numerics"); all regression gates pass with every
  combination.

## Memory and NUMA

- Large arrays (`AlignedVector`: wave function, potential grid, exp(−iV dt) table) are 64-byte aligned
  and are *not* zeroed on allocation; they are first written in parallel, per (Z, r) group, with the
  schedule of the loops that use them. On multi-socket (NUMA) machines this places every memory page
  on the socket of the thread that works on it ("first touch"). The first writes and the compute
  loops use the same (Z, r) groups and schedule (see "Threads and loop scheduling").
- exp(−iV dt) = (cos A, sin A) with A = −V dt is precomputed once if that complex table needs at most
  4 GiB (`PotentialOperator::default_table_limit`); otherwise cos/sin are evaluated in every step, as in
  the Fortran code (production grids: the potential alone is tens of GB, so the on-the-fly path is
  used and the memory is that of the real potential). Both paths give bitwise identical results.
- Work arrays per thread are cache-sized: (r, Z) units of ≤ 4 adjacent (irot, iy) values,
  (x, y) groups of r points ≤ 1 MiB (no group array when T_xy runs in place: one (Z, r) point per group and no
  momentum shift, e.g. DZ and ER); the DVR work array of one pass of the angular transform
  (`AngularTransform::columns_per_pass`: ≤ 58 KiB of DVR blocks; the Fortran code holds all (x, y)
  points of a (Z, r) point).
- The program prints a "MEMORY ESTIMATE" block before it computes the potential
  (`propagation/memory_estimate.*`): the size of each large array, the total while the propagation
  is set up (potential and exp(−iV dt) table exist together) and during the time loop, and the
  physical memory, with a warning if the run does not fit. Small tables and FFT plans are not
  counted; the medium grid estimate (5.0 GiB) matches the measured peak resident size (4.99 GiB,
  2026-10-26).

## Threads and loop scheduling

- **Single NUMA node** (one socket, e.g. the Ryzen 5800X): dynamic schedule, and only as many threads
  as physical cores (`--threads 8` on the 8-core/16-thread 5800X). Work per (Z, r) point is not
  uniform (see "Fortran vs C++" below), and dynamic scheduling evens it out; whether
  hyperthreads help with the dynamic schedule has not been measured. (An earlier measurement with the static schedule found 16 threads
  ~20% faster than 8, probably because the extra threads filled the idle time of the static split.)
- **Multiple NUMA nodes** (multi-socket): static schedule, and all available threads, bound to cores
  (`OMP_PROC_BIND=close OMP_PLACES=cores`, or `spread` to use all sockets' memory bandwidth). Static
  keeps every thread on the data it first touched (see "Memory and NUMA"); with a dynamic schedule a
  thread works on pages of the other socket.
- Implementation: `--schedule dynamic|static` (`src/core/loop_schedule.*`), set once at start-up
  with `omp_set_schedule` (`OMP_SCHEDULE` is ignored); the default is `static` with several NUMA
  nodes (`/sys/devices/system/node`), else `dynamic`; the header line prints the choice. Every loop
  that computes on, or first writes, the per-(Z, r) arrays runs over the same groups of
  `xy_group_points` consecutive r points with `schedule(runtime)`. These are the fused T_xy + V loop,
  `apply_xy` and `PotentialOperator::apply`, and the first writes of the wave function, the potential
  grid and the exp(−iV dt) table. So with `static,1` thread t owns groups t, t+T, ... in every one of
  them (first touch matches). Only chunk 1 is offered: `dynamic,1` (one NUMA node) and `static,1`
  (round robin, balanced to within one group; several NUMA nodes). The results are bitwise identical
  with either.
- Not covered: `apply_zr` (T_Z + T_r) works on units that span all (Z, r) points, so on a NUMA machine
  it reads memory of every socket whatever the schedule.
- To be investigated: the group size, larger chunks (Fortran 5.19 used dynamic chunks of
  (nZ − nzpot)·nR/threads points; 5.24 uses static,1), `static,1` vs `dynamic,1` on one node, and a default
  thread count of the physical cores.

## Benchmarking checklist

- Use a realistic grid: `tools/benchmark/run_benchmark.sh [build-dir] [threads] [steps]` (the
  "medium" grid below; ~5 GB of memory). The tiny test grids give misleading rankings (on them
  FFTW beats oneMKL; at realistic sizes it is the other way round or equal).
- **Rebuild every build directory you compare** (`cmake --build build-xxx`); a stale binary once led
  to a wrong conclusion here.
- Repeat each timing at least twice: on WSL2 the same run varies by 20% and occasionally by 2x.
- Fortran vs C++ (whole program): run them one after the other on an idle machine with the same
  `OMP_NUM_THREADS`, under `/usr/bin/time -f "%e %U"`. CPU time / wall time = threads busy on
  average: CPU time compares the work, the ratio shows idle threads (libgomp spin-waiting counts as
  CPU time in both codes, so the ratio is approximate). On WSL2 the program's own "Propagation time"
  (steady_clock) came out ~3.6% *larger* than `/usr/bin/time`'s wall time of the whole run
  (792 s vs 764 s): different clocks; compare like with like only.
- Compare the printed "Propagation time", not the wall time (which includes set-up and the
  potential grid).
- `spodvr_operator_timing <input.json>` (built in `build/tools/`) shows where the time goes.
- Two builds of the time loop, e.g. before and after a change: `tools/benchmark/compare_speed.sh
  --base-build DIR --new-build DIR [--cuda]` alternates their runs and judges the difference against the
  spread of the runs ([CONTRIBUTING: Additions to the time loop](CONTRIBUTING.md#additions-to-the-time-loop)).
  Plot data (`writeDensities`, `dtFrames`, `NormBudget`, `EnergyResolvedSites`, input_schema.md "Plot data keys") are off by default and add
  nothing to the loop when off.
- Check the results of every change: `tools/check_bitwise_refactor.sh` (must be bitwise identical)
  or `tools/compare_propagation.sh` (rounding-level changes, ≤ 1e-13), then the gates
  (`ctest`, and `SPODVR_LONG_TESTS=1 ctest -R 'Long($|\.)'` for the full 7000-step run).
- The final wave packet of two builds, or of the CPU and the GPU (built in `build*/tools/`):
  `spodvr_dump_wave <input.json> <file> [--device cpu|cuda]` (threads: `OMP_NUM_THREADS`; `cuda`
  only in a CUDA build), then `spodvr_compare_wave <a> <b> [tolerance]` (largest difference
  relative to the largest amplitude; tolerance default 0, i.e. bitwise identical; a NaN or inf in
  either file fails, naming the first such element).

## Plot data on the thesis DZ grid (2026-11-20)

The cost of the plot data whose work grows with ψ, measured on `inputs/thesis_fig5_3_dz` cut to 200 steps
(500 a.u.) with `dtFrames` 100 a.u. (6 frames), 8 threads and the RTX 4070 Ti; the program prints it at the end of
the run ("Frames (dtFrames)") and projects it at set-up (the PLOT DATA line, from the per-value costs below).

| | CPU | GPU |
|---|---|---|
| a frame (`dtFrames`: one pass over ψ's Z planes, reduced on the host) | 0.216 s | 0.982 s (most of it the plane copies to the host) |
| per complex value of ψ (nZ·nR·nX·nY·nrot = 4.0e8) | 0.54 ns | 2.45 ns |
| share of the propagation at dtFrames = 5 dtAna (this run) | 0.14 % | 4 % |
| at dtFrames = 25 dtAna (500 a.u.: 200 steps between frames) | 0.02 % | 0.7 % |
| propagation time of the run (200 steps) | 901.9 s | 147.1 s |

`FrameExtras` (all five in one run, the same grid, steps and frames) add host work to each frame, the same on
both backends. Seconds per frame as the program prints them, measured again on 2026-11-25 (the same input, two CPU
runs, their mean) after the angular extra began to transform the (x, y) columns in cache-sized passes:

| measured | angular | diffraction | vibration | rotation_moments | momentum | all five |
|---|---|---|---|---|---|---|
| 2026-11-20 | 1.50 s | 0.46 s | 2.12 s (nR overlaps per value) | 0.35 s | 1.96 s (the FFTs on one thread) | 6.4 s |
| 2026-11-25 | 0.84 s | 0.48 s | 2.12 s | 0.36 s | 1.91 s | 5.7 s |

The PLOT DATA line projects them from per-value costs: the angular extra's from 2026-11-25, the others from
2026-11-20 (their code is unchanged and the two dates agree within 5 %). With all five a frame took 7.16 s on the
CPU on 2026-11-20 (4.6 % of the propagation at dtFrames = 5 dtAna, about 1 % at 25 dtAna) and 8.47 s with the GPU
backend (25 %, about 5 % at 25 dtAna); 6.43 and 6.47 s on the CPU on 2026-11-25 (the GPU was not measured then). The
extras of the CPU's and the GPU's run differ by at most 1.2e-13 of each record's largest value (the propagation's
drift; on the same ψ they are bitwise equal: `CudaBackend.FrameOfTheSameWaveIsTheCpus`), the moments by 4e-19 of the
frame's probability.

The norm budget (`NormBudget`, measured in a run of its own, the same grid and steps): a block-density reduction
after every analysis step (26 in this run; at the averages rows they are the averages' own), 0.586 s each on the CPU
(1.46 ns per complex value of ψ: 1.7 % of the propagation) and 0.067 s on the GPU (0.17 ns: 1.2 %); the PLOT DATA
line projects it from these per-value costs. The CPU's and the GPU's budgets agree to 3.3e-12 of the largest loss
(1.8e-9) and their window norms to 1.1e-13, averages.dat's own difference after 200 steps.

The energy-resolved sums (`EnergyResolvedSites` with one site and `EnergyResolvedEnergies` with two energies, a run
of its own, the same grid and steps): one copy of the site's (Z, r, rotation) column of ψ (2.8e6 values) per
analysis step and a complex multiply-add per value and energy on the host, 1.15 s in the 25 analysis steps on the CPU
(0.099 % of the propagation; 8.3 ns per value per (site, energy) pair, the serial strided gather of the column
dominating) and 0.38 s with the GPU backend (0.27 %; 2.7 ns per value per pair, one download per site and step);
the PLOT DATA line projects them from these per-pair costs and warns above 10 % of an analysis step. The CPU's and
the GPU's sums agree to 4e-14 of the largest sum (the specular wave's; the scattering wave's sums are still small at
500 a.u., 3.6e-4 against 487, and differ by 8e-16 of that scale). The sums take 128 MiB of host memory here (two
pairs plus the specular sums and one column), and `energy_resolved/` 171 MiB (the final and the partial sums).

A frame is 7.6 MiB (45.5 MiB for the six). The CPU's and the GPU's frames of this run are equal at tStart and
differ by 1.2e-13 of the frame's largest cell after 200 steps, the propagation's own drift between the devices (the
frame reductions are bitwise equal on the same ψ: `CudaBackend.FrameOfTheSameWaveIsTheCpus`). Without `dtFrames` the
loop is unchanged (`TimeLoopCalls.*`, `compare_speed.sh`).

## Measurements (AMD Ryzen 7 5800X, 16 threads, WSL2; propagation time only)

Measured 2026-10-26 (GCC 13, static schedule); not re-measured since.

| Case | Baseline (faithful port) | Optimised, oneMKL FFT | Optimised, FFTW | Optimised + PGO (oneMKL) |
|---|---|---|---|---|
| hardwall_short grid (nx = ny = 4, JMax = 4; 100 steps) | 2.8 s | 2.4 s | 2.0 s | |
| medium (nx = ny = 16, JMax = MJMax = 8, 45 rot. states, 1.8 GB wave function; 20 steps) | 32.7 s | 19.0–20.0 s | 19.9 s | 16.9 s |

For the tiny test grids FFTW is faster (oneMKL has a large per-call overhead for 4×4 and length-10
transforms); at realistic sizes oneMKL is as fast or faster. Per time step on the medium case (16
threads): T_Z + T_r ≈ 0.4 s, T_xy ≈ 0.17 s, potential (incl. angular transforms) ≈ 0.33 s.

## Fortran vs C++ (full Dai–Light run, 8 threads, 2026-11-05)

Case `tests/reference/cu111_dailight_small`: 7000 steps on a 176 × 56 × 8 × 8 grid (nZ × nR × nX × nY)
with 15 rotational states (JMax = MJMax = 4; nθ = 3, nφ = 10), plus the on-the-fly analysis. AMD Ryzen 7
5800X (8 cores, Zen 3, no AVX-512), WSL2, `OMP_NUM_THREADS=8`, the three runs one after the other on an
otherwise idle machine; whole program, `/usr/bin/time`. Measured with GCC 13 / gfortran 13, before the
switch to GCC 15 (2026-11-06), and with Fortran 5.19, before the reference moved to 5.24; not
re-measured since.

| Binary | Wall time | CPU time (user) | Threads busy (CPU / wall) |
|---|---|---|---|
| Fortran 5.19 (gfortran -O3, FFTW, no `-march`) | 680 s | 5255 s | 7.7 |
| C++, default flags (x86-64-v3, no FMA, LTO, oneMKL) | 764 s | 5040 s | 6.6 |
| C++, `SPODVR_FAST_MATH=ON`, `SPODVR_ARCH=native`, PGO (trained on 200 steps of the same case) | 675 s | 4489 s | 6.7 |

- The C++ needs less CPU time than the Fortran (−4% with the default flags), but keeps the 8 threads
  less busy (6.6 of 8 against 7.7): it loses on wall time through load imbalance, not through slower
  kernels. At the Fortran's parallel efficiency the default build would take about 650 s.
- Main cause (from the code, not yet measured per thread): the fused T_xy + V loop
  (`apply_xy_and_potential`) ran over (Z, r) groups with `schedule(static)`. Here one group is a
  whole Z row, and only rows iz < nzpot (125 of 176; medium grid 113 of 176) do the angular transform
  and exp(−iV dt); the others are one scalar multiply. A static contiguous split gives threads 6–7
  almost only cheap rows. The Fortran (`SplitOperator.f90` KineticAndPotentialOp) uses
  `SCHEDULE(DYNAMIC, chunkSize)` for exactly this reason. Minor: the specular grid operator is serial.
- Since 3c1d91b this loop uses `schedule(runtime)`: dynamic,1 by default on one NUMA node, static,1
  on several ("Threads and loop scheduling"); bitwise identical results. On the grids of
  `inputs/thesis_fig5_3_*` as of 3c1d91b (DZ: nZ 128; JMax 28, 435 rotational functions, 8 threads,
  40 steps) the
  propagation time went from 176.9 to 154.5 s (DZ, −13%) and from 230.3 to 208.6 s (ER, −9%). The full
  Dai–Light benchmark above has not been re-run yet.
- fast-math + native + PGO: −12% wall, −11% CPU time against the default build. `-march=native` adds
  little on Zen 3 (no AVX-512: the same AVX2 as x86-64-v3); the gain is fast-math and PGO.
- fast-math changes results by ~1e-12 (norm 2e-12 relative, probabilities 1.5e-12 absolute against the
  default build; the limit for rounding-level optimisations is 1e-13). Gates: all regression gates of
  the regular suite and the long hard wall gate pass. The long Dai–Light gate failed on 2 of 1435
  probabilities with the then floor of 1e-12, both reaction probabilities (1 − sum): deviations
  2.0e-12 (E = 0.42 eV; default build 0.36e-12) and 5.3e-12 (E = 0.44 eV, printed half unit 5e-12;
  default build 4.1e-12). The floor was then raised to 1e-11 (reasoning in
  `tests/analysis_reference.hpp`), with which the fast-math build passes. Three unit tests with exact
  double comparisons fail by 1 ulp. Not the default build.
- Re-measured with GCC 15 (2026-11-07/08, [validation report](validation_thesis_fig5_3_dz/README.md)):
  - Both fast-math builds (`build-fast`, `build-cuda-fast`) fail gate 1's hard-wall V<sub>asy</sub> table by
    1.6e-14 against 1e-14; the default build passes. All other regular gates pass. (Plain
    `-ffast-math`; since NaN and inf are kept, both pass that table:
    [The fast-math build](#the-fast-math-build-spodvr_fast_math).)
  - On the thesis grid (`inputs/thesis_fig5_3_dz`, 7000 steps, 435 rotational functions) the effect
    is larger: `build-cuda-fast` against `build-cuda` 7.8e-12 (norm-weighted relative S-matrix
    difference), 7.8× the figure above. Most of it is a uniform amplitude offset of 6.4e-12. Against
    the Fortran the default GPU build is 3.5e-13 off, the fast-math builds 7.5e-12 (CPU) and 7.9e-12 (GPU), propagation only.
  - A default build refuses a fast-math build's native checkpoint and BK files (and vice versa): the
    stored effective `ZOptFactor` differs by 1 ulp and the reader compares exactly (README "Continuing a run (restart)").
- Earlier measurement with 16 threads (hyperthreads, includes test overhead): Fortran 637 s, C++ 816 s.

## CRP library (SystemID `CRPlibrary`, 2026-11-09)

Setting up the potential of a CRP data set costs microseconds per point, and it dominates the
set-up. Measurements on the synthetic data sets of the library tests: the gate cases
`tests/reference/crp_*_synthetic_small` enlarged to nX = nY = 12 and JMax = MJMax = 8 (committed: 6 × 6, C4v
8 × 8, JMax 4) (nθ = 5, nφ = 18;
C4v with `nPhisOptimal` nφ = 20). That is 80 × 32 × 144 × 90 = 3.3·10⁷ PES evaluations, in
potential-only runs with 8 threads on an otherwise idle machine (GCC 15 / gfortran 15). The Fortran
(5.19) time is the wall time of the whole run (two runs differed by up to 15 %); the C++ time is the
"6D potential computed in" line.

| Data set | Fortran | C++ without S2–S4 | C++ | C++ with `UseSymmetry` + `nPhisOptimal` ((x, y) points computed) |
|---|---|---|---|---|
| C6v | 19.3 s | 17.4 s | 9.6 s | 1.3 s (19 of 144) |
| C3v | 38.6 s | 26.7 s | 11.6 s | 2.5 s (31 of 144) |
| C4v | 14.0 s | 12.0 s | 6.5 s | 1.5 s (28 of 144) |

One thread, per evaluation (`build/tools/spodvr_crp_timing <data set>`: the QD wrapper at 98496
points spread over the cell, Z = −1..8, r = 0.6..4.1 and the orientations; best of 3; every V
checked bitwise against the plain path):

| Data set | plain | S2 cluster pruning | S3 V only | S4 shared grid lookup | all |
|---|---|---|---|---|---|
| C6v | 2.41 µs | 2.33 | 1.97 | 1.94 | 1.42 |
| C3v | 4.46 µs | 3.05 | 3.52 | 3.65 | 1.77 |
| C4v | 1.97 µs | 1.79 | 1.47 | 1.54 | 1.03 |

- `UseSymmetry` (the Fortran switches it off for C3v and C4v) evaluates the PES only at the
  symmetry-unique (x, y) points; the potential differs from the full one by rounding only (self-check
  ≤ 6e-13 eV). Recommended for production runs. The library speed-ups S2–S4 leave every result
  bitwise unchanged ([crp_library.md](crp_library.md) "Speed").
- Profile before S2–S4 (perf, one thread, `-O2` without LTO): the MURII cluster sum of the
  atom-surface PES took 45 % (C3v: 256 atoms per atom, most beyond the cut-off of the corrugation
  function), 11 % (C6v) and 13 % (C4v); the grid lookup of the molecular cuts (`locate_interval`,
  once per cut although the cuts share their grid) 9–15 %; libm (cos/sin of the site functions,
  acos/atan2) 12–22 %; the rest the interpolation and the derivatives the QD wrapper discards.

## What was optimised (and how it relates to the Fortran code)

| Change | Results |
|---|---|
| Compiler flags above, LTO, `-march` | bitwise identical |
| T_xy and V applied per group of (Z, r) points in one pass (as Fortran `KineticAndPotentialOp`) | bitwise identical |
| exp(−iV dt) precomputed (≤ 4 GiB) | bitwise identical |
| First-touch parallel initialisation | bitwise identical |
| T_Z + T_r as one 2D (r, Z) FFT on gathered contiguous units (Fortran: 1D FFTs in Z, then r) | ≤ 1e-14 |
| T_xy as one 2D (x, y) FFT per group of points, gathered with a single batch dimension | ≤ 1e-14 |
| Angular transform: the (x, y) columns of a point in passes of `AngularTransform::columns_per_pass` (58 KiB of DVR blocks; DZ: 4 of 144 columns), each with one batched φ FFT | bitwise identical to one pass over all columns (2026-11-22: DZ and ER runs, all output files, oneMKL build; the DZ final ψ also in the FFTW and no-MKL builds; the unit tests compare exactly in all three) |
| θ sums of the angular transform column by column, five θ rows at a time (each sum keeps its order of terms) | bitwise identical |
| T_xy on the block itself when a group holds one (Z, r) point and there is no momentum shift (DZ, ER) | bitwise identical |
| Merged scalar factors (optical × rotation × gas phase) | ≤ 1e-14 |
| oneMKL BLAS/LAPACK and FFTs | ≤ 1e-14 |

The angular transform in column passes with T_xy in place, measured on 2026-11-22 (build `build`:
Release, oneMKL, `x86-64-v3`, LTO, no PGO; 8 threads, Ryzen 7 5800X, quiet machine; "Propagation time"
of runs alternating with the build before the change):

| Grid | Before (s per step) | After (s per step) | Change | Runs (spread) |
|---|---|---|---|---|
| DZ (`inputs/thesis_fig5_3_dz`, 16 steps) | 4.822 | 3.805 | −21.1 % | 6 + 6 (1.6 %, 1.4 %) |
| ER (`inputs/thesis_fig5_3_er`, 8 steps) | 5.795 | 3.871 | −33.2 % | 3 + 3 (4.7 %, 1.4 %) |
| medium grid (`tools/benchmark/compare_speed.sh`, 50 steps) | 50.20 s | 48.80 s | −2.8 %, within the spread | 5 + 5 (4.0 %, 4.9 %) |

The medians are quoted; the gain counts where it exceeds the larger spread. The medium grid (JMax 8:
DVR blocks of 1520 B, so 32 of its 256 columns per pass; several r points per T_xy group, so no T_xy in
place) gains little; its work arrays shrink from 70 400 to 49 120 values per thread.

Not done:

- FFTW wisdom / `FFTW_MEASURE`: oneMKL (the default) ignores planner flags, and measured plans would
  make results depend on the planning run.
- BLAS GEMM for the θ sums of the angular transform: the matrices are tiny for the test grids, and the
  sums now run column by column in cache-sized passes (above); a batched GEMM would change the order
  of the terms.

## GPU backend

The CUDA backend (`--device cuda`) is described, with its measurements, in [cuda.md](cuda.md).
