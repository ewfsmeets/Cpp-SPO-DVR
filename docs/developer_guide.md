# Developer guide

How the C++ code is organised, the rules it follows, and what to touch (and which test notices a
forgotten step) for the common changes. The method itself, as the code implements it:
[method.md](method.md). Building, formatting and the test suite: [CONTRIBUTING.md](CONTRIBUTING.md).
The GPU backend has its own guide: [src/cuda/README.md](../src/cuda/README.md); the CRP library port:
[crp_library.md](crp_library.md).

## Module map

One line per directory of `src/`, with the Fortran files it replaces. Every `.cpp` file starts with a
comment naming its responsibility and, where there is one, its Fortran origin. A directory name links to
its own guide where it has one: the physics and the code of that part and its differences from the Fortran;
all but `crplib/` have a section on changing that code (in `cuda/` §5, before its appendices). Read it before
changing the code.

| Directory | What it holds | Fortran |
|---|---|---|
| `app/` | the program driver (`run.cpp`: input, grids, PES, gas phase, propagation, output), the command line, the backend factory (the only `#ifdef SPODVR_HAVE_CUDA`), the fine-analysis run | `Main.f90` |
| `input/` | the JSON reader and the checks made while reading, `validate_input`, the derived parameters (`build_config`), the plot-key checks | `InputNew.f90` (ReadInput, ValidateInput, ProcessInput), `Setup.f90` (scalar part) |
| `core/` | constants, the two unit sets, tolerant real comparisons, errors, aligned vectors, the loop schedule | `constants.f90`, `MyOperators.f90` |
| [`grids/`](../src/grids/README.md) | the Z, r, x, y grids with their momenta, the (θ, φ) DVR grid, Gauss–Legendre, associated Legendre functions, the rotational basis | `Setup.f90`, `setupdvr.f90`, `angulargrid.f90`, `legendre.f90` |
| [`potential/`](../src/potential/README.md) | the `Potential` interface and the PESs (hard wall, Dai–Light, Persson, the CRP adapter, the SCM correction in `scm/`), the factory, the potential on the grid, the surface-symmetry self-check, the 2D cut | `H2SurfaceSystem.f90`, `Potential.f90`, the PES modules, `DistortedSurfacePES.dir/` |
| [`crplib/`](../src/crplib/README.md) | the CRP library port (standard library only, own constants and units) | `CRPlibrary.dir/` |
| `fortran_text/` | the list-directed reader shared by `crplib/` and the SCM code | gfortran `READ(unit,*)` |
| [`symmetry/`](../src/symmetry/README.md) | surface operations, point groups from generators, the lattice, the grid symmetry (representatives and orbits) | `C*vSurfaceSymmetry.f90` (generalised) |
| [`gasphase/`](../src/gasphase/README.md) | the Fourier grid Hamiltonian of the vibration and the rovibrational states | `FourierGridHamiltonian.f90`, `GasPhase.f90` |
| [`propagation/`](../src/propagation/README.md) | the operator stages (kinetic, potential, specular, angular transform), their tables, the split-operator schedule, the CPU backend, the time loop, averages, the analysis surface, the initial packet, the memory estimate | `SplitOperator.f90`, `KineticOp.f90`, `Potential.f90`, `Absorption.f90`, `TwoGrids.f90`, `transform.f90`, `WaveFunction.f90`, `Averages.f90` |
| [`cuda/`](../src/cuda/README.md) | the GPU backend (optional) | — |
| `analysis/` | the analysis basis, Balint-Kurti coefficients, the S matrix, the fine analysis, the norm budget (what each absorber removes per analysis window), the energy-resolved sums | `RotDifBasis.f90`, `Analyzor.f90`, `AsympInfo.f90` |
| `frames/` | the reductions of ψ for `dtFrames` and `FrameExtras` | — |
| `io/` | native checkpoint and BK files, the Fortran restart files, gfortran unformatted records, series directories | `WaveFunction.f90`, `AsympInfo.f90` |
| `fft/` | the FFT interface and its FFTW3-API implementation (oneMKL or FFTW), valid FFT sizes | `ffts.f90`, `fftw_2_scs.f90` |
| `linalg/` | the symmetric eigensolver interface and its LAPACK implementation | `jacobi.f90` (replaced by LAPACK) |
| `report/` | everything printed and every data file (numerical modules return data and print nothing) | the Fortran's output statements |

## The propagation in one page

In depth: [src/propagation/README.md](../src/propagation/README.md) (the CPU stages, with the physics) and
[src/cuda/README.md](../src/cuda/README.md#3-one-time-step-everything-that-runs-in-order) (the GPU).

- `WavePacketPropagation` (`propagation/propagation.cpp`) runs the time loop: per analysis step one
  call of the backend, then the analysis (BK coefficients, S-matrix sums), the averages (every dtAve)
  and the plot data. Observers (`PropagationObserver`) receive the analysis steps; `app/run.cpp`
  writes the checkpoint after the loop.
- `PropagationBackend` (`propagation/propagation_backend.hpp`) is the seam between the time loop and
  the stages: one virtual call per analysis step. `CpuBackend` holds ψ in host memory; `CudaBackend`
  in GPU memory.
- One analysis step is the list `analysis_step_schedule` (`propagation/split_operator_schedule.hpp`):
  T/2 V, (T V) n − 1 times, T/2. Both backends loop over the same list; what one T block and one V
  block do: [method.md](method.md#one-analysis-step).
- The stages: `ScatteringKineticOperator` (T_Z + T_r, T_xy), `PotentialOperator` (absorbers, rotation,
  the coupling to the specular grid, exp(−iV dt) in the DVR), `SpecularOperator` (the incoming channel
  on its own grid), `AngularTransform` (FBR ⇄ DVR). Each owns plain tables precomputed by
  `make_propagation_tables` and is applied to the whole wave function, OpenMP over fixed work units
  inside. The GPU backend has a twin of each, reading the same tables.
- Memory layouts (first index fastest, as in the Fortran): the scattering wave `(irot, iy + ny·ix,
  ir + nr·iz)`, the specular wave `(ir, iz)`, the potential `(iφ + nφ·iθ, ixy, ir + nr·iz)`. The GPU
  keeps ψ as `(izr, irot, ixy)`.
- The stored potential is −V·dt, and only for Z below z_asymptotic (`nz_potential` points).
- How the CPU blocks the work (column passes of the angular transform, the in-place T_xy) and why the
  bits never depend on the machine: [src/propagation/README.md](../src/propagation/README.md#7-parallel-execution-and-reproducibility).
- Results never depend on the thread count: every point is independent, every reduction has a fixed
  order, and work units have a fixed shape.

## Coding rules

The same rules as for the existing code; reviews check them.

- **Pointers:** only `std::unique_ptr` and `std::shared_ptr`. No raw pointers, owning or not, and no
  `new`/`delete`; non-owning access uses references, `std::reference_wrapper` or `std::span`. The
  exceptions are C-API boundaries, each kept local to its file: the FFTW calls in
  `fft/fftw_fft.cpp`, LAPACK in `linalg/lapack_eigensolver.cpp`, the allocator of `AlignedVector`,
  the `char*` calls of the binary file helpers (`io/binary_file.hpp`), `std::from_chars` in the
  list-directed reader, and device pointers in `src/cuda/` (owned by `DeviceBuffer`; kernels and
  launchers take raw device pointers) and in the GPU timing tool `tools/benchmark/cuda_operator_timing.cpp`,
  which calls those kernels and launchers directly.
- **No globals.** The configuration is an immutable `Config` built by `build_config` and passed
  explicitly.
- **Arrays:** multi-dimensional data are a flat `std::vector` (or `AlignedVector` for large arrays)
  with the index arithmetic in named helpers. Large arrays are not zeroed on allocation: every element
  is written, in parallel with the loops' own schedule (first touch), before it is read.
- **Constants and units:** one `Constants` object; the two Fortran unit sets `units::legacy` and
  `units::precise`, always passed explicitly, never a factor written into the code. `src/crplib/`
  keeps the CRP library's own units.
- **Readability:** code for a physicist who knows the Fortran. Short functions with one job; plain
  loops and simple data structures, no clever templates or member-pointer tricks; comments say what a
  block computes and why, not how the syntax works. A floating-point variable initialised from an
  `int` is declared `double`, never `auto` (`auto ord = order;` turns `amj / ord` into integer
  division).
- **Origins:** a ported routine names its Fortran origin in a short comment
  (`// Fortran: SplitOperator.f90 Propagate`). Every `.cpp` file starts with a 1–3 line comment naming its
  responsibility and, where there is one, its Fortran origin; a header documents each type and function it
  declares, with its Fortran origin. A Python copy of C++ code names it in a `Shadows:` line of its docstring.
- **Numbers:** `double` and `std::complex<double>` everywhere; no FMA, no fast-math in production
  (`-ffp-contract=off -fno-fast-math`). A refactor meant to keep the numbers must keep them bitwise
  (`tools/check_bitwise_refactor.sh`; CONTRIBUTING, "Numerically neutral changes and rounding").
- **NaN fails every comparison:** reduce deviations with `nan_aware_max` and write checks as
  `EXPECT_LE(worst, tol)` ([validation.md](validation.md)).
- **Fortran semantics:** reproduce them unless a deviation is decided, and record every deviation in
  [fortran_deviations.md](fortran_deviations.md) with a test. The tolerant comparisons of
  `MyOperators.f90` are `fortran_compare::rgt` and friends (absolute 1e-12); use them only where the
  Fortran uses `.RGT.` and the like, plain operators where it uses `>`.

## Checklists

Most steps name the test or check that notices when they are forgotten, or say that nothing does. The
*gates* are the regression tests against the Fortran reference data ([validation.md](validation.md#gates)):
1 the potential (1a V_asy(r), 1b the 6D grid, 1c the write2DPES cut), 2 the gas-phase states, 3 the propagation,
4 the on-the-fly analysis, 5 the fine analysis.

### A new potential energy surface

Read [src/potential/README.md](../src/potential/README.md) first: [§1](../src/potential/README.md#1-coordinates-and-conventions) (the coordinates and
Z_asymptotic), [§3](../src/potential/README.md#3-from-the-pes-to-the-stored-grid) (what the run does to V) and
[§8](../src/potential/README.md#8-writing-or-changing-a-pes) (the contract every PES satisfies); §2 describes the existing PESs.

1. The class: `potential/<name>_potential.{hpp,cpp}` implementing `Potential` (`value()`, `system_parameters()`,
   `name()`) in the coordinates of §1 and by the contract of §8: `value()` const, thread-safe and in eV; the
   symmetry centre (a top site, say) at x = y = 0, and for C3v a mirror line along the Cartesian y axis (the
   "mirror at 90°" of [src/symmetry/README.md §3](../src/symmetry/README.md#3-the-point-groups-and-the-lattice)).
   The smallest template is `hard_wall_potential.{hpp,cpp}`; `crp_potential.{hpp,cpp}` shows a PES with a data
   file and its `InputError`. Steps 5 to 7 notice a wrong convention.
2. Its `.cpp` in the source list of `spodvr_core` in `CMakeLists.txt` (next to
   `src/potential/hard_wall_potential.cpp`) — the link fails otherwise.
3. Its `SystemID` in `potential/potential_factory.cpp`: the constant at the top, `potential_is_implemented`,
   `make_potential` and the list in the error message at its end. Missing from the first three, an input with it
   fails ("Unknown system ID" from the input checks, or "unknown system ID '…' (implemented: …)" from
   `make_potential`); missing from the message, nothing notices. `Checks/InputViolation` (`tests/test_input.cpp`)
   uses `H2Pt111` as its unknown SystemID: a port of that PES picks another one there — that row fails otherwise.
4. Its data files, if any (an analytic PES has none):
   - the files in `potentials/` (tracked: the root `.gitignore` lets `potentials/` in although it ignores
     `*.dat` elsewhere);
   - a path to them is a new input key: [A new input key](#a-new-input-key) applies too;
   - the key in `STAGED_DATA` (`tools/fortran_reference/reference_config.sh`): `stage_inputs` then copies the file
     into the Fortran's run directory and sets the key in its `DVR.inp` — the Fortran reference run does not find
     the file otherwise. The case's `DVR.inp` already holds the short name `stage_inputs` writes (as the CRP cases
     hold `dataset`), and the file goes into `FortranReference.StagingOfTheCasesUnchanged`
     (`test_reference_tools.sh`), which fails otherwise;
   - the key in `resolve_repository_paths` (`tests/reference_case_input.hpp`), which makes the path absolute — the
     C++ regression tests do not find the file otherwise;
   - the key in `RegressionHarness.DataPathsResolveAgainstTheRepositoryRoot`
     (`tests/test_regression_propagation.cpp`): nothing notices it missing;
   - a Fortran module that opens a fixed file name (most unported ones) has no `DVR.inp` key for it, so
     `stage_inputs` cannot stage the file: extend `stage_inputs` and `staged_inputs` (which lists the inputs of
     every MANIFEST line) to copy it into the run directory, as the Fortran's job scripts do (upstream `job.dir`,
     `POTSYSTEMDIR`); a C++ key in place of the fixed name is a deviation
     ([fortran_deviations.md](fortran_deviations.md)).
5. Unit tests in `tests/test_potential.cpp`, as `Cu111Potentials.*`: the system parameters and `name()` through
   `make_potential`; V periodic over the lattice; V invariant under the point group about x = y = 0; with
   `HomoNuc` the exchange of the atoms, V(π − θ, φ + π) = V(θ, φ) (`HomonuclearExchange`; the symmetry
   self-check does not test it); the gas phase at Z_asymptotic. A PES without CRP or SCM parts (`crp_potential()`
   and `scm_potential()` empty) also goes into the list of `Potentials.OnlyCrpAndScmHaveTheirParts`. Nothing
   notices missing unit tests; until step 6 they are the PES's only tests.
6. A Fortran reference case: [A new regression case](#a-new-regression-case) (gates 1, 2 and 1c; gates 3 and 4
   when the PES needs a propagation test of its own). Gate 1b allows 1e-13 of max(\|V\|, 1 eV)
   (`potential_tolerance` in `tests/test_regression_pes.cpp`); a PES that needs more gets its own value in
   `potential_tolerance_of`, the reason in [validation.md](validation.md#gate-1-potential) and a negative test that
   fails it (as `RegressionPesScmNegative`). A PES without a Fortran counterpart has no gate 1: say in
   validation.md what replaces it.
7. If its point group is not `none`: a `SymmetryCheck.<Name>Passes` test (as `SymmetryCheck.DaiLightPasses`,
   `tests/test_potential_symmetry.cpp`) and, if `UseSymmetry` is meant for it, a `"<case>+UseSymmetry"` entry in a
   `RegressionPes` list (gate 1b on the reduced grid, as the CRP cases). Nothing notices them missing; at run time
   `UseSymmetry` runs the PES self-check (`SymmetryTolerance`).
8. The wave-packet designer (`tools/wave_packet_designer/`; [Changing code that a Python tool
   copies](#changing-code-that-a-python-tool-copies)) — nothing notices it missing: the designer then treats the
   SystemID as unknown:
   - in `program/potential_systems.py` an `ANALYTIC_SYSTEMS` entry (Z_asymptotic, point group, lattice constants)
     or, for parameters from a data set, the ID in `DATA_SET_SYSTEMS`; the new `.cpp` in its `Shadows:` lines;
   - with built-in lattice constants, the PES in `test_lattice_constants_match_the_cpp` (the designer's
     `tests/test_validate.py`);
   - optionally its gas phase in `program/gas_phase_potentials.py`.
9. The docs (nothing checks the SystemID list; check by hand):
   - [input_schema.md](input_schema.md): the `SystemID` row and its list of implemented PESs;
   - [port_status.md](port_status.md): a Fortran PES's row moves from "Not ported" to the ported table (a PES the
     Fortran lacks gets a new row there); the "Other 5.19 features" row of [upstream_sync.md](upstream_sync.md)
     covers the data-file PESs not ported, and a PES added upstream since 5.19 has its own row there;
   - the four Fortran systems marked `PESMixingAlfa` in port_status.md take that key (the α of their own mix),
     which the C++ refuses (`input/json_input.cpp`,
     [fortran_deviations.md](fortran_deviations.md#not-ported-pes-cache)): porting one lifts that refusal and
     changes those texts;
   - the repository's `README.md`: the table of potentials and the count of the Fortran's potentials not ported;
   - `src/potential/README.md`: the number of surfaces in the introduction and in §2's heading (its contents line
     links that heading: `Docs.Consistency` fails on the old anchor), a §2.x section, the table of §2, the count in
     §6 and the file table of §7;
   - the PESs named in the module map above.

A port of a Fortran PES module also follows [Porting a Fortran routine](#porting-a-fortran-routine); for a PES,
copy every literal verbatim as well.

### A new input key

1. Add the field, with its Fortran default (`globaldata.f90`), to `InputParameters` (`input/config.hpp`);
   derived quantities go into `build_config` (`input/process.cpp`).
2. Read it in `input/json_input.cpp` (optional keys keep existing inputs valid) and check it where the
   Fortran does (while reading, or in `input/validate.cpp`) — a violating row with the check's message in the
   `Checks/InputViolation` table of `tests/test_input.cpp`; an unknown key is an error, so a key
   that is never read fails every input that uses it. Where the Fortran's checks live in the C++: ReadInput
   in `input/json_input.cpp`, ValidateInput in `input/validate.cpp`, `Setup.f90` (on the grid, inside an
   absorber) in `grids/spatial_grids.cpp`, `setupdvr.f90` and `transform.f90` in `grids/angular_grid.cpp`,
   CoherentStateFunc (TolSp) in `propagation/initial_wave_packet.cpp`, MorphPotential's in
   `input/morphing_input.cpp`; the C++-only plot keys in
   `input/validate_outputs.cpp`, a PES's own keys in its class in `potential/`.
3. Document it in [input_schema.md](input_schema.md) — `Docs.Consistency` fails on an undocumented key.
   It sees a key only in `input/json_input.cpp`, in the forms `in.read("Key", …)`, `in.contains("Key")`,
   `InputError("Key", …)` or a `{"KeyA", "KeyB"}` list; a key read elsewhere is not checked.
4. If a restart must not change it: add it to the list `restart_parameters` builds (`io/checkpoint.cpp`) —
   `Restart.MismatchingInputIsAnError` shows the pattern. An optional feature appends its entries only when
   it is on (`add_low_z_absorber`, `add_morph_identity`) and names the on/off case in
   `parameter_list_mismatch`, so that the checkpoints of runs without it stay readable; an entry in
   `fixed_restart_parameters` changes the list of every file.
5. Add it to the wave-packet designer's key table (`tools/wave_packet_designer/program/json_input.py`)
   — `WavePacketDesigner.InputReading` fails otherwise — and port its checks there if the designer
   uses it (the `Shadows:` lines name the C++ files).
6. If it switches an addition to the time loop: free when off — `TimeLoopCalls.*` count the backend
   calls (CONTRIBUTING, "Additions to the time loop").
7. If it changes what the run computes: record it in `run_info.json` (`report/run_info_file.cpp`,
   `tests/test_run_info.cpp`, [output_files.md](output_files.md#run-metadata)) and echo it in the printed
   set-up (`report/sections.cpp`): nothing notices either missing.
8. If it opens a code path: a case in `tools/check_bitwise_refactor.sh` (its header lists them); otherwise
   later refactors of that path are checked by the gates only.

### A change to an operator stage

What a stage computes (operator decomposition, factor order, tables, reduction order) changes in both
backends in the same commit, or in neither ([cuda.md](cuda.md#one-method-two-executions)); how it runs may
differ. The changes, what to do with them and which test notices:
[src/propagation/README.md](../src/propagation/README.md#10-changing-the-propagation); the kernel rules:
[src/cuda/README.md](../src/cuda/README.md#5-before-you-change-a-kernel).

### A new large array

1. Allocate it as `AlignedVector`, first written in parallel with the schedule of the loops that use
   it.
2. Add it to the memory estimate (`propagation/memory_estimate.cpp`, and `estimate_gpu_memory` in
   `cuda/cuda_backend.cpp` for the GPU) — `MemoryEstimate.MatchesAllocations` and
   `CudaBackend.MemoryEstimateMatchesTheAllocations` compare the estimates with the allocations; run
   the tests of the `build-poison` variant (`SPODVR_POISON_UNINITIALISED`): a read before the first
   write shows up as NaN.
3. Follow in the designer's copy (`tools/wave_packet_designer/program/memory_estimate.py`) and
   regenerate `expected_cases.json` — `MemoryEstimate.MatchesTheWavePacketDesignerCases` (and its
   `CudaBackend` twin) fail until it does.
4. If the estimate of the thesis inputs changes, update the figures quoted from it (nothing checks them;
   `git grep -n 'GiB' -- '*.md'`): the DZ CPU and GPU estimates in README "Inputs", [cuda.md](cuda.md#memory),
   `inputs/thesis_fig5_3_dz/README.md`, `inputs/thesis_fig5_3_dz_plotting/README.md` and
   `tools/wave_packet_designer/README.md`; the ER ones in README, cuda.md and `inputs/thesis_fig5_3_er/README.md`.

### A new output file

1. Write it in `report/` (numerical code returns the data; `Docs.Consistency` finds file names only in
   `src/app`, `src/io` and `src/report`) in one of the existing forms: a TSV table that starts with `#` lines
   explaining the columns and units, then a header line naming them (`report/analysis_files.cpp`), numbers compared with the Fortran written with
   `%.16e`; or, for arrays over time, a series directory (`io/series_writer.hpp`,
   [output_files.md](output_files.md#series-directories-binary-plot-data)). No positional files without a header.
2. Document it in [output_files.md](output_files.md) — `Docs.Consistency` checks the file list.
3. If the plot tool reads it: its reader in `tools/plots/readers/` and the fixture runs
   (`PlotRuns.*`).

### A new regression case

1. A directory `tests/reference/<case>/` with the Fortran input `DVR.inp` (`Name : value;`; a key the
   Fortran does not pre-register needs its type: `Name : REAL : value;`) and an `input.json` with the same
   parameters: nothing compares the two, so check them key by key. Grids and packet:
   [inputs/README.md](../inputs/README.md).
2. The reference files, from the scripts of `tools/fortran_reference/`:
   - `run_setup_reference.sh <case>` (gates 1 and 2), `run_pes_cut_reference.sh <case>` (gate 1c),
     `run_propagation_reference.sh <case>` (gates 3 and 4), `run_fine_analysis_reference.sh <case> <variant>`
     (gate 5);
   - gate 1c reads the case's `pes_cuts.json`: one case of each PES carries one (copy
     `tests/reference/cu111_dailight_small/pes_cuts.json`) — nothing notices a PES without cuts;
   - the scripts also write the case's `MANIFEST.tsv` (the sha256 and provenance of every reference file) —
     `ReferenceManifest.FilesMatch` fails without it;
   - the same runs as lines of `regenerate_all.sh` (`setup <case>`, `pes_cut <case>`, `propagation <case>`,
     `fine <case> <variant>…`) — nothing notices them missing.
3. The tests:
   - gates 1 and 2: the case in an `INSTANTIATE_TEST_SUITE_P(<Name>, RegressionPes, …)` list of
     `tests/test_regression_pes.cpp`, for gate 1c also in the `RegressionPesCut` list, and in
     `required_reference_cases` there — nothing notices a case missing from these lists. Without
     `required_reference_cases` a missing reference file makes the case skip: ctest's `RegressionPes` (every test of that
     program except the suites `RegressionPesScmNegative` and `RegressionPesMorphNegative`, as one test;
     [CONTRIBUTING](CONTRIBUTING.md#selecting-tests)) fails on that skip, a direct run with a filter does not;
   - gates 3 and 4: a `run_gate("<case>", make_cpu_backend, References::required)` test in
     `tests/test_regression_propagation.cpp`, its GPU twin in `tests/cuda/test_cuda_regression.cpp` and the
     measured gate-4 counts in `fort25_pins` (`tests/regression_gate.hpp`): without them the gate fails with "no
     pinned gate-4 counts". Without `References::required` a missing reference file makes the propagation test
     skip (green);
   - gate 5: a `run_gate("<case>", "<variant>", References::required)` test in
     `tests/test_regression_fine_analysis.cpp` and the measured count of negligible fort.25 rows in
     `fort25_negligible_rows` there — without it the test fails with "no pinned fort.25 skips";
   - `SpatialGrids.RepositoryInputsHaveNoGridPointWarnings` (`tests/test_grids.cpp`) counts the inputs in the
     repository: raise its count — it fails otherwise.
4. The case in its gate's subsection of [validation.md](validation.md#gates): `Docs.Consistency` fails on a case
   directory it does not name. A new gate needs a `### Gate N:` heading there (`Docs.Consistency` fails on a
   `GateN` test without one).
5. The CI ([CONTRIBUTING](CONTRIBUTING.md#continuous-integration)): a new propagation gate runs in the shard
   `propagation-c` without any change; if that shard's job grows much longer than the others, name the gate in
   `propagation-a` or `-b` of `tools/ci/run_test_shard.sh`. A test that is meant to skip (a long test) needs a row
   in `tools/ci/expected_skips.tsv` — the CI's "Test results" job fails on any skip not listed there.

### Porting a Fortran routine

1. Cite the routine in a short comment; keep the Fortran's order of operations where it decides the
   bits.
2. Check its quad-precision literals and expressions (`-fdefault-real-8` promotes `DOUBLE PRECISION`, `DFLOAT`,
   `DBLE` and `…d0`) and its `**` with integer exponents (`fortran_integer_power`).
3. Compare with the reference install of `tools/fortran_reference/` (`reference_config.sh`: r1727, the upstream
   Fortran 5.24 with later fixes, built with `-O3`), never with the upstream default flags (fast-math and FMA).
4. Record any deviation in [fortran_deviations.md](fortran_deviations.md) with a test; a new gate
   or a looser tolerance needs a negative test that makes it fail.
5. Check the defaults the routine relies on (`globaldata.f90`) and whether the Fortran applies a default even
   when the key is given (absorber D1 was one); a test like `q >= start` on a grid point can fall on the other
   side in the C++ ([the grid-point trap](../src/grids/README.md#33-the-grid-point-trap)); gfortran `-O3`
   evaluates some exp/sin/cos/acos with libmvec, a few ulp from the scalar functions the C++ calls
   ([fortran_deviations.md](fortran_deviations.md)).
6. Update the feature's row in [port_status.md](port_status.md) and, for an upstream change since 5.19, its
   row in [upstream_sync.md](upstream_sync.md) (for a PES: step 9 of
   [A new potential energy surface](#a-new-potential-energy-surface)): nothing checks either.

### Changing code that a Python tool copies

1. Find the copies: `git grep -n '<file name>' tools` (a `Shadows:` line can wrap, so search for the name
   alone; the wave-packet designer copies the input
   checks, the grids, the gas phase and the memory estimate; the plot tool's `copies/` and `readers/` follow
   the analysis and the writers of `io/` and `report/`).
2. Change them in the same commit and run `ctest -R WavePacketDesigner` and `ctest -R '^(PlotRuns|Plots)\.'`.
