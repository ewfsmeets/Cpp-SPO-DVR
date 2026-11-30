# PES morphing

PES morphing changes a potential energy surface in a controlled way, to test how the dynamics depend on one feature of
it: the anisotropy of V in the molecule's orientation, its corrugation along one lattice direction, or a shift of V in
one region of (Z, r). V is written as a sum of spherical harmonics (orientation θ, φ) times plane waves (position over
the surface cell), and each term of the input picks one such component and scales it or adds to it, inside a Gaussian
window in Z and r. The morphed V is then propagated like any other.

Upstream SPO-DVR has had it since 5.21, switched on by a file `pesmorphparameters.dat` in the run directory. Here the
same terms are an input key, and there are two ways to apply them:

- **`Fortran`** (the default) does exactly what the Fortran program does, including a side effect: V changes slightly
  everywhere, also where no term acts, and a scale factor can be applied several times over.
- **`Corrected`** changes only the components the terms name, by the amounts they give.

Both are tested: the `Fortran` mode against the Fortran program on four reference cases, the `Corrected` mode against
the exact change of its terms ([For developers](#for-developers)).

[Quick start](#quick-start) · [The model](#the-model) · [Where it acts](#where-it-acts-in-the-set-up) ·
[The two modes](#the-two-modes) · [Input](#input) · [Output](#output) · [Limits](#limits) ·
[Cost and memory](#cost-and-memory) · [For developers](#for-developers)

## Quick start

Add the terms at the top level of the input file, next to the other keys. Two terms of the reference case
`cu111_dailight_morph_small` (all five are in its `tests/reference/cu111_dailight_morph_small/input.json`):

```json
"PESMorphing": [
  {"n": 0, "m": 0, "J": 0, "mJ": 0, "maxZ": 3.5, "wdthZ": 0.6, "maxR": 1.4, "wdthR": 0.25, "cons": 0.05, "eps": 0.0},
  {"n": 1, "m": 0, "J": 2, "mJ": 0, "maxZ": 3.0, "wdthZ": 0.5, "maxR": 1.5, "wdthR": 0.3, "cons": 0.0, "eps": 0.002}
],
"PESMorphingMode": "Corrected"
```

`MJMax` must equal `JMax` (or be left out). Choose `"Corrected"` for a new study and `"Fortran"` (the default) to
reproduce Fortran results ([When to use which](#the-two-modes)). Run it first as a potential-only run
(`"Potential": true`) and read the block the set-up prints after the potential; abridged, from the reference case in
the `Fortran` mode (2026-11-30):

```text
  PES MORPHING (PESMorphing)
  Mode .................... Fortran (as MorphPotential: all of V is transformed there and back, physics Q3)
  Terms ................... 5
  Largest change of V ..... 7.730e+05 eV at Z = -2.0000, r = 9.0500 bohr
  Largest imaginary part .. 0.000e+00 (theta-weighted, hartree; the Fortran's limit 1e-12, morph D6)
  n  m  J  mJ  maxZ (bohr)  wdthZ (bohr)  maxR (bohr)  wdthR (bohr)         cons          eps  peak W (bohr^-2)
  0  0  0   0       3.5000        0.6000       1.4000        0.2500   5.0000e-02   0.0000e+00        1.0610e+00
  1  0  2   0       3.0000        0.5000       1.5000        0.3000   0.0000e+00   2.0000e-03        1.0610e+00
```

The largest change is where the morph changed V most. Here it is the `Fortran` mode's side effect, at the grid corner
Z = −2, r = 9.05 bohr deep in the repulsive wall, where |V| is of order 1e4 hartree. The same terms in the `Corrected`
mode give 0.438 eV at Z = 3.36, r = 1.40 bohr, near the centre of the first term. `peak W` is the largest weight of a
term ([One term](#one-term)). The largest imaginary part shows how far the back transform stays from the limit at
which the morph stops (0 on the reference cases, in both modes). To see the change on the grid, add `writePotential` and compare with a run without the
terms ([Output](#output)).

## The model

### The expansion

At each grid point (Z, r) of the interaction region (Z \< Z_asymptotic), V is a function of the orientation and the
position in the cell, and is expanded as

```math
V(\theta, \varphi, u, v) \;=\; \sum_{J=0}^{J_\mathrm{max}} \sum_{m_J=-J}^{J} \sum_{n,\,m}
  c_{J m_J n m}(Z, r)\; Y_J^{m_J}(\theta, \varphi)\; e^{-2\pi i\,(n u + m v)},
```

with the spherical harmonics

```math
Y_J^{m}(\theta, \varphi) = \bar P_J^{m}(\cos\theta)\,\frac{e^{i m \varphi}}{\sqrt{2\pi}},
\qquad \int_{-1}^{1} \bar P_J^{m}(t)^2\,dt = 1,
\qquad \bar P_J^{-m} = (-1)^m \bar P_J^{m},
```

orthonormal on the sphere; the Condon–Shortley phase is in P̄_J^m for m > 0 (`src/grids/associated_legendre.hpp`).

- **Angles:** θ from the surface normal (+Z), φ from the first lattice vector a₁ (the grid's x axis) towards a₂
  ([src/potential/README.md](../src/potential/README.md), §1).
- **Position:** u = i_x/nX and v = i_y/nY are the fractional coordinates of the grid point (i_x, i_y) along a₁ and a₂,
  so the plane waves are the reciprocal-lattice components of the cell, skewed or not. n and m are the
  reciprocal-lattice indices, the FFT frequencies −nX/2 + 1 … nX/2 and −nY/2 + 1 … nY/2.
- **The coefficients** come from the program's own transforms, the ones that take the wave packet between grid and
  basis: Gauss–Legendre quadrature in θ and FFTs in φ, x and y (scale 1/N towards the coefficients, 1 back). The θ
  quadrature runs on the full grid of JMax + 1 points; a homonuclear run stores only θ ≤ π/2, and the morph mirrors it
  with V(π − θ, φ + π) = V(θ, φ).

The x, y part of this round trip is exact (nX·nY values, nX·nY coefficients). The orientational part is not: the grid
has (JMax + 1)·nφ orientations, the basis (JMax + 1)² functions (J ≤ JMax), and nφ ≥ 2·JMax + 1. Grid → coefficients
→ grid is the quadrature's projection onto the basis, and what V has beyond J ≤ JMax is folded (aliased) onto it
rather than dropped. That is the reason for the two modes.

### One term

A term has the ten fields of one line of the Fortran file: `n`, `m`, `J`, `mJ` (the component), `maxZ`, `wdthZ`,
`maxR`, `wdthR` (the window) and `cons`, `eps` (the change). At every (Z, r) it updates the eight coefficients
(J, ±mJ; ±n, ±m):

```math
c \;\to\; c\,\bigl(1 + \mathrm{cons}\,W\bigr) + s\,\mathrm{eps}\,W,
\qquad W(Z, r) = W_Z(Z)\,W_r(r),
\qquad W_q(q) = \frac{1}{\sigma_q\sqrt{2\pi}}\exp\!\Bigl(-\frac{(q - q_0)^2}{2\sigma_q^2}\Bigr),
```

with s = (−1)^mJ on the four −mJ coefficients and s = 1 on the others, and (q₀, σ_q) = (`maxZ`, `wdthZ`) in Z and
(`maxR`, `wdthR`) in r.

- **Why eight.** V is real, so c_{J,−mJ,−n,−m} = (−1)^mJ · conj(c_{J,mJ,n,m}); the pair (mJ, n, m), (−mJ, −n, −m)
  with the sign s keeps V real. The other two pairs, (mJ, n, −m) and (mJ, −n, m) with their partners, make an `eps`
  change even in u, in v and in φ separately: cosines only ([below](#what-one-term-does-to-v)).
- **The window.** W_Z and W_r are normalised Gaussians: W integrates to 1 over Z and r, and peaks at
  1/(2π·wdthZ·wdthR) at (maxZ, maxR), the `peak W` of the report. `eps` is therefore an integrated strength: the same
  `eps` in a window half as wide in both Z and r changes V four times as much at the centre.
- **Units.** Centres and widths in bohr, W in bohr⁻², V and the coefficients in hartree. So `cons` is in bohr²
  (`cons`·W is a pure number) and `eps` in hartree·bohr² (`eps`·W is in hartree): the fields and units of the Fortran
  file.
- **Zero indices.** Where n, m or mJ is 0, two of the eight updates hit the same coefficient. With z the number of
  zero indices among n, m and mJ, each coefficient is hit k = 2^z times (k = 1, 2, 4 or 8).
- **Several terms** are applied in input order: a later term's `cons` scales the coefficient as the earlier terms left
  it.

### What one term does to V

An `eps` term (`cons` 0) adds, in the `Corrected` mode,

```math
\Delta V \;=\; \mathrm{eps}\,W(Z, r)\;
  \underbrace{\bigl[Y_J^{m_J} + (-1)^{m_J} Y_J^{-m_J}\bigr](\theta, \varphi)}_{2\,\bar P_J^{m_J}(\cos\theta)\cos(m_J\varphi)/\sqrt{2\pi}}
  \;\cdot\; 2\cos(2\pi n u) \;\cdot\; 2\cos(2\pi m v).
```

Each of the three factors is 2 at a zero index, which is the k-fold hit above. The authors' own model of the morph
(upstream `tools.dir/morphing/morphedhardwallpes.py`) adds exactly this ΔV, with its factors 2, to the analytic hard
wall: `eps` terms only (it reads `cons` but does not use it) and no round trip through the expansion. That is what the
`Corrected` mode does for `eps` terms, and the strongest evidence that the `Fortran` mode's change of V elsewhere is
not intended. Examples, at the window's centre:

| Term (n, m, J, mJ) | ΔV | What it changes |
|---|---|---|
| (0, 0, 0, 0) | 8·Y₀⁰·eps·W = 2.2568·eps·W | the same shift at every orientation and site |
| (0, 0, 2, 0) | 8·Y₂⁰(θ)·eps·W: 5.0463·eps·W end-on (θ = 0), −2.5231·eps·W side-on (θ = π/2) | the anisotropy in θ |
| (0, 0, 2, 1) | −8·√(15/8π)·sin θ·cos θ·cos φ·eps·W = −6.1804·sin θ·cos θ·cos φ·eps·W (note the sign: Condon–Shortley) | the bond tilted towards +a₁ against −a₁ |
| (1, 0, 0, 0) | 2.2568·cos(2πu)·eps·W | the corrugation: varies along a₁, constant along a₂ |

**A recipe for `eps`.** To change V by ΔV₀ (hartree) at the window centre, at the maximum A of the angular and site
factor (A = 2.2568 for (0, 0, 0, 0)), take eps = ΔV₀·2π·wdthZ·wdthR / A. For example, eps = 0.001 hartree·bohr² with
wdthZ = 0.5 and wdthR = 0.2 bohr (peak W = 1.5915 bohr⁻²) in the first row raises V by 3.59e-3 hartree (0.098 eV) at
(maxZ, maxR). Keep the window inside the interaction region: maxZ + 3·wdthZ below Z_asymptotic (printed as
"Z asymptotic" in the INPUT section of the output), or below `ZminSwitch` if the switching to the gas phase should
not touch it ([Where it acts](#where-it-acts-in-the-set-up)).

**`cons` scales V itself**, in the PES's own energy zero, not V − V_asy. (0, 0, 0, 0) with `cons` = 0.05 scales the
isotropic part of V at (Z, r), its average over the orientations and the cell, by 1 + 0.05·W. For the Dai–Light PES
(SystemID `H2Cu111DaiLight`), whose zero is the separated atoms, that average is about −4.47 eV at Z = 4, r = 1.4 bohr
([physics_q3_morphing.md](fortran_bugs/physics_q3_morphing.md)): `cons` = 0.05 at W = 1 lowers V there by about
0.22 eV, mostly by deepening the H–H bond. To change a barrier by a known amount, use `eps`. Where V depends on neither
orientation nor site (the hard wall) all of V is scaled.

## Where it acts in the set-up

The morph changes V once, at set-up, between the PES and the switching to the gas phase, as in the Fortran
(`compute_potential_grid`, `src/potential/potential_grid.cpp`; Fortran `Potential.f90 computeThePES`):

| Step | C++ | Fortran (`Potential.f90`) |
|---|---|---|
| 1 | the PES at every grid point with Z \< Z_asymptotic, eV → hartree | `computeThePES` |
| 2 | **the morph** (with `PESMorphing`) | `MorphPotential`, called at line 720 |
| 3 | switching to the gas phase (`UseSwitching`) | `switchPotentialToGasPhase`, line 727 |
| — | (the Fortran writes its `.pes` cache here) | `WritePesToFile`, line 393 |
| 4 | the limits `VMin`, `VMax` | `ImposeLimitOnPotential`, lines 421–422 |
| 5 | A = −V·dt, in the backend | `premultiplyWithTimestep` |

What follows from that order:

- **Only the interaction region.** Beyond Z_asymptotic the program uses the free molecule's V_asy(r), which is never
  morphed: the gas-phase states, the analysis channels and their energies are those of the unmorphed PES. A window that
  has not decayed by Z_asymptotic makes V step there.
- **Switching fades the change.** With `UseSwitching` the morphed V is blended into the gas phase between
  `ZminSwitch` and `ZmaxSwitch`: the change fades with it and is gone above `ZmaxSwitch`.
- **The limits clip the morphed V**, not the PES.
- **The GPU** propagates the same V: it is computed on the host and copied, so the morph has no GPU code.
- **The 2D cut** (`write2DPES`) evaluates the PES directly, in both codes: it is never morphed.

## The two modes

**When to use which.**

- `Corrected`: for a new study. The run without terms is then the plain PES, and the difference between two runs is
  the effect of the terms alone. To shift one coefficient by eps·W where an index is zero, divide `eps` by 2 per zero
  index.
- `Fortran` (the default): to reproduce or extend a study made with the Fortran program, or to compare with Fortran
  results. It is the default because the port reproduces the Fortran unless a deviation is decided; the side effects
  below are a reported Fortran bug, [physics Q3](fortran_bugs/physics_q3_morphing.md), kept until upstream fixes it.

| | `Fortran` (default) | `Corrected` |
|---|---|---|
| V where no term acts | the quadrature projection of the orientational part onto J ≤ JMax, at every (Z, r): all of V goes through the expansion and back | unchanged, bitwise: only the change of the chosen coefficients is transformed back and added |
| a coefficient hit k times, a = cons·W, b = s·eps·W | c(1 + a)^k + b·[(1 + a)^k − 1]/a, which is c + k·b for `cons` 0 | c(1 + a) + k·b |

**What the `Fortran` mode does wrong** (physics Q3; the numbers are the Fortran's own, on `cu111_dailight_small` with
JMax = MJMax = 4, from the demonstration runs of [physics_q3_morphing.md](fortran_bugs/physics_q3_morphing.md)):

- **(a) V changes where nothing is morphed.** A term that changes nothing still changes 13 439 996 of the
  13 440 000 values of V. At r = 1.1–1.7 bohr: up to 0.08 meV for Z ≥ 6 bohr, 41 meV for Z ≥ 3 bohr (the barrier
  region) and 292 meV for Z ≥ 2 bohr. Near the repulsive wall the projection spreads its large values over all
  orientations. The result also depends on JMax where no term acts: a convergence test in JMax changes the
  "unmorphed" part of V.
- **(b) `cons` compounds at zero indices.** The k updates of one coefficient are applied one after the other, so the
  factor is (1 + cons·W)^k. The demonstration's isotropic term (`cons` = 0.05, widths 0.5 and 0.2 bohr: peak
  W = 1.5915 bohr⁻²) scales the isotropic part of V at the window centre by (1 + 0.05·1.5915)^8 = 1.845145 instead
  of 1.0796.

## Input

The keys, their defaults and checks are listed in [input_schema.md](input_schema.md#pes-morphing-keys).
`PESMorphing` is a non-empty list of terms, each an object with exactly the ten fields; `PESMorphingMode` is
`"Fortran"` (the default) or `"Corrected"`. Without `PESMorphing`, V is not morphed. The same terms as a Fortran
`pesmorphparameters.dat` (the number of terms, then one term per line; `tools/fortran_reference/morph_file.py` writes
it from an input.json):

```text
2
0 0 0 0 3.5 0.6 1.4 0.25 0.05 0.0
1 0 2 0 3.0 0.5 1.5 0.3 0.0 0.002
```

| Field | Unit | Meaning | Allowed |
|---|---|---|---|
| `n`, `m` | — | reciprocal-lattice indices along a₁ and a₂ | 0 ≤ n ≤ nX/2 − 1, 0 ≤ m ≤ nY/2 − 1 (−n and −m must be FFT frequencies too) |
| `J`, `mJ` | — | the spherical harmonic | 0 ≤ J ≤ JMax, 0 ≤ mJ ≤ J |
| `maxZ`, `maxR` | bohr | centre of the window in Z and r | any |
| `wdthZ`, `wdthR` | bohr | its widths (standard deviations) | > 0 |
| `cons` | bohr² | the coefficient is multiplied by 1 + cons·W | any (a warning below −1) |
| `eps` | hartree·bohr² | eps·W is added to the coefficient | any (a warning below −1) |

**Errors** (exit code 2; messages name the term, counted from 1; tests `Checks/MorphingViolation.IsRejected/*`):

- the Fortran's checks, in its order: `MJMax` = `JMax` (an absent or negative `MJMax` counts as JMax, an explicit 0
  does not), then the ranges of the table;
- an empty `PESMorphing` list, a term with a missing, unknown or repeated field, and `PESMorphingMode` without
  `PESMorphing`.

**Warnings** (printed with the input; `Input.PesMorphingWarnings`), the Fortran's:

- `cons` \< −1 or `eps` \< −1: fixed thresholds in the fields' units. A coefficient changes sign where cons·W \< −1,
  and the peak W = 1/(2π·wdthZ·wdthR) can exceed 1 (the report prints it), so `cons` above −1 can still do that.
- an odd J with a homonuclear molecule ([Limits](#limits)).

**Added in the C++:** the widths must be positive; `UseSymmetry` is refused ([Limits](#limits)); a
`pesmorphparameters.dat` in the working directory is ignored with a warning
(`Input.PesMorphingFortranFileIsReportedAsIgnored`). Their reasons: [morph D1, D2, D4](#differences-from-the-fortran).

**Restarts and analysis-only runs.** With morphing on, the native checkpoint and BK files record the mode and every
field of every term. A restart or an `onlyAnalysis` run whose input has other terms, another mode, or morphing on in
only one of input and file is refused with a message that says which (exit code 4; tests `MorphingIdentity.*`). An
`onlyAnalysis` run computes no 6D potential: there the keys only identify the BK file it reads.

## Output

- **Input section.** A line "PES morphing" with the number of terms and the mode, and the warnings of the terms
  (`src/report/sections.cpp`).
- **Set-up report.** After "6D potential computed", the block `PES MORPHING (PESMorphing)` of the
  [Quick start](#quick-start): the mode, the number of terms, the largest change of V (eV) with its (Z, r) point, and
  the terms with their peak W (`print_pes_morphing`, `src/report/potential_report.cpp`). In the `Fortran` mode the
  largest change includes the projection.
- **MEMORY ESTIMATE.** An item "PES morphing work arrays" ([Cost and memory](#cost-and-memory)).
- **Files.** With morphing on, `analysis.json` records the mode and the terms under `morphing`, `run_info.json` under
  `potential.morphing` and the manifest of `potential/` (`writePotential`) under `limits.morphing`; files of runs
  without morphing are unchanged ([output_files.md](output_files.md); `RunInfo.PesMorphingIsRecordedOnlyWhenOn`).
- **Seeing the change.** `writePotential` writes V as the propagation uses it (morph, switching and limits included),
  with `PlotSites` at chosen sites; two potential-only runs, with and without the terms, show ΔV on the grid. The
  plot tool draws the maps ([tools/plots/README.md](../tools/plots/README.md)).

## Limits

- **MJMax = JMax:** the expansion uses the run's φ grid, and the basis |mJ| ≤ JMax needs that of MJMax = JMax (as in
  the Fortran).
- **No `UseSymmetry`:** the expansion needs V at every (x, y) point. A term is also in general not symmetric under the
  surface's point group: on a 60° cell u → −u alone is no symmetry operation. The morphed V then lacks the symmetry of
  the PES.
- **Cosines only.** An `eps` term adds P̄_J^mJ(cos θ)·cos(mJ φ)·cos(2πnu)·cos(2πmv): never sin(mJ φ) or sin(2πnu).
  It is unchanged under (u, v) → (−u, −v), so it changes two sites related by that inversion about the grid origin
  equally. On a (111) cell with the origin at a top site those are the fcc and hcp hollows (inferred from the
  geometry; which site the origin is depends on the PES). A `cons` term scales whatever V has at its eight
  coefficients, sines included.
- **Only Z \< Z_asymptotic** is morphed; V_asy and the asymptotic channels are those of the PES.
- **Odd J with a homonuclear molecule** (a warning): a homonuclear run stores θ ≤ π/2 only and takes
  V(π − θ, φ + π) = V(θ, φ) for the rest. It therefore sees the term on θ ≤ π/2 and the term's mirror image for
  θ > π/2: not Y_J^mJ but a function with a kink at θ = π/2.
- **n and m are bounded by the grid:** finer corrugation needs a finer (x, y) grid.

## Cost and memory

Per (Z, r) point of the interaction region the morph transforms V to its coefficients and back once: nX·nY angular
transforms (θ quadrature, φ FFT) each way, and FFTs in x and y over the (JMax + 1)² coefficients. The `Corrected` mode
transforms back the change instead of V, at the same cost. It runs once, at set-up, in parallel over groups of (Z, r)
points; the result does not depend on the number of threads. On `cu111_dailight_morph_small` (13.4 million values of
V, 8 threads) the 6D potential took 1.46–1.51 s with the five terms, in either mode, and 1.36–1.48 s without them (two
potential-only runs each, 2026-11-30): there the morph costs less than the run-to-run spread of the Dai–Light PES
evaluation. Not measured on a production grid.

Each thread holds the work arrays of one (Z, r) point (`PotentialMorphing::work_bytes_per_thread`):

```math
\text{bytes per thread} = 16\,\bigl[(n_\varphi + 1)(J_\mathrm{max} + 1) + c_\mathrm{mode}\,(J_\mathrm{max} + 1)^2\bigr]\,n_X n_Y
  \;+\; 8\,n_\theta\,n_\varphi\,n_X n_Y,
\qquad c_\mathrm{mode} = \begin{cases}1 & \text{Fortran}\\ 2 & \text{Corrected}\end{cases}
```

with n_θ the run's θ points (about half the full grid for a homonuclear molecule): several times the V of one (Z, r)
point. In `cu111_dailight_morph_small` (nX = nY = 8, JMax 4, nφ 10, n_θ 3) that is 95 KiB per thread against 15 KiB of
V per (Z, r) point; its MEMORY ESTIMATE lists 760.0 KiB for 8 threads. The arrays exist at set-up only and are freed
before the propagation. The Fortran allocates the same arrays per thread (`vdvr_red`, `vfbr_red`).

## For developers

**Where the numbers come from.** Physics Q3: the Fortran demonstration runs of
[physics_q3_morphing.md](fortran_bugs/physics_q3_morphing.md) (r1727). [gate]: the gate-1b measurement of
[validation.md](validation.md) (2026-11-30). A test name: the value that test asserts. Report, timing and memory
numbers: potential-only runs of `cu111_dailight_morph_small` (its input.json plus `"Potential": true`, 8 threads,
2026-11-30). The other numbers follow from the formulas above.

### Validation

**Reference cases** (Fortran r1727, the reference install of [validation.md](validation.md#reference-data); the
reference scripts write the Fortran's `pesmorphparameters.dat` from the case's input.json with
`tools/fortran_reference/morph_file.py`). All four use the `Fortran` mode, the only one the Fortran has.

| Case | What it covers | Gates |
|---|---|---|
| `cu111_dailight_morph_small` | `cu111_dailight_small` (JMax 4) with five terms: zero indices with `cons`, odd mJ, odd J, n and m up to 2 | 1, 2 |
| `cu111_dailight_morph_oblique` | `cu111_dailight_oblique` (JMax 3) with five terms: the homonuclear grid of odd JMax, where θ = π/2 is not a node and every stored θ is mirrored | 1, 2 |
| `cu111_dailight_morph_hetero` | the five terms with `HomoNuc` false and HD masses (the Fortran refuses equal masses for a heteronuclear molecule, `InputNew.f90 ValidateInput`): the full θ grid, nothing mirrored | 1, 2 |
| `cu111_dailight_morph_short` | 1000 steps on the morphed PES of `cu111_dailight_morph_small` | 3, 4 on the CPU and the GPU (`RegressionPropagation.Gate3DaiLightMorphShort`, `CudaRegressionPropagation.Gate3DaiLightMorphShort`); margins in [validation.md](validation.md) |

**The gate-1b tolerance.** In the `Fortran` mode every value of V at a (Z, r) point is re-expanded from all values of
that point. The rounding of the largest |V| there, the repulsive wall (of order 1e4 hartree: 1.7e4 in the Fortran
subsample of `cu111_dailight_small`, `pes_reference.txt`, every k-th value of its `.pes` file chosen by
`tools/fortran_reference/extract_pes.py`), therefore reaches every value of the point, also those near zero. Both codes
do this, their wall values differ in the last bits (the C++ grid points are plain double, the Fortran's
quad-rounded: the quad-precision entry of [fortran_deviations.md](fortran_deviations.md)), and the morph spreads that
difference. The morph cases therefore allow, at each value,

```math
|V_\mathrm{C{+}{+}} - V_\mathrm{Fortran}| \;\le\; \max\Bigl(10^{-13}\,\max(|V|, 1\ \mathrm{eV}),\; 64\,\varepsilon\,\max_{(Z,r)\ \mathrm{point}} |V|\Bigr),
```

with ε = 2.2e-16 and the second maximum over the C++ values of the whole (Z, r) point (`block_scaled_floors`,
`tests/pes_gate.hpp`). The worst value of the three cases, with oneMKL or FFTW, reaches 26.5 of the 64 [gate];
the per-case table is in [validation.md](validation.md).

**Negative tests** (`RegressionPesMorphNegative`, `tests/test_regression_pes.cpp`, a ctest of its own so that a moved
count cannot hide the gates of the other cases): realistic mistakes fail the gate of
`cu111_dailight_morph_small` far above the tolerance: morphing off (all 46 861 compared values fail, the largest
scaled difference |ΔV|/max(|V|, 1 eV) 1.83: the `Fortran` mode changes every value), the `Corrected` mode instead of
the `Fortran` mode (46 861 values, 1.83) and n and m swapped (6452 values, 0.075). The counts are pinned (2026-11-30).

**Unit tests** (`tests/test_potential_morphing.cpp`, `ctest -R PotentialMorphing`):

| Test | What it shows |
|---|---|
| `CorrectedZeroTermLeavesThePotentialBitwise` | `Corrected`: a term that changes nothing leaves V bitwise unchanged |
| `FortranZeroTermProjectsThePotential` | `Fortran`: the same term changes V by more than 1 hartree at the wall (physics Q3 (a)) |
| `IsotropicConsOnceCorrectedEightTimesFortran` | the isotropic `cons` term on the hard wall: V·(1 + cons·W) `Corrected`, V·(1 + cons·W)^8 `Fortran`, within 1e-13 of max(\|V\|, 1 hartree) (physics Q3 (b)) |
| `IsotropicConsAndEpsTogether` | the isotropic term with `cons` and `eps` on the hard wall: c(1 + a) + 8b `Corrected`, c(1 + a)^8 + b·[(1 + a)^8 − 1]/a `Fortran` |
| `CorrectedEpsTermsMatchTheClosedForm` | ΔV of four `eps` terms (all indices zero; odd mJ; n, m, J, mJ mixed) equals the formula above within 1e-13 of its largest value (plus 4 ulps of V, the rounding of adding it) |
| `CorrectedEqualsFortranMinusProjectionForDistinctTargets` | a `cons` term with n, m, mJ non-zero and even J on the Dai–Light PES (eight distinct coefficients, so both modes apply the same updates): the `Corrected` change equals the `Fortran` result minus that of a zero term within 64 ε of the largest \|V\| of the (Z, r) point (measured 2.7); `cons` reading a wrong coefficient fails it (checked by mutation, 2026-11-30) |
| `ResultDoesNotDependOnTheThreadCount` | 1 and 4 threads give the same V bitwise, in both modes |
| `NonFinitePotentialIsAnError` | a NaN in V stops the morph with the (Z, r) point named (morph D6) |
| `SummaryNamesTheLargestChange` | the report's largest change and its (Z, r) point |

### Differences from the Fortran

Each in [fortran_deviations.md](fortran_deviations.md#pes-morphing-srcpotentialpotential_morphing-key-pesmorphing),
with its tests:

- [morph D1](fortran_deviations.md#morph-d1): input keys instead of the file `pesmorphparameters.dat`, which is ignored
  with a warning.
- [morph D2](fortran_deviations.md#morph-d2): `UseSymmetry` is refused; the Fortran's loops run out of bounds.
- [morph D3](fortran_deviations.md#morph-d3): the `Corrected` mode, an option; the `Fortran` mode is the default.
- [morph D4](fortran_deviations.md#morph-d4): the widths must be positive; the Fortran divides by them.
- [morph D5](fortran_deviations.md#morph-d5): the Fortran's `plot_pes.dat` output is not ported; `writePotential` instead.
- [morph D6](fortran_deviations.md#morph-d6): round-trip errors stop the run naming the lowest failing (Z, r) point.
- [morph D7](fortran_deviations.md#morph-d7): no `.pes` cache, so the C++ always morphs.

The Fortran behaviour that the default mode keeps: [physics Q3](fortran_bugs/physics_q3_morphing.md) (a) and (b).

### Code

| File | Responsibility | Fortran |
|---|---|---|
| [src/potential/potential_morphing.hpp](../src/potential/potential_morphing.hpp), [.cpp](../src/potential/potential_morphing.cpp) | `PotentialMorphing`: the expansion, the updates of both modes, the weights, the work-array size | `Potential.f90 MorphPotential`, `setup_nm_table` |
| [src/potential/potential_grid.cpp](../src/potential/potential_grid.cpp) | `compute_potential_grid`: calls the morph after the PES, before switching and limits | `computeThePES` |
| [src/input/config.hpp](../src/input/config.hpp), [src/input/morphing_input.cpp](../src/input/morphing_input.cpp) | `PesMorphTerm`, `PesMorphMode`, `PesMorphingInput`; the checks, warnings and the JSON block of the output files | the file's fields; the checks of `MorphPotential` |
| [src/report/potential_report.cpp](../src/report/potential_report.cpp) | `print_pes_morphing`: the set-up block | — |
| [src/propagation/memory_estimate.cpp](../src/propagation/memory_estimate.cpp) | the "PES morphing work arrays" item | — |
| [tests/test_potential_morphing.cpp](../tests/test_potential_morphing.cpp) | the unit tests above | — |
| [tests/pes_gate.hpp](../tests/pes_gate.hpp), [tests/test_regression_pes.cpp](../tests/test_regression_pes.cpp) | gate 1b with the block-scaled floor; the morph cases and the negative tests | — |
