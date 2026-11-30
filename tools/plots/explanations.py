"""What each figure shows, how to read it and what good looks like (layer 3), keyed by its PLOTS name: a short
title (the report's heading) and the explanation the report prints under the figure. tests/test_runs_figures.py
checks that every PLOTS entry has both and that every text has an entry."""

from compute.diagnostics import EDGE_LIMIT, FRAME_EDGE_LIMIT
from compute.frame_extras import MAX_ORDERS, NYQUIST_FRACTION
from compute.frames import EDGE_POINTS, MAX_FRAME_SITES
from compute.potential import CONTOUR_LINE_EVERY, CONTOUR_STEP_EV, ENERGY_CAP_EV, FRAME_CONTOUR_STEP_EV, MAX_ELBOW_SITES

TITLES = {
    "verdict": "Verdict",
    "results": "Results against energy",
    "state_to_state": "Final rovibrational states",
    "diffraction": "Diffraction",
    "scattering_angles": "Scattering angles",
    "time_delay": "Time delays",
    "fine_analysis": "On-the-fly and fine analysis",
    "averages": "Norms and mean positions in time",
    "gas_phase": "Gas phase",
    "densities": "The packet in Z and r against time",
    "density_movie": "The packet over (Z, r)",
    "potential_maps": "The potential over the unit cell",
    "elbows": "Elbow plots and the minimax barrier",
    "orientation": "The potential against the orientation",
    "pes_cut": "A 2D cut of the PES (write2DPES)",
    "frame_movie": "The packet over (Z, r) above a site",
    "xy_maps": "The packet over the unit cell",
    "rotational_states": "Rotational states over Z and in time",
    "basis_edges": "The packet at the edges of the basis",
    "norm_budget": "Where the norm went (norm budget)",
    "energy_resolved": "Stationary states at chosen energies",
    "steric": "The distribution of the molecular axis",
    "diffraction_z": "Parallel-momentum orders over Z",
    "vibration_z": "Vibrational levels over Z",
    "rotation_moments": "Alignment and rotational kinetic energy over Z",
    "momentum": "Momentum distributions and the momentum grids' edges",
    "bk": "Balint-Kurti coefficients and convergence in time",
}

FIGURES = {
    "verdict": (
        "The findings about the run's completeness and convergence, worst first, each with its value, limit and "
        "the section of inputs/README.md that explains it. Good: no errors; warnings that you understand."
    ),
    "results": (
        "Top: the reaction probability P_reaction = 1 - P_scattered, on a log axis (left; open points lie inside the "
        "unitarity error, which is minus the most negative P_reaction, and cannot be told from 0) and on a signed "
        "linear axis (right, the unitarity error as a grey band). It counts everything that is not scattered: flux "
        "not yet analysed and probability the basis loses at the surface as well as reaction; the norm_budget "
        "figure says how much of each. Middle left: the packet's energy spectrum |a(E)|^2 (per eV). The S matrix "
        "divides by it; the program analyses only energies inside EMinWP..EMaxWP, where the weight per momentum "
        "stays above exp(-2) = 0.14 of its peak (inputs/README.md section 3), so no result rests on a vanishing "
        "weight. Middle right: the mean final energies of the scattered molecules (left out where P_scattered < "
        "1e-6; the diffraction energy is the final parallel kinetic energy, the line the initial one). Bottom: P(v') "
        "when more than one vibrational level is scattered into."
    ),
    "state_to_state": (
        "Top left: P(v', j') of the most probable final levels against the collision energy. Top right: P(v', j') "
        "at one energy (the middle one, or --energy); the highest j' of the basis is marked JMax. Bottom left: "
        "P(mJ') within each j', with the surface normal as quantisation axis. Bottom right: the alignment A0(2): "
        "-1 for a molecule rotating in a plane that contains the normal (cartwheel), up to (2j' - 1)/(j' + 1) "
        "(dotted; 1 for j' = 2) for one rotating about the normal (helicopter), 0 for no preference. Left out: "
        "energies where P(j') is rounding noise, and a j' above the run's MJMax (its mJ' basis is truncated)."
    ),
    "diffraction": (
        "Left: the analysed diffraction channels at their parallel momentum K (open circles), the probability at "
        "one energy as filled circles of area proportional to P (the strongest labelled (n,m)), summed over v', j' "
        "and mJ'; the arrow is the incident parallel momentum, the dotted line the plane of incidence (at normal "
        "incidence a chosen azimuth, --azimuth). Right: P of each diffraction order, and the fraction of "
        "P_scattered out of the plane, against energy. At an azimuth off the mirror lines only the specular "
        "channel (0,0) lies in the plane. Good: the outermost analysed channels carry no flux (the verdict checks)."
    ),
    "scattering_angles": (
        "Every open final state (v', j', n, m) at one energy, summed over mJ', at its azimuth phi_f (from the first "
        "lattice vector, the x axis of the spot map) and its polar angle theta_f from the surface normal (the "
        "radius), marker area proportional to P. The open circle is the specular direction: the angle of "
        "incidence at this energy (the parallel momentum is fixed, so it changes with the energy)."
    ),
    "time_delay": (
        "Left: the time delay d arg S / dE of the most probable channels, each S referred to the line where the "
        "channel is analysed (the initial state: the specular line), relative to a reflection at Z = 0 (negative: "
        "the molecule turned before reaching Z = 0); shown where the channel carries at least 1e-3 of P_scattered. "
        "A spike where its probability dips (right) is a near-zero of S, not a time. The initial state's delay is "
        "only as good as its specular line: fixed close to Z0, it also counts the incoming packet's slow tail. "
        "Right: their probabilities."
    ),
    "fine_analysis": (
        "Left: P_scattered of the on-the-fly analysis, of the fine analysis on its spectral grid (dots) and "
        "interpolated to the analysis energies (squares). Right: their difference. The fine analysis sums the time "
        "series only up to T_eff (the longest FFT length of whole records, in the notes), samples |S|^2 every pi "
        "hbar / T_eff and interpolates linearly. Where P_scattered still oscillates on the energy scale of the "
        "resolution 2 pi hbar / T_eff (the time sums cut off while flux still passes: the bk figure), the sampling at "
        "half that scale gives a difference that changes sign from point to point; it shrinks with a "
        "longer tEnd. Good: the two agree to well below the effect you study. The analysis energies outside the fine "
        "grid are listed below."
    ),
    "bk": (
        "Left: |c(t)|^2 at the analysis line of the strongest channels: when each channel's flux passes. Right: "
        "how far P_scattered(E) would be from its final value if the time sums stopped at t, "
        "|P(E; t) / P(E; tEnd) - 1|, on a log colour scale. Good: every |c|^2 has fallen to its floor and every "
        "energy is dark (below 1e-3) well before tEnd."
    ),
    "averages": (
        "Left: the norm, 1 - norm (the norm removed since t = 0: by the absorbers and, where the potential couples "
        "rotational states, by the angular transform, which keeps only the rotational basis up to JMax and MJMax) "
        "and the rest norm (the specular wave between the two analysis lines) against time. Right: <Z> and <r>, "
        "averaged over the norm left at that time. Good: the norm drops mainly once the packet reaches the "
        "absorbers (an early slow drop is the initial state's tail in the r absorber: see the gas phase), and the "
        "rest norm goes to zero by tEnd. A thin vertical line marks where a restart segment starts."
    ),
    "gas_phase": (
        "Left: the gas-phase potential V_asy(r) with the levels of the initial j (dashed: not bound on the r grid) "
        "and the r absorber. Right: |psi(r)| of the lowest levels on a log axis. Good: the analysed levels are bound "
        "and |psi| has fallen by many decades at both ends of the r grid; what is left at the outer end is absorbed "
        "from the start, also from the initial state (counted as reaction). The verdict checks both ends."
    ),
    "densities": (
        "Top: the probability per bohr of Z (summed over r) and of r (summed over Z) against time, from densities/ "
        "(writeDensities: the probability per (Z, r) cell, the sums behind averages.dat; the scattering and the "
        "specular wave summed): the packet comes in, turns and leaves. The marks name the wave each absorber acts "
        "on: ZOpt only the scattering wave, ZSpOpt only the specular wave (the initial channel), ROpt both. On the Z "
        "map the specular analysis line starts before ZSpOpt and moves inward behind the incoming packet until it "
        "is fixed; the specular wave is analysed there only once it is fixed. A faint band at the outer end of r "
        "from t = 0 is the initial state's tail that wraps around the periodic r grid into the r absorber, not "
        "dissociation. Bottom: the norm per region (r beyond r_c, where the r absorber starts: dissociating, counted "
        "as reaction; for smaller r the Z bands below zasymp, up to Zana, up to the scattering grid's end and "
        "beyond it), 1 - norm (removed: by the absorbers and by the rotational basis cut at JMax, MJMax, see the "
        "averages) and, in the absorbers' colours, the probability inside each absorber. Good: the norm leaves "
        "through the absorbers, and little reaches r >= r_c before the packet reaches the surface."
    ),
    "density_movie": (
        "rho(Z, r) of the scattering and the specular wave summed (bohr^-2), on one log colour scale for all "
        "frames, with zasymp, Zana, the scattering grid's end, where each absorber begins to absorb (with the wave "
        "it acts on) and the specular analysis line of each frame marked. The PNG beside the GIF is the last frame."
    ),
    "potential_maps": (
        "Over the unit cell (Cartesian coordinates, the first lattice vector along X; each (x, y) grid point's cell "
        "drawn around it, periodically): left, the minimax barrier on V_min(Z, r) of each (x, y) point (see the "
        "elbows; hatched where it has no saddle); middle, V_min at the (Z, r) of the lowest of these barriers (or at "
        "--z, --r); right, V_min at the "
        "same Z and the gas-phase bond length. V_min is the lower envelope of V over the run's DVR nodes at fixed "
        "(x, y): each point has its own orientation, contours kink where the node changes, and no rotational or "
        "zero-point energy is in it. V is the propagation's (switching, the VMin/VMax limits and, with PESMorphing, the "
        "PES morphing included: a note names its mode), relative to min V_asy, the lowest V on the r grid of asymptotic_potential.dat (Z = zasymp, theta = 90 deg); "
        f"hatched: more than {ENERGY_CAP_EV:g} eV above it (not drawn). The sites of PlotSites and the lowest "
        "barrier's point are marked."
    ),
    "elbows": (
        f"Top: V_min(Z, r) at each site of PlotSites (the first {MAX_ELBOW_SITES}; or, without sites, at the (x, y) "
        "point with the lowest barrier), with the minimax barrier: the lowest possible highest point of a path from "
        "the gas-phase side (the lowest point just below zasymp) to the dissociated side (r >= r_c, where the r "
        "absorber starts), marked x, and one path that reaches it (dashed; below the barrier any route will do: it "
        "is not a minimum-energy path). It is the barrier at the run's nodes: the PES's own can be lower when the "
        "best orientation lies between nodes. When the path's highest point is its end at r_c (no saddle before the "
        "dissociated side) or its start (V falls from the gas-phase side: no barrier), the title says so and no x is "
        "drawn. Bottom: V at the orientation of the top barrier's point (its DVR node, the first of equal ones), with "
        "its own pass: a fixed orientation, usually higher than the top one, along which V_min may change "
        "orientation. theta is measured from the surface "
        "normal (90 deg: parallel), phi from the first lattice vector. A barrier equal to VMax is the clamp. Filled "
        f"contours every {CONTOUR_STEP_EV:g} eV, lines every {CONTOUR_LINE_EVERY * CONTOUR_STEP_EV:g} eV; hatched: "
        f"more than {ENERGY_CAP_EV:g} eV above the gas-phase minimum."
    ),
    "orientation": (
        "V at every DVR node (theta from the surface normal, phi from the first lattice vector) at the barrier "
        "point of the site with the lowest barrier: the orientation dependence the propagation sees there; the dots "
        "are the nodes, the only orientations the run has, each drawn as the cell around it. A homonuclear molecule "
        "has theta <= 90 deg only, and at theta = 90 deg phi and phi + 180 deg are the same orientation. Hatched: "
        f"more than {ENERGY_CAP_EV:g} eV above the gas-phase minimum."
    ),
    "pes_cut": (
        "V(Z, r) of the PES itself at the one x, y (along the lattice vectors), theta (from the surface normal) and "
        "phi (from the first lattice vector) of a write2DPES run, on the r grid and the whole scattering Z grid: "
        "no switching to the gas phase and no VMin/VMax, unlike the run's potential (potential/), and at any "
        "orientation, not only the DVR nodes. The minimax barrier and a path to it as in the elbows, from the "
        "lowest point of the last Z row (the gas phase far out) to r >= r_c: the barrier at this fixed position "
        "and orientation. Relative to min V_asy of the run (asymptotic_potential.dat: V at zasymp, which with "
        "UseSwitching is ZmaxSwitch); the raw PES far out need not reach it, which offsets every height and can "
        f"turn a small barrier into none. Filled contours every {CONTOUR_STEP_EV:g} eV, hatched: more than "
        f"{ENERGY_CAP_EV:g} eV above it."
    ),
    "frame_movie": (
        f"A movie per site of PlotSites (the first {MAX_FRAME_SITES}; without sites, the cell's origin): rho(Z, r) at "
        "that (x, y) grid point (bohr^-4) of the whole wave packet psi_full = psi_scat + s2s chi (chi: the incoming "
        "and specularly reflected initial channel) summed over the rotational states, from frames/ (dtFrames), on one "
        f"log colour scale for all frames. With potential/ (writePotential), V_min's contours at that point every "
        f"{FRAME_CONTOUR_STEP_EV:g} eV relative to min V_asy (the 0 eV line labelled; they end at zasymp, marked): "
        "where the packet goes against the potential it meets. The still image is the frame when most of the packet "
        "is below zasymp. It shows the scattering grid only (Z up to its end); the specular wave beyond it is in the "
        "densities movie."
    ),
    "xy_maps": (
        "The probability over the unit cell per area (bohr^-2; the first lattice vector along X): left, below zasymp "
        "at the frame when most of the packet is there (where it meets the surface); right, below zasymp and inside "
        "the r absorber (r >= r_c = ROptStart) at the frame when the most probability is there, with that "
        "probability in the title: where over the cell the molecule stretches into the absorber. It is a density at "
        "that time, not a reaction probability (the absorber removes the flux it receives; the S matrix gives "
        "P_reaction). Values below 1e-08 of the left map's largest (the colour maps' floor) are not drawn."
    ),
    "rotational_states": (
        "Left: the probability of each rotational state (J, mJ) of the basis over Z (per Z grid point) at the frame "
        "when most of the packet is below zasymp, the states sorted by J, then mJ; right: the probability of each J "
        "on the grids against time (summed over mJ and Z, chi beyond the scattering grid included in the initial J; "
        "what the absorbers took is gone). Below zasymp J is a label of the basis states in which the packet is "
        "expanded; only beyond zasymp are these the rotational-state probabilities of the free molecule."
    ),
    "basis_edges": (
        "Does the basis hold the wave? Against time, relative to the initial norm. Left, the edges of the rotational "
        "basis: the top J and, when it is below the top J, the top |mJ|. Populated while the molecule is at the "
        "surface, where J only labels the basis states, they are normal (the verdict notes them as information); "
        f"whether the basis is large enough is decided by the S matrix's edge check (more than {EDGE_LIMIT:g} of "
        f"P_scattered in the top j'). Right, the grid edges: how much the first and last {EDGE_POINTS} r points (both "
        f"grids) and the first {EDGE_POINTS} Z points gain above their share in the first frame (the initial state's "
        "own tail there). A packet that reaches an edge leaves through one end of the grid and comes back at the "
        f"other (the FFT wraps it around); the verdict warns above {FRAME_EDGE_LIMIT:g} (heuristic), and the title "
        "answers as the verdict does."
    ),
    "energy_resolved": (
        "The stationary scattering state at each energy of EnergyResolvedEnergies (up to three rows), from the run's "
        "time sums of the wave packet (energy_resolved/): psi_E = (sum over t of psi(t) exp(i E_tot t) dt, the "
        "specular wave added back in the initial channel) times (alpha / 2 pi)^(1/4) / M * k0 / sqrt(weight), the S "
        "matrix's prefactor and the packet's weight at the energy, so that the incident wave alone has A rho_E = "
        "|phi_v(r)|^2 (A the unit cell's area): integrated over r it is 1. Left: A rho_E(Z, r) above the first site; "
        "right: its r integral against Z at each site. Between the dashed lines (above the low-Z absorbers, below the "
        "Z absorbers and the starting packet's Z0 - 6 sigma_Z, below the r absorber) psi_E is the stationary state; "
        "elsewhere it is not drawn. Beyond zasymp the incident and the reflected waves interfere: with a reflection "
        "amplitude R the profile oscillates between (1 - |R|)^2 and (1 + |R|)^2 (period pi / k0, beats with the other "
        "channels); only near the turning points can it rise above (1 + |R|)^2, where the molecules slow down. The "
        "title gives how much the profiles changed after the partial sums' time (0.8 tEnd): where that is large, a "
        "longer tEnd changes the result. A density, not a reaction probability."
    ),
    "norm_budget": (
        "Left: against time, the norm on the grids, the norm that left them since the start, and what each absorber "
        "took (summed over the analysis windows; each absorber in its grid's colour, ROpt in the r colour, one entry "
        "per grid). A window's loss is the program's estimate per cell, exact for a constant inflow during the window. "
        "Right: the residual, the norm that left the grids minus the absorbers' losses, against its error estimate "
        "(gamma^2 / 6 of each cell's inflow, gamma the absorbers' exponent over the window: the leading distance of "
        "the loss from the mean of its two one-sided estimates; it falls with dtAna squared). Beyond the band the residual "
        "holds the time stepping's own error (the absorbers act once per time step: second order in dtStep, 4e-7 of "
        "the norm on the hard-wall test grid by t = 6000 a.u.); the verdict and the title allow 1e-4 of the initial "
        "norm beyond the band. A larger residual is probability that left another way: in a coupled system the angular "
        "transform at the surface keeps only the rotational basis's part of the wave packet at every time step (the "
        "Fortran's method too); the small Dai-Light test grids lose about 4e-3 of the norm there, less with a smaller "
        "dtStep. That probability counts as reaction in P_reaction = 1 - P_scattered."
    ),
    "steric": (
        "The distribution of the molecular axis at one Z point, per steradian at the DVR nodes (x: phi from the first "
        "lattice vector, y: theta from the surface normal; one square per node, coloured by its value: the run knows "
        "the distribution at the nodes only), normalised to 1 over the sphere at that Z, so that an isotropic distribution is 1 / 4 pi everywhere. Left: when most of the packet is below "
        "zasymp, at its densest Z point below zasymp; right: the last frame, at its densest Z point. For a homonuclear "
        "molecule (an alignment, not an orientation) the nodes cover theta <= 90 degrees and the other hemisphere is "
        "the mirror. Brighter at theta = 0: molecules standing up; at 90 degrees: lying flat."
    ),
    "diffraction_z": (
        f"The probability per parallel-momentum order (n, m) against Z (the {MAX_ORDERS} largest over both panels, the "
        "same orders in both, the rest summed): psi_full transformed over (x, y) after removing the incident parallel "
        "momentum, as the analysis does. Left: when most of the packet is below zasymp; right: the last frame. Above "
        "zasymp, where the surface no longer acts, an order with probability that moves out is a diffraction channel "
        "(whether it is open depends on the vibrational and rotational state, summed here; (0, 0) also holds the "
        "incoming packet); below zasymp the orders only describe how the packet is spread over the cell."
    ),
    "vibration_z": (
        "The probability per vibrational level against Z: the projection of psi_full on the gas-phase levels "
        "phi_vJ(r) of each J, summed over J, for the analysed v, the other levels below V_asy at the last r point and "
        "those above it (a discretised continuum; the r absorber, which removes levels reaching into it, is ignored in "
        "this split). Left: when most of the packet is below zasymp; right: the last frame. Near the surface the "
        "levels only describe the packet's r motion (stretched or reacting); above zasymp they are the vibrational "
        "states. The split operator itself moves about 1e-8 out of v = 0 on the test grids, with no coupling at all: "
        "a floor on a log axis, not excitation."
    ),
    "rotation_moments": (
        "Left: <P2(cos theta)> against Z, theta from the surface normal: +1 for molecules standing up, -1/2 lying "
        "flat, 0 for an isotropic distribution, from the exact matrix elements of P2 in the rotational basis. Right: "
        "the rotational kinetic energy <J(J+1) / (2 mu r^2)> = <L^2 / (2 mu r^2)> at every Z; it is not the rotational "
        "energy E_vJ - E_v0 of the gas phase (lower by the centrifugal stretch: about 0.5 % at J = 2, 7 % at J = 10) "
        "and falls when r stretches at fixed J. Each in the first frame, when most of the packet is below zasymp, and "
        "in the last frame; not drawn where the probability at that Z is negligible."
    ),
    "momentum": (
        "Left and middle: the probability per momentum point of psi_full in r and of the specular wave (the incident "
        "channel: (0, 0), the initial J and mJ, every v) in Z, in the first frame, at the surface and in the last "
        "frame. Right: against time, the probability the run brings to the edges of the momentum grids above the "
        f"first frame's, |k| above {NYQUIST_FRACTION:g} of the grid's largest momentum (dashed in the left panels), "
        f"and, with the diffraction extra, the orders with |n| or |m| at or above {NYQUIST_FRACTION:g} of the largest. "
        "The grid cannot hold larger momenta: the FFT folds them over to the other side. Not checked: the normal "
        "momentum of the other channels (rotational de-excitation, diffraction to a smaller parallel momentum). The "
        f"verdict warns above {FRAME_EDGE_LIMIT:g} of the initial norm (heuristic); good is far below it."
    ),
}

# The viewer (viewer.py): what each panel and control shows, for its help box and its Explain button. The keys of
# CONTROLS are the names viewer.py gives the sliders and the buttons (FrameViewer.help_for looks them up by name; a
# button's label can differ, e.g. "Scale: per frame").
PANELS = {
    "cell_map": (
        "The probability per area over the unit cell (bohr^-2; x along the first lattice vector, the cell drawn "
        "skewed as it is, each grid point's cell around it, the edge cells repeated periodically), summed over the Z "
        "and r points of the window the two range sliders set, at the time of the time slider; the title gives the "
        "window and the probability P in it. The sites of PlotSites and the picked point are marked; click a cell to "
        "pick its grid point. The colour scale is this frame's (Scale: per frame) or one over all frames of the "
        "window (Scale: all frames, to compare times); a window holding less than 1e-8 of the first frame's "
        "probability on the scattering grid is left empty. The map is a density at that time, not a reaction "
        "probability."
    ),
    "point_density": (
        "rho(Z, r) above the picked (x, y) grid point (bohr^-4: probability per Z r x y cell over its volume, summed "
        "over the rotational states; the whole wave packet, the specular wave added back in its channel), on one log "
        "colour scale over every frame (white: below 1e-8 of the largest), with V_min's contours (V minimised over "
        "the DVR orientations at that point, relative to the gas-phase minimum; potential/; they end at zasymp), "
        "zasymp, Zana, the end of the scattering grid and where each absorber starts."
    ),
    "time_trace": (
        "The probability in the (Z, r) window of the sliders above the picked grid point against time (solid), and "
        "the window's probability over the whole cell divided by the number of grid points (dashed): where the solid "
        "line runs above the dashed one, the packet gathers above this point; the vertical line is the frame shown. "
        "Both are probabilities per grid point, summed over the rotational states; the scale turns log when they "
        "span more than three decades."
    ),
}
CONTROLS = {
    "time": "The time shown (frames/ holds a record every dtFrames); drag it, or press Play.",
    "z_window": (
        "The Z range (bohr, on the scattering grid's points, both ends included) summed in the cell map; it opens on "
        "the points below zasymp, where the surface acts."
    ),
    "r_window": "The r range (bohr, both ends included) summed in the cell map; r beyond ROptStart is the dissociating "
    "side.",
    "Play": "Steps through the frames, about three a second, from the shown one on (after the last, the first "
    "again); press again to pause.",
    "Explain": "Lays each panel's explanation over it; press again to hide them. The key s saves the window as a PNG.",
    "Scale": "The cell map's colour scale: this frame's maximum, or the maximum over all frames of the window (then "
    "the colours compare across time).",
    "Map": "The cell map's colour scale linear from zero, or log over eight decades below its top (the faint parts "
    "of the packet show).",
    "V_min": "Lays V_min(x, y) over the cell map as labelled contours (potential/): the lowest potential over the "
    "run's orientations at each grid point, at the (Z, r) of the window that holds the most probability in the frame "
    "shown, so the contours follow the packet; in meV above its lowest value over the cell (the title gives that "
    "value, relative to the gas-phase minimum: vs min V_asy), so they show the corrugation the packet meets. Above zasymp the "
    "potential no longer depends on (x, y): no contours.",
}
