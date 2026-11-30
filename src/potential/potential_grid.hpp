#pragma once

#include <optional>
#include <span>
#include <vector>

#include "core/aligned_vector.hpp"
#include "core/array_index.hpp"
#include "grids/angular_grid.hpp"
#include "grids/spatial_grids.hpp"
#include "input/config.hpp"
#include "potential/potential.hpp"
#include "symmetry/grid_symmetry.hpp"

namespace spodvr {

// What the PES morphing changed (docs/pes_morphing.md): the largest |V_morphed - V| over the grid
// (hartree) and the grid indices of the (Z, r) point where it is reached (the first in izr order), and
// the largest imaginary part the back transform left (theta-weighted, hartree; the Fortran's limit 1e-12).
struct MorphSummary {
  double max_change = 0.0;  // hartree
  int iz = 0;
  int ir = 0;
  double max_imaginary = 0.0;
};

// The potential on the DVR grid of the interaction region (Z < zasymp) in hartree, layout
// (itp, irep, izr) with itp = iphi + nphi*itheta, izr = ir + nr*iz (Fortran memory order, first
// index fastest), plus the gas-phase potential V(r). irep runs over the (x, y) representatives of
// the surface symmetry; without symmetry irep = ixy = iy + ny*ix.
// Fortran: Potential.f90 vdvr (before PremultiplyWithTimestep) and GlobalData vasy
struct PotentialGrid {
  Index3D index;                   // extents (ntheta*nphi, n_representatives, nzpot*nr)
  AlignedVector<double> values;    // Fortran: vdvr (first touch in parallel, see AlignedAllocator)
  std::vector<double> asymptotic;  // V(r) at Z = zasymp, theta = pi/2 (hartree). Fortran: vasy
  GridSymmetry symmetry;           // the (x, y) representatives and maps (identity without symmetry)
  std::optional<MorphSummary> morphing;  // set when PESMorphing changed V (potential_morphing.hpp)

  // V at the full-grid point (itp, ixy, izr), through the symmetry maps.
  // Fortran: vdvr(symmetryIndex(...)) in PerformEXPInteractionOp (called by PerformEXPPotentialOp)
  [[nodiscard]] double operator()(std::size_t itp, std::size_t ixy, std::size_t izr) const {
    const int n_phi = symmetry.nphi();
    const int iphi = static_cast<int>(itp) % n_phi;
    const int itheta = static_cast<int>(itp) / n_phi;
    const int ixy_index = static_cast<int>(ixy);
    const int iphi_image = symmetry.phi_index(symmetry.operation_of(ixy_index))[iphi];
    return values[index(iphi_image + n_phi * itheta, symmetry.representative_of(ixy_index), izr)];
  }
};

// Evaluates the PES on the grid (at the (x, y) representatives of the symmetry), applies the
// optional PES morphing (PESMorphing, potential_morphing.hpp), the optional switching to the gas phase
// and the optional minimum/maximum. Parallelised with OpenMP
// over groups of `group_points` consecutive (Z, r) points, with the schedule of the propagation
// loops over the same groups (first touch, core/loop_schedule.hpp; the propagator's groups:
// xy_group_points). Every value is computed independently, so the result does not depend on the
// number of threads.
// Fortran: Potential.f90 setupThePES/computeThePES (up to, not including, the -dt
// premultiplication), MorphPotential, switchPotentialToGasPhase, ImposeLimitOnPotential(Asy),
// setupTheAsymptoticPotential
[[nodiscard]] PotentialGrid compute_potential_grid(const Potential& potential, const Config& config,
                                                   const SpatialGrids& grids, const AngularGrid& angular,
                                                   GridSymmetry symmetry, int group_points = 1);

// The same with the symmetry of the run (make_grid_symmetry); with UseSymmetry the PES is first
// checked (check_potential_symmetry, require_symmetric_potential: throws InputError).
[[nodiscard]] PotentialGrid compute_potential_grid(const Potential& potential, const Config& config,
                                                   const SpatialGrids& grids, const AngularGrid& angular);

// The gas-phase potential V(r) alone (PotentialGrid::asymptotic, hartree), for runs that do not
// need the 6D grid (fine analysis). Fortran: Potential.f90 setupTheAsymptoticPotential
[[nodiscard]] std::vector<double> compute_asymptotic_potential(const Potential& potential, const Config& config,
                                                               const SpatialGrids& grids);

// The minimum of V over the DVR orientations at every (x, y) point of the (Z, r) point izr (hartree), and the
// orientation where it is reached, as itp = iphi + nphi * itheta (the first in itp order); a NaN at any
// orientation gives NaN and that orientation. Reads through operator() (the symmetry maps). minimum and
// orientation hold n_xy values (ixy order). For the plot data (writePotential, report/potential_files.hpp).
void minimum_over_orientations(const PotentialGrid& grid, std::size_t izr, std::span<double> minimum,
                               std::span<int> orientation);

// vdvr = -V * dt, the form used by the propagator. Fortran: Potential.f90 premultiplyWithTimestep
void premultiply_with_time_step(std::span<double> values, double time_step);

}  // namespace spodvr
