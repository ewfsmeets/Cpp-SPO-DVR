// PES morphing: chosen expansion coefficients of V (spherical harmonics x plane waves) scaled and shifted
// with Gaussian weights in Z and r, in the Fortran's way or in the corrected way (morph D3).
// Fortran: Potential.f90 MorphPotential, setup_nm_table, FFTAlongX_pot, FFTAlongY_pot
#include "potential/potential_morphing.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <exception>
#include <format>
#include <stdexcept>
#include <string>
#include <utility>

#include "core/constants.hpp"
#include "core/error.hpp"

namespace spodvr {

namespace {

// The Fortran's limit on the imaginary part of the morphed, theta-weighted V (hartree, absolute).
constexpr double max_imaginary_part = 1e-12;

// FFT slot of quantum number q on an n-point grid: q >= 0 at q, q < 0 at n + q (as fft_slot of
// analysis/analysis_basis.cpp). Fortran: setup_nm_table (ReverseN, ReverseM)
int fft_slot(int q, int n_points) { return q >= 0 ? q : n_points + q; }

// The FBR index of (J, mJ) in the basis order (mJ blocks, J ascending inside).
int basis_index(const RotationalBasis& basis, int j, int mj) { return basis.mj_block(mj).first + j - std::abs(mj); }

// The eight updates of one term in the Fortran's order: (+mJ, -mJ) for (n, m), (n, -m), (-n, m), (-n, -m).
// Fortran: Potential.f90 MorphPotential (the "Playing with the potential" block)
std::vector<std::array<int, 3>> eight_updates(const PesMorphTerm& t) {
  std::vector<std::array<int, 3>> updates;  // (mJ, n, m)
  for (const auto& [n, m] : {std::pair{t.n, t.m}, {t.n, -t.m}, {-t.n, t.m}, {-t.n, -t.m}}) {
    updates.push_back({t.mj, n, m});
    updates.push_back({-t.mj, n, m});
  }
  return updates;
}

}  // namespace

PotentialMorphing::Weights PotentialMorphing::weights(const PesMorphTerm& term, double z, double r) {
  // Fortran: RWeight = 1/(wdthR*sqrt(2pi)) * exp(-0.5*(r - maxR)**2/wdthR**2), ZWeight likewise
  // (the unary minus applies to the quotient; negating is exact, so the order does not matter).
  const double dr = r - term.r_centre;
  const double dz = z - term.z_centre;
  const double r_weight = 1.0 / (term.r_width * std::sqrt(Constants::two_pi)) *
                          std::exp(-(0.5 * (dr * dr)) / (term.r_width * term.r_width));
  const double z_weight = 1.0 / (term.z_width * std::sqrt(Constants::two_pi)) *
                          std::exp(-(0.5 * (dz * dz)) / (term.z_width * term.z_width));
  return {r_weight, z_weight};
}

PotentialMorphing::PotentialMorphing(const Config& config, const SpatialGrids& grids, const AngularGrid& run_angular,
                                     const Fft& fft)
    : mode_(config.input.morphing.mode),
      terms_(config.input.morphing.terms),
      nx_(grids.x.size()),
      ny_(grids.y.size()),
      nr_(grids.r.size()),
      homonuclear_(run_angular.homonuclear()),
      run_n_theta_(run_angular.n_theta()),
      // Fortran: InitAngularGrid(Pot_TheAngularGrid, .FALSE., ..., nPhis, dPhi, JMax, 0, 0): the full theta
      // grid with the run's phi grid. With MJMax = JMax the same phi multiple gives the run's nphi.
      full_grid_(run_angular.j_max(), run_angular.j_max(), false, 0, 0, config.derived.phi_points_multiple),
      basis_(full_grid_, 0, 0),
      transform_(full_grid_, basis_, fft, nx_ * ny_) {
  if (full_grid_.n_phi() != run_angular.n_phi())
    throw InputError("PESMorphing", "the expansion needs the phi grid of MJMax = JMax (" +
                                        std::to_string(full_grid_.n_phi()) + " points), the run has " +
                                        std::to_string(run_angular.n_phi()));

  for (int iz = 0; iz < grids.nz_potential; ++iz) z_points_.push_back(grids.z_scattering[iz]);
  for (int ir = 0; ir < nr_; ++ir) r_points_.push_back(grids.r[ir]);

  // Fortran: Weight = SQRT(Constants_2PI*TheWeights(itheta)/nPhis) of Pot_TheAngularGrid
  const double n_phi = full_grid_.n_phi();
  for (double w : full_grid_.theta_weights()) to_dvr_weight_.push_back(std::sqrt(Constants::two_pi * w / n_phi));
  for (int t = 0; t < run_n_theta_; ++t) from_dvr_weight_.push_back(1.0 / to_dvr_weight_[t]);

  // x: the array as (nrot * ny, nx), one transform per (irot, iy); y: per ix the array as (nrot, ny).
  // To coefficients the Fortran uses the inverse of its "backward" FFT: sign +, scale 1/(1 * n).
  const int n_rot = basis_.size();
  const FftLayout along_x{nx_, n_rot * ny_, n_rot * ny_, 1};
  const FftLayout along_y{ny_, n_rot, n_rot, 1};
  x_to_coefficients_ = fft.plan_complex(along_x, FftSign::Plus, 1.0 / (1.0 * nx_));
  y_to_coefficients_ = fft.plan_complex(along_y, FftSign::Plus, 1.0 / (1.0 * ny_));
  x_to_grid_ = fft.plan_complex(along_x, FftSign::Minus, 1.0);
  y_to_grid_ = fft.plan_complex(along_y, FftSign::Minus, 1.0);

  for (const PesMorphTerm& term : terms_) {
    std::vector<Target> targets;
    for (const auto& [mj, n, m] : eight_updates(term)) {
      const Target update{basis_index(basis_, term.j, mj), fft_slot(m, ny_) + ny_ * fft_slot(n, nx_),
                          mj < 0 && term.mj % 2 != 0 ? -1.0 : 1.0, 1};
      if (mode_ == PesMorphMode::fortran) {
        targets.push_back(update);
        continue;
      }
      // Corrected: each distinct coefficient once, with the number of updates that hit it (morph D3).
      auto same = std::find_if(targets.begin(), targets.end(),
                               [&](const Target& t) { return t.irot == update.irot && t.ixy == update.ixy; });
      if (same == targets.end())
        targets.push_back(update);
      else
        same->count += 1;
    }
    targets_.push_back(targets);
  }
}

// DVR (full theta grid) -> FBR in (theta, phi), then FFT in x and in y (per ix).
// Fortran: DVRToFBRGenComplexTransform, FFTAlongX_pot(ForwardFFTx), FFTAlongY_pot(ForwardFFTy)
void PotentialMorphing::to_coefficients(std::span<std::complex<double>> dvr,
                                        std::span<std::complex<double>> fbr) const {
  transform_.dvr_to_fbr(dvr, fbr);
  x_to_coefficients_->execute(fbr);
  const std::size_t plane = std::size_t(basis_.size()) * ny_;
  for (int ix = 0; ix < nx_; ++ix) y_to_coefficients_->execute(fbr.subspan(plane * ix, plane));
}

// The inverse: FFT in y (per ix), in x, then FBR -> DVR.
// Fortran: FFTAlongY_pot(BackwardFFTy), FFTAlongX_pot(BackwardFFTx), FBRToDVRGenComplexTransform
void PotentialMorphing::to_grid(std::span<std::complex<double>> fbr, std::span<std::complex<double>> dvr) const {
  const std::size_t plane = std::size_t(basis_.size()) * ny_;
  for (int ix = 0; ix < nx_; ++ix) y_to_grid_->execute(fbr.subspan(plane * ix, plane));
  x_to_grid_->execute(fbr);
  transform_.fbr_to_dvr(fbr, dvr);
}

PotentialMorphing::WorkArrays::WorkArrays(const PotentialMorphing& m)
    : dvr(m.transform_.dvr_block_size() * m.n_xy(), std::complex<double>(0.0, 0.0)),
      fbr(std::size_t(m.basis_.size()) * m.n_xy()),
      change(m.mode_ == PesMorphMode::corrected ? fbr.size() : 0),
      unmorphed(std::size_t(m.run_n_theta_) * m.full_grid_.n_phi() * m.n_xy()) {}

std::size_t PotentialMorphing::dvr_index(int iphi, int itheta, int ixy) const {
  return iphi + std::size_t(transform_.leading_dimension()) * itheta + transform_.dvr_block_size() * std::size_t(ixy);
}

std::size_t PotentialMorphing::fbr_index(const Target& t) const { return t.irot + std::size_t(basis_.size()) * t.ixy; }

// Copies V of one (Z, r) point (the run's theta points) into work.unmorphed and onto the full theta grid,
// times sqrt(2 pi w / nphi). A homonuclear half grid is mirrored: V(pi - theta, phi + pi) = V(theta, phi),
// except theta = pi/2 itself (the last half-grid point when JMax is even); the mirrored point carries the
// weight of the original one, as in the Fortran. Throws when V is not finite (morph D6).
// Fortran: MorphPotential (Redimensioning the potential ready for the DVR --> FBR subroutine)
void PotentialMorphing::load_block(const PotentialGrid& grid, std::size_t izr, WorkArrays& work) const {
  const int n_phi = full_grid_.n_phi();
  const int n_theta_full = full_grid_.n_theta();
  const int run_angles = run_n_theta_ * n_phi;
  for (int ixy = 0; ixy < n_xy(); ++ixy)
    for (int itp = 0; itp < run_angles; ++itp) {
      const double v = grid.values[grid.index(itp, ixy, izr)];
      if (!std::isfinite(v))
        throw std::runtime_error("PES morphing: V is not finite at " + position(izr) + " (morph D6)");
      work.unmorphed[itp + std::size_t(run_angles) * ixy] = v;
    }

  const int half = n_phi / 2;
  for (int ixy = 0; ixy < n_xy(); ++ixy)
    for (int t = 0; t < run_n_theta_; ++t) {
      const bool mirror = homonuclear_ && (t < run_n_theta_ - 1 || full_grid_.j_max() % 2 == 1);
      for (int iphi = 0; iphi < n_phi; ++iphi) {
        const double v = work.unmorphed[iphi + n_phi * t + std::size_t(run_angles) * ixy];
        const std::complex<double> value = to_dvr_weight_[t] * std::complex<double>(v, 0.0);
        if (mirror) work.dvr[dvr_index(iphi < half ? iphi + half : iphi - half, n_theta_full - 1 - t, ixy)] = value;
        work.dvr[dvr_index(iphi, t, ixy)] = value;
      }
    }
}

// Fortran mode: every update in the Fortran's order, c -> c (1 + cons W) + (+-) eps W, on the coefficients
// themselves; an index repeated by zero indices repeats the update (physics Q3).
// Fortran: vfbr*(1+cons*RWeight*ZWeight) + (-1)**mJ*eps*RWeight*ZWeight, evaluated left to right
void PotentialMorphing::update_coefficients(double z, double r, WorkArrays& work) const {
  for (std::size_t it = 0; it < terms_.size(); ++it) {
    const PesMorphTerm& term = terms_[it];
    const Weights w = weights(term, z, r);
    const double factor = 1.0 + term.cons * w.r * w.z;
    for (const Target& t : targets_[it]) {
      std::complex<double>& c = work.fbr[fbr_index(t)];
      c = c * factor + t.eps_sign * term.eps * w.r * w.z;
    }
  }
}

// Corrected mode: the change of each chosen coefficient, cons once and eps once per update hitting it (the
// target's count), applied term after term to the coefficient as changed so far (morph D3).
void PotentialMorphing::coefficient_changes(double z, double r, WorkArrays& work) const {
  std::fill(work.change.begin(), work.change.end(), std::complex<double>(0.0, 0.0));
  for (std::size_t it = 0; it < terms_.size(); ++it) {
    const PesMorphTerm& term = terms_[it];
    const Weights w = weights(term, z, r);
    const double scale = term.cons * w.r * w.z;
    for (const Target& t : targets_[it]) {
      const std::size_t k = fbr_index(t);
      work.change[k] =
          work.change[k] + (work.fbr[k] + work.change[k]) * scale + t.count * t.eps_sign * term.eps * w.r * w.z;
    }
  }
}

// Writes the result back onto the run's theta points: V = (1 / weight) Re(dvr) (Fortran mode) or
// V + (1 / weight) Re(dvr) (corrected: dvr holds the change). The imaginary part of the weighted value must
// stay within the Fortran's absolute limit (morph D6); work records the largest change and imaginary part.
// Fortran: MorphPotential (vdvr_red is the fudged potential, copy it back into vdvr)
void PotentialMorphing::store_block(std::size_t izr, PotentialGrid& grid, WorkArrays& work) const {
  const int n_phi = full_grid_.n_phi();
  const int run_angles = run_n_theta_ * n_phi;
  for (int ixy = 0; ixy < n_xy(); ++ixy)
    for (int t = 0; t < run_n_theta_; ++t)
      for (int iphi = 0; iphi < n_phi; ++iphi) {
        const std::complex<double> value = work.dvr[dvr_index(iphi, t, ixy)];
        const double imaginary = std::abs(value.imag());
        if (!(imaginary <= max_imaginary_part))
          throw std::runtime_error(std::format("PES morphing: the morphed potential has an imaginary part of {:.3e} "
                                               "(theta-weighted, hartree; limit {:.0e}) at ",
                                               value.imag(), max_imaginary_part) +
                                   position(izr) + " (morph D6)");
        work.max_imaginary = std::max(work.max_imaginary, imaginary);
        const int itp = iphi + n_phi * t;
        const double old_value = work.unmorphed[itp + std::size_t(run_angles) * ixy];
        const double change = from_dvr_weight_[t] * value.real();
        const double morphed = mode_ == PesMorphMode::fortran ? change : old_value + change;
        grid.values[grid.index(itp, ixy, izr)] = morphed;
        // Finite: V was checked in load_block and the imaginary-part check rejects a NaN.
        work.max_change = std::max(work.max_change, std::abs(morphed - old_value));
      }
}

// Morphs V at one (Z, r) point. Throws std::runtime_error (morph D6).
void PotentialMorphing::morph_block(std::size_t izr, PotentialGrid& grid, WorkArrays& work) const {
  load_block(grid, izr, work);
  to_coefficients(work.dvr, work.fbr);
  const double z = z_points_[izr / nr_];
  const double r = r_points_[izr % nr_];
  if (mode_ == PesMorphMode::fortran) {
    update_coefficients(z, r, work);
    to_grid(work.fbr, work.dvr);
  } else {
    coefficient_changes(z, r, work);
    to_grid(work.change, work.dvr);
  }
  store_block(izr, grid, work);
}

std::string PotentialMorphing::position(std::size_t izr) const {
  const std::size_t iz = izr / nr_;
  const std::size_t ir = izr % nr_;
  return std::format("Z = {:.4f} bohr, r = {:.4f} bohr (iz = {}, ir = {})", z_points_[iz], r_points_[ir], iz, ir);
}

std::size_t PotentialMorphing::work_bytes_per_thread(const AngularGrid& run_angular, int nx, int ny,
                                                     PesMorphMode mode) {
  const std::size_t n_xy = std::size_t(nx) * ny;
  const std::size_t n_theta_full = std::size_t(run_angular.j_max()) + 1;
  const std::size_t n_phi = run_angular.n_phi();
  const std::size_t n_rot = n_theta_full * n_theta_full;  // J <= JMax, |mJ| <= J
  const std::size_t complex_values =
      (n_phi + 1) * n_theta_full * n_xy + n_rot * n_xy * (mode == PesMorphMode::corrected ? 2 : 1);
  const std::size_t real_values = std::size_t(run_angular.n_theta()) * n_phi * n_xy;
  return complex_values * sizeof(std::complex<double>) + real_values * sizeof(double);
}

MorphSummary PotentialMorphing::apply(PotentialGrid& grid, int group_points) const {
  if (grid.symmetry.n_representatives() != n_xy())
    throw InputError("PESMorphing", "PES morphing needs the potential at every (x, y) point (no UseSymmetry)");
  const int n_zr = static_cast<int>(z_points_.size()) * nr_;
  if (group_points < 1 || n_zr % group_points != 0)
    throw std::invalid_argument("PotentialMorphing::apply: the groups must divide the (Z, r) points");
  const int n_groups = n_zr / group_points;
  // Per (Z, r) point: the largest change and imaginary part there (reduced in izr order below).
  std::vector<double> point_change(n_zr, 0.0);
  std::vector<double> point_imaginary(n_zr, 0.0);

  // The exception of the lowest failing group is kept and rethrown after the loop (as in
  // compute_potential_grid), so the message does not depend on the threads. A thread whose work arrays
  // cannot be allocated fails every group it is given.
  int failed_group = n_groups;
  std::exception_ptr failure;
  const auto record_failure = [&](int g) {
#pragma omp critical(potential_morphing_failure)
    if (g < failed_group) {
      failure = std::current_exception();
#pragma omp atomic write
      failed_group = g;
    }
  };
#pragma omp parallel
  {
    std::unique_ptr<WorkArrays> work;  // this thread's, 64-byte aligned (the FFT plans are made for aligned data)
    std::exception_ptr allocation_failure;
    try {
      work = std::make_unique<WorkArrays>(*this);
    } catch (...) {
      allocation_failure = std::current_exception();
    }
#pragma omp for schedule(runtime)
    for (int g = 0; g < n_groups; ++g) {
      int lowest_failure = 0;
#pragma omp atomic read
      lowest_failure = failed_group;
      if (g > lowest_failure) continue;
      try {
        if (allocation_failure) std::rethrow_exception(allocation_failure);
        for (int izr = g * group_points; izr < (g + 1) * group_points; ++izr) {
          work->max_change = 0.0;
          work->max_imaginary = 0.0;
          morph_block(izr, grid, *work);
          point_change[izr] = work->max_change;
          point_imaginary[izr] = work->max_imaginary;
        }
      } catch (...) {
        record_failure(g);
      }
    }
  }
  if (failure) std::rethrow_exception(failure);

  // The largest change (the first in izr order) and the largest imaginary part.
  MorphSummary summary;
  for (int izr = 0; izr < n_zr; ++izr) {
    if (point_change[izr] > summary.max_change) {
      summary.max_change = point_change[izr];
      summary.iz = izr / nr_;
      summary.ir = izr % nr_;
    }
    summary.max_imaginary = std::max(summary.max_imaginary, point_imaginary[izr]);
  }
  return summary;
}

}  // namespace spodvr
