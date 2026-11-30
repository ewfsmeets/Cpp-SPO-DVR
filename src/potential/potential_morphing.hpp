#pragma once

#include <complex>
#include <cstddef>
#include <memory>
#include <span>
#include <string>
#include <vector>

#include "core/aligned_vector.hpp"

#include "fft/fft.hpp"
#include "grids/angular_grid.hpp"
#include "grids/rotational_basis.hpp"
#include "grids/spatial_grids.hpp"
#include "input/config.hpp"
#include "potential/potential_grid.hpp"
#include "propagation/angular_transform.hpp"

namespace spodvr {

// PES morphing (docs/pes_morphing.md). At every (Z, r) point of the potential grid V(theta, phi, x, y)
// is expanded in spherical harmonics Y_J^mJ(theta, phi) and plane waves of the (x, y) grid; each term of
// PESMorphing multiplies the coefficients (J, +-mJ; +-n, +-m) by 1 + cons W and adds eps W to them
// ((-1)^mJ eps W to the -mJ ones), with W = W_Z(Z) W_r(r) the product of two normalised Gaussians.
// Mode fortran transforms all of V there and back as the Fortran does (physics Q3); mode corrected
// adds the back-transformed change of the chosen coefficients only, cons once per coefficient (morph D3).
// The expansion uses the full theta grid (JMax + 1 Gauss-Legendre points; a homonuclear half grid is
// mirrored with V(pi - theta, phi + pi) = V(theta, phi)), the run's phi grid and the basis J <= JMax,
// |mJ| <= JMax (MJMax = JMax is required). V must be stored at every (x, y) point (no UseSymmetry).
// Fortran: Potential.f90 MorphPotential, setup_nm_table, FFTAlongX_pot, FFTAlongY_pot
class PotentialMorphing {
 public:
  // Builds the expansion's grid, transforms and FFT plans (call outside parallel regions).
  PotentialMorphing(const Config& config, const SpatialGrids& grids, const AngularGrid& run_angular, const Fft& fft);

  // Morphs V (hartree; before switching and limits) at every (Z, r) point, in parallel over groups
  // of group_points (Z, r) points with the runtime schedule; the result does not depend on the number
  // of threads. Throws std::runtime_error naming the (Z, r) point (the lowest failing one) when V is
  // not finite there or the morphed V keeps an imaginary part above the Fortran's limit, 1e-12 hartree
  // (absolute, on the theta-weighted values).
  MorphSummary apply(PotentialGrid& grid, int group_points = 1) const;

  // Bytes of one thread's work arrays (the DVR blocks and coefficients of one (Z, r) point on the full
  // theta grid, the unmorphed values, and in the corrected mode the coefficients' change), for the
  // memory estimate. Fortran: MorphPotential vdvr_red, vfbr_red (per thread)
  [[nodiscard]] static std::size_t work_bytes_per_thread(const AngularGrid& run_angular, int nx, int ny,
                                                         PesMorphMode mode);

  // The Gaussian weights W_r(r) and W_Z(Z) of a term (bohr^-1 each; W = W_r W_Z), evaluated as the
  // Fortran does. Fortran: MorphPotential RWeight, ZWeight
  struct Weights {
    double r;
    double z;
  };
  [[nodiscard]] static Weights weights(const PesMorphTerm& term, double z, double r);

 private:
  // One coefficient a term changes: the FBR index irot of (J, mJ), the (x, y) slot of (n, m), the sign
  // of eps there ((-1)^mJ for -mJ) and how many of the term's eight updates hit it (1 in the Fortran mode,
  // which keeps every update; the corrected mode merges the repeated ones).
  struct Target {
    int irot;
    int ixy;
    double eps_sign;
    int count;
  };

  // The work arrays of one thread: the DVR blocks of one (Z, r) point on the full theta grid, its
  // coefficients (Fortran: vdvr_red, vfbr_red), their change (corrected mode), the unmorphed values on the
  // run's theta points, and the largest change and imaginary part of the current point.
  struct WorkArrays {
    explicit WorkArrays(const PotentialMorphing& morphing);
    AlignedVector<std::complex<double>> dvr;
    AlignedVector<std::complex<double>> fbr;
    AlignedVector<std::complex<double>> change;
    std::vector<double> unmorphed;
    double max_change = 0.0;
    double max_imaginary = 0.0;
  };

  [[nodiscard]] int n_xy() const { return nx_ * ny_; }
  // Element (iphi, itheta) of the DVR block of (x, y) point ixy (leading dimension nphi + 1).
  [[nodiscard]] std::size_t dvr_index(int iphi, int itheta, int ixy) const;
  // Element of a target in the coefficients (irot fastest, then ixy).
  [[nodiscard]] std::size_t fbr_index(const Target& t) const;
  // "Z = ..., r = ... (iz, ir)" of a (Z, r) point, for error messages.
  [[nodiscard]] std::string position(std::size_t izr) const;

  void morph_block(std::size_t izr, PotentialGrid& grid, WorkArrays& work) const;
  void load_block(const PotentialGrid& grid, std::size_t izr, WorkArrays& work) const;
  void update_coefficients(double z, double r, WorkArrays& work) const;
  void coefficient_changes(double z, double r, WorkArrays& work) const;
  void store_block(std::size_t izr, PotentialGrid& grid, WorkArrays& work) const;
  void to_coefficients(std::span<std::complex<double>> dvr, std::span<std::complex<double>> fbr) const;
  void to_grid(std::span<std::complex<double>> fbr, std::span<std::complex<double>> dvr) const;

  PesMorphMode mode_;
  std::vector<PesMorphTerm> terms_;
  std::vector<std::vector<Target>> targets_;  // per term: the eight updates (fortran) or the distinct ones
  std::vector<double> z_points_;              // Z of the potential grid's iz (bohr)
  std::vector<double> r_points_;              // r of ir (bohr)
  int nx_;
  int ny_;
  int nr_;
  bool homonuclear_;
  int run_n_theta_;      // theta points of the run's grid (half of the full grid if homonuclear)
  AngularGrid full_grid_;  // the expansion's grid. Fortran: Pot_TheAngularGrid
  RotationalBasis basis_;  // J <= JMax, |mJ| <= JMax. Fortran: Pot_TheTransform basis
  AngularTransform transform_;
  std::vector<double> to_dvr_weight_;    // per full-grid theta: sqrt(2 pi w / nphi)
  std::vector<double> from_dvr_weight_;  // per run theta: 1 / sqrt(2 pi w / nphi)
  std::unique_ptr<ComplexFftPlan> x_to_coefficients_;  // sign +, scale 1/nx. Fortran: ForwardFFTx
  std::unique_ptr<ComplexFftPlan> y_to_coefficients_;  // sign +, scale 1/ny, per ix. Fortran: ForwardFFTy
  std::unique_ptr<ComplexFftPlan> x_to_grid_;          // sign -, scale 1. Fortran: BackwardFFTx
  std::unique_ptr<ComplexFftPlan> y_to_grid_;          // sign -, scale 1, per ix. Fortran: BackwardFFTy
};

}  // namespace spodvr
