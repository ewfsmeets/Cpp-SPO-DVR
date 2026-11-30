// Tests of the PES morphing (potential/potential_morphing.*): the corrected mode against the closed form of
// the expansion, the cons factor once (corrected) or repeated (Fortran), a zero term, the thread count and
// the error for a non-finite V (morph D6). The Fortran mode is compared with the Fortran itself in gate 1b
// (test_regression_pes.cpp).
#include "potential/potential_morphing.hpp"

#include <omp.h>

#include <cmath>
#include <complex>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>

#include <gtest/gtest.h>
#include <nlohmann/json.hpp>

#include "comparison.hpp"
#include "core/constants.hpp"
#include "fft/fftw_fft.hpp"
#include "grids/angular_grid.hpp"
#include "grids/associated_legendre.hpp"
#include "grids/spatial_grids.hpp"
#include "input/json_input.hpp"
#include "input/process.hpp"
#include "potential/potential_factory.hpp"
#include "potential/potential_grid.hpp"
#include "reference_case_input.hpp"

namespace spodvr {
namespace {

namespace fs = std::filesystem;
using testing::nan_aware_max;

// A reference case's input with the given morphing terms and mode.
InputParameters case_input(const std::string& name, const std::vector<PesMorphTerm>& terms,
                           PesMorphMode mode = PesMorphMode::fortran) {
  std::ifstream file(fs::path(SPODVR_REFERENCE_DIR) / name / "input.json");
  InputParameters input = parse_input(nlohmann::json::parse(file, nullptr, true, true));
  testing::resolve_repository_paths(input);
  input.morphing.terms = terms;
  input.morphing.mode = mode;
  return input;
}

// The set-up of a case and its potential grid (morphed if the input has terms).
struct Morphed {
  std::unique_ptr<Potential> pes;
  Config config;
  SpatialGrids grids;
  AngularGrid angular;
  PotentialGrid potential;
};
Morphed compute(const InputParameters& input) {
  std::unique_ptr<Potential> pes = make_potential(input);
  Config config = build_config(input, *pes);
  SpatialGrids grids = make_spatial_grids(config);
  AngularGrid angular = make_angular_grid(config);
  PotentialGrid potential = compute_potential_grid(*pes, config, grids, angular);
  return {std::move(pes), std::move(config), std::move(grids), std::move(angular), std::move(potential)};
}

// A term centred in the interaction region of the hard-wall case.
PesMorphTerm term(int n, int m, int j, int mj, double cons, double eps) {
  return {n, m, j, mj, 3.0, 0.8, 1.4, 0.3, cons, eps};
}

// The largest |a - b| over two grids.
double max_difference(const PotentialGrid& a, const PotentialGrid& b) {
  double worst = 0.0;
  for (std::size_t i = 0; i < a.values.size(); ++i) worst = nan_aware_max(worst, std::abs(a.values[i] - b.values[i]));
  return worst;
}

// The hard wall has no switching and V(Z, r) only: every value of a (Z, r) point is the same.
const char* const hard_wall = "hardwall_small";

TEST(PotentialMorphing, CorrectedZeroTermLeavesThePotentialBitwise) {
  const Morphed plain = compute(case_input("cu111_dailight_small", {}));
  const Morphed zero =
      compute(case_input("cu111_dailight_small", {term(0, 0, 0, 0, 0.0, 0.0)}, PesMorphMode::corrected));
  ASSERT_TRUE(zero.potential.morphing.has_value());
  EXPECT_EQ(zero.potential.morphing->max_change, 0.0);
  EXPECT_EQ(max_difference(zero.potential, plain.potential), 0.0);
}

// physics Q3 (a): in the Fortran mode a term that changes nothing still projects V onto J <= JMax.
TEST(PotentialMorphing, FortranZeroTermProjectsThePotential) {
  const Morphed plain = compute(case_input("cu111_dailight_small", {}));
  const Morphed zero = compute(case_input("cu111_dailight_small", {term(0, 0, 0, 0, 0.0, 0.0)}));
  ASSERT_TRUE(zero.potential.morphing.has_value());
  EXPECT_GT(zero.potential.morphing->max_change, 1.0);  // hartree, at the repulsive wall
  EXPECT_EQ(max_difference(zero.potential, plain.potential), zero.potential.morphing->max_change);
}

// An isotropic term with cons: the corrected mode scales the (0, 0, 0, 0) coefficient once, so the
// hard wall's V (constant per (Z, r)) becomes V (1 + cons W); the Fortran's eight updates of the same
// coefficient give (1 + cons W)^8 (physics Q3 (b)).
TEST(PotentialMorphing, IsotropicConsOnceCorrectedEightTimesFortran) {
  const PesMorphTerm iso = term(0, 0, 0, 0, 0.05, 0.0);
  const Morphed plain = compute(case_input(hard_wall, {}));
  const Morphed corrected = compute(case_input(hard_wall, {iso}, PesMorphMode::corrected));
  const Morphed fortran = compute(case_input(hard_wall, {iso}));
  const int nr = plain.grids.r.size();
  double worst_corrected = 0.0;
  double worst_fortran = 0.0;
  for (std::size_t izr = 0; izr < plain.potential.index.n2; ++izr) {
    const PotentialMorphing::Weights w = PotentialMorphing::weights(
        iso, plain.grids.z_scattering[static_cast<int>(izr) / nr], plain.grids.r[static_cast<int>(izr) % nr]);
    const double factor = 1.0 + iso.cons * w.r * w.z;
    for (std::size_t ixy = 0; ixy < plain.potential.index.n1; ++ixy)
      for (std::size_t itp = 0; itp < plain.potential.index.n0; ++itp) {
        const std::size_t i = plain.potential.index(itp, ixy, izr);
        const double v = plain.potential.values[i];
        const double scale = std::max(std::abs(v), 1.0);
        worst_corrected = nan_aware_max(worst_corrected, std::abs(corrected.potential.values[i] - v * factor) / scale);
        worst_fortran =
            nan_aware_max(worst_fortran, std::abs(fortran.potential.values[i] - v * std::pow(factor, 8)) / scale);
      }
  }
  EXPECT_LE(worst_corrected, 1e-13);
  EXPECT_LE(worst_fortran, 1e-13);
}

// An isotropic term with cons and eps on the hard wall: V = c Y_00 with c = sqrt(4 pi) V for the (0, 0) plane
// wave. The eight updates hit the one coefficient: the Fortran applies c -> c (1 + a) + b eight times
// (a = cons W, b = eps W), so c (1 + a)^8 + b ((1 + a)^8 - 1) / a; the corrected mode c (1 + a) + 8 b.
TEST(PotentialMorphing, IsotropicConsAndEpsTogether) {
  const PesMorphTerm iso = term(0, 0, 0, 0, 0.05, 0.002);
  const Morphed plain = compute(case_input(hard_wall, {}));
  const Morphed corrected = compute(case_input(hard_wall, {iso}, PesMorphMode::corrected));
  const Morphed fortran = compute(case_input(hard_wall, {iso}));
  const int nr = plain.grids.r.size();
  const double y00 = 1.0 / std::sqrt(2.0 * Constants::two_pi);  // 1 / sqrt(4 pi)
  double worst_corrected = 0.0;
  double worst_fortran = 0.0;
  for (std::size_t izr = 0; izr < plain.potential.index.n2; ++izr) {
    const PotentialMorphing::Weights w = PotentialMorphing::weights(
        iso, plain.grids.z_scattering[static_cast<int>(izr) / nr], plain.grids.r[static_cast<int>(izr) % nr]);
    const double a = iso.cons * w.r * w.z;
    const double b = iso.eps * w.r * w.z;
    const double compound = std::pow(1.0 + a, 8);
    for (std::size_t ixy = 0; ixy < plain.potential.index.n1; ++ixy)
      for (std::size_t itp = 0; itp < plain.potential.index.n0; ++itp) {
        const std::size_t i = plain.potential.index(itp, ixy, izr);
        const double v = plain.potential.values[i];
        const double scale = std::max(std::abs(v), 1.0);
        const double expected_corrected = v * (1.0 + a) + 8.0 * b * y00;
        const double expected_fortran = v * compound + (a == 0.0 ? 8.0 * b : b * (compound - 1.0) / a) * y00;
        worst_corrected =
            nan_aware_max(worst_corrected, std::abs(corrected.potential.values[i] - expected_corrected) / scale);
        worst_fortran = nan_aware_max(worst_fortran, std::abs(fortran.potential.values[i] - expected_fortran) / scale);
      }
  }
  EXPECT_LE(worst_corrected, 1e-13);
  EXPECT_LE(worst_fortran, 1e-13);
}

// The corrected change of one eps term in closed form (docs/pes_morphing.md): every one of the eight
// updates adds (+-1) eps W to one coefficient, so
//   dV = eps W [Y_J^mJ + (-1)^mJ Y_J^-mJ](theta, phi) * sum over +-n, +-m of exp(-2 pi i (n ix/nX + m iy/nY))
// with Y_J^m = Pbar_J^m(cos theta) exp(i m phi) / sqrt(2 pi) (Pbar normalised on [-1, 1]); the (x, y) sum
// is 4 cos(2 pi n ix/nX) cos(2 pi m iy/nY), in the fractional coordinates of the (skewable) cell.
void expect_closed_form(const PesMorphTerm& t) {
  const Morphed plain = compute(case_input(hard_wall, {}));
  const Morphed morphed = compute(case_input(hard_wall, {t}, PesMorphMode::corrected));
  const AngularGrid& angular = plain.angular;
  const int nx = plain.grids.x.size();
  const int ny = plain.grids.y.size();
  const int nr = plain.grids.r.size();
  double worst = 0.0;
  double largest = 0.0;
  for (std::size_t izr = 0; izr < plain.potential.index.n2; ++izr) {
    const PotentialMorphing::Weights w = PotentialMorphing::weights(
        t, plain.grids.z_scattering[static_cast<int>(izr) / nr], plain.grids.r[static_cast<int>(izr) % nr]);
    for (int ix = 0; ix < nx; ++ix)
      for (int iy = 0; iy < ny; ++iy) {
        const double xy =
            4.0 * std::cos(Constants::two_pi * t.n * ix / nx) * std::cos(Constants::two_pi * t.m * iy / ny);
        for (int itheta = 0; itheta < angular.n_theta(); ++itheta) {
          const double theta = angular.thetas()[itheta];
          const double p_plus = associated_legendre(t.j, t.mj, theta)[t.j - t.mj];
          const double p_minus = associated_legendre(t.j, -t.mj, theta)[t.j - t.mj];
          for (int iphi = 0; iphi < angular.n_phi(); ++iphi) {
            const double phi = angular.phis()[iphi];
            const std::complex<double> y_plus = p_plus * std::polar(1.0, t.mj * phi);
            const std::complex<double> y_minus = p_minus * std::polar(1.0, -t.mj * phi);
            const double sign = t.mj % 2 == 0 ? 1.0 : -1.0;
            const double angular_part = (y_plus + sign * y_minus).real() / std::sqrt(Constants::two_pi);
            const double expected = t.eps * w.r * w.z * xy * angular_part;
            const std::size_t i = plain.potential.index(iphi + angular.n_phi() * itheta, iy + ny * ix, izr);
            const double change = morphed.potential.values[i] - plain.potential.values[i];
            // Adding the change to V rounds at |V|: allow a few ulps of V on top of the change's 1e-13.
            const double rounding = 4.0 * std::numeric_limits<double>::epsilon() * std::abs(plain.potential.values[i]);
            worst = nan_aware_max(worst, std::abs(change - expected) - rounding);
            largest = nan_aware_max(largest, std::abs(expected));
          }
        }
      }
  }
  ASSERT_GT(largest, 1e-3);  // the term does change V (hartree)
  EXPECT_LE(worst, 1e-13 * largest) << "largest change " << largest;
}

TEST(PotentialMorphing, CorrectedEpsTermsMatchTheClosedForm) {
  expect_closed_form(term(0, 0, 0, 0, 0.0, 0.01));  // all indices zero: eight updates of one coefficient
  expect_closed_form(term(1, 0, 2, 0, 0.0, 0.01));
  expect_closed_form(term(1, 1, 3, 1, 0.0, 0.01));  // odd mJ: the (-1)^mJ sign
  expect_closed_form(term(0, 1, 4, 2, 0.0, 0.01));
}

// A term with n, m and mJ all non-zero hits eight distinct coefficients once each, so both modes apply the same
// updates; the Fortran mode also projects V. On the Dai-Light PES (V depends on the orientation and the site, so
// the chosen coefficients are not zero) the corrected change must equal the Fortran mode's result with the term
// minus its result with a zero term, to the rounding of the round trip (a few eps of the largest |V| of the
// (Z, r) point). A wrong coefficient slot in the corrected mode's cons term (fbr[k]) would show here.
TEST(PotentialMorphing, CorrectedEqualsFortranMinusProjectionForDistinctTargets) {
  // cons only and an even J (a homonuclear PES has no odd-J coefficients to scale): what this test checks is
  // that cons scales the right coefficient.
  const PesMorphTerm distinct = {1, 1, 2, 2, 2.5, 0.6, 1.4, 0.25, 0.5, 0.0};
  const Morphed plain = compute(case_input("cu111_dailight_small", {}));
  const Morphed corrected = compute(case_input("cu111_dailight_small", {distinct}, PesMorphMode::corrected));
  const Morphed fortran = compute(case_input("cu111_dailight_small", {distinct}));
  const Morphed projected = compute(case_input("cu111_dailight_small", {term(0, 0, 0, 0, 0.0, 0.0)}));
  const PotentialGrid& v = plain.potential;
  double worst = 0.0;  // in units of eps * max|V| of the (Z, r) point
  double largest_change = 0.0;
  for (std::size_t izr = 0; izr < v.index.n2; ++izr) {
    double block_max = 0.0;
    for (std::size_t i = v.index(0, 0, izr); i < v.index(0, 0, izr + 1); ++i)
      block_max = nan_aware_max(block_max, std::abs(v.values[i]));
    for (std::size_t i = v.index(0, 0, izr); i < v.index(0, 0, izr + 1); ++i) {
      const double corrected_change = corrected.potential.values[i] - v.values[i];
      const double fortran_change = fortran.potential.values[i] - projected.potential.values[i];
      worst = nan_aware_max(
          worst, std::abs(corrected_change - fortran_change) / (std::numeric_limits<double>::epsilon() * block_max));
      largest_change = nan_aware_max(largest_change, std::abs(corrected_change));
    }
  }
  std::cout << "  largest corrected change " << largest_change << " hartree, worst difference " << worst
            << " eps max|V|\n";
  ASSERT_GT(largest_change, 1e-6);  // hartree: cons does change V, far above the rounding allowed below
  EXPECT_LE(worst, 64.0) << "largest change " << largest_change;
}

// The morph works per (Z, r) point with thread-private, aligned work arrays: one thread and four give the
// same values bitwise.
TEST(PotentialMorphing, ResultDoesNotDependOnTheThreadCount) {
  const std::vector<PesMorphTerm> terms = {term(0, 0, 0, 0, 0.05, 0.001), term(1, 1, 3, 1, -0.02, 0.002)};
  for (PesMorphMode mode : {PesMorphMode::fortran, PesMorphMode::corrected}) {
    const int threads = omp_get_max_threads();
    omp_set_num_threads(1);
    const Morphed one = compute(case_input(hard_wall, terms, mode));
    omp_set_num_threads(4);
    const Morphed four = compute(case_input(hard_wall, terms, mode));
    omp_set_num_threads(threads);
    EXPECT_EQ(max_difference(one.potential, four.potential), 0.0);
    EXPECT_EQ(one.potential.morphing->max_change, four.potential.morphing->max_change);
  }
}

// A non-finite V cannot be expanded: the morph names the (Z, r) point (morph D6).
TEST(PotentialMorphing, NonFinitePotentialIsAnError) {
  const InputParameters input = case_input(hard_wall, {term(0, 0, 0, 0, 0.05, 0.0)});
  Morphed plain = compute(case_input(hard_wall, {}));
  const std::size_t izr = 3 + plain.grids.r.size() * 2;  // iz = 2, ir = 3
  plain.potential.values[plain.potential.index(5, 1, izr)] = std::nan("");
  const Config config = build_config(input, *plain.pes);
  const PotentialMorphing morphing(config, plain.grids, plain.angular, FftwFft());
  try {
    morphing.apply(plain.potential);
    FAIL() << "no error";
  } catch (const std::runtime_error& e) {
    EXPECT_NE(std::string(e.what()).find("not finite"), std::string::npos) << e.what();
    EXPECT_NE(std::string(e.what()).find("iz = 2, ir = 3"), std::string::npos) << e.what();
  }
}

// The summary names the largest change and its (Z, r) point.
TEST(PotentialMorphing, SummaryNamesTheLargestChange) {
  const Morphed plain = compute(case_input(hard_wall, {}));
  const Morphed morphed = compute(case_input(hard_wall, {term(0, 0, 0, 0, 0.0, 0.01)}, PesMorphMode::corrected));
  ASSERT_TRUE(morphed.potential.morphing.has_value());
  const MorphSummary& s = *morphed.potential.morphing;
  EXPECT_EQ(s.max_change, max_difference(morphed.potential, plain.potential));
  // The eps term is largest where W is: at the grid point nearest to its centre (Z 3.0, r 1.4).
  EXPECT_NEAR(plain.grids.z_scattering[s.iz], 3.0, plain.grids.z_scattering.spacing());
  EXPECT_NEAR(plain.grids.r[s.ir], 1.4, plain.grids.r.spacing());
}

}  // namespace
}  // namespace spodvr
