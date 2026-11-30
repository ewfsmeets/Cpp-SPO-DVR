// The PES morphing keys: their checks and warnings (the Fortran's input checks of the terms) and their JSON
// form in the output files. Fortran: Potential.f90 MorphPotential (the checks while reading pesmorphparameters.dat)
#include "input/morphing_input.hpp"

#include <algorithm>
#include <format>
#include <system_error>

#include "core/constants.hpp"
#include "core/error.hpp"

namespace spodvr {

bool is_pes_morph_term_field(std::string_view field) {
  return std::find(pes_morph_term_fields.begin(), pes_morph_term_fields.end(), field) != pes_morph_term_fields.end();
}

std::string pes_morph_mode_name(PesMorphMode mode) { return mode == PesMorphMode::fortran ? "Fortran" : "Corrected"; }

std::optional<PesMorphMode> parse_pes_morph_mode(std::string_view name) {
  if (name == "Fortran") return PesMorphMode::fortran;
  if (name == "Corrected") return PesMorphMode::corrected;
  return std::nullopt;
}

namespace {

// Throws InputError(PESMorphing, "term k: ...") when `violated`; k counts from 1, as the lines of the file.
void check_term(bool violated, std::size_t index, const std::string& message) {
  if (violated) throw InputError("PESMorphing", std::format("term {}: {}", index + 1, message));
}

// The ERROR calls of one term, in the Fortran's order, then the widths (morph D4). The Fortran's mJmax is its
// JMax (MorphPotential sets mJMax = JMax), so its check mJ > mJmax cannot fire after J <= JMax and mJ <= J; it
// is kept because the Fortran has it. Fortran: Potential.f90 MorphPotential
void check_one_term(const PesMorphTerm& t, std::size_t k, const InputParameters& p) {
  const int j_max = p.j_max;
  const int mj_max = p.j_max;  // Fortran: mJMax = Setup_TheAngularGrid%JMax
  const int n_max = p.nx / 2 - 1;
  const int m_max = p.ny / 2 - 1;
  check_term(t.j > j_max, k, std::format("J = {} > JMax = {}", t.j, j_max));
  check_term(t.j < 0, k, std::format("J = {} < 0", t.j));
  check_term(t.mj > t.j, k, std::format("mJ = {} > J = {}", t.mj, t.j));
  check_term(t.mj < 0, k, std::format("mJ = {} < 0", t.mj));
  check_term(t.mj > mj_max, k, std::format("mJ = {} > MJMax = {}", t.mj, mj_max));
  check_term(t.n > n_max, k, std::format("n = {} > nX/2 - 1 = {} (the largest diffraction index along x)", t.n, n_max));
  check_term(t.m > m_max, k, std::format("m = {} > nY/2 - 1 = {} (the largest diffraction index along y)", t.m, m_max));
  check_term(t.n < 0, k, std::format("n = {} < 0", t.n));
  check_term(t.m < 0, k, std::format("m = {} < 0", t.m));
  // morph D4 (C++ only): the normalised Gaussian weights exp(-(Z - maxZ)²/(2 wdthZ²)) / (wdthZ √(2π)) divide by
  // the widths. The Fortran accepts 0 (a NaN or infinite weight) and a negative width (a weight of flipped sign).
  check_term(!(t.z_width > 0.0), k, std::format("wdthZ = {} must be > 0 (the width of the weight in Z)", t.z_width));
  check_term(!(t.r_width > 0.0), k, std::format("wdthR = {} must be > 0 (the width of the weight in r)", t.r_width));
}

}  // namespace

void validate_morphing(const InputParameters& p) {
  const PesMorphingInput& morphing = p.morphing;
  if (!morphing.enabled()) return;
  // The Fortran compares the input values (mjmaxw, jmaxw). An absent or negative MJMax has been set to JMax by
  // then (r1727 InputNew.f90:244 ReadInput, as parse_input here), so only an explicit MJMax from 0 to JMax - 1
  // fails (0 too: the basis treats MJMax 0 as JMax, but the Fortran's check sees 0).
  if (p.mj_max != p.j_max)
    throw InputError("PESMorphing",
                     std::format("MJMax = {} differs from JMax = {}: the morphing needs MJMax = JMax (the Fortran: "
                                 "\"cannot morph potentials with MjMax <> JMax\")",
                                 p.mj_max, p.j_max));
  // morph D2 (C++ only): UseSymmetry stores V at the representatives of the surface symmetry only, while the
  // morphed terms (any n, m, mJ) need not have that symmetry.
  if (p.use_symmetry)
    throw InputError("UseSymmetry",
                     "UseSymmetry = true is not supported with PESMorphing: the morphed terms need not have the "
                     "symmetry of the PES");
  for (std::size_t k = 0; k < morphing.terms.size(); ++k) check_one_term(morphing.terms[k], k, p);
}

std::vector<std::string> morphing_warnings(const InputParameters& p) {
  std::vector<std::string> warnings;
  const std::vector<PesMorphTerm>& terms = p.morphing.terms;
  for (std::size_t k = 0; k < terms.size(); ++k) {
    const PesMorphTerm& t = terms[k];
    const std::string term = std::format("PESMorphing term {}: ", k + 1);
    // Plain comparisons, as the Fortran's WARN calls.
    if (t.cons < -1.0)
      warnings.push_back(term + std::format("cons = {} is less than -1 (the Fortran's threshold, \"might screw up the "
                                            "potential\"): the coefficient changes sign where cons W < -1; W peaks "
                                            "at 1 / (2 pi wdthZ wdthR) = {:.4g} bohr^-2",
                                            t.cons, 1.0 / (Constants::two_pi * t.z_width * t.r_width)));
    if (t.eps < -1.0)
      warnings.push_back(term + std::format("eps = {} hartree bohr² is less than -1: are you sure?", t.eps));
    if (p.homonuclear && t.j % 2 == 1)
      warnings.push_back(term + std::format("J = {} is odd, but the molecule is homonuclear: its PES has only even "
                                            "J terms; are you sure?",
                                            t.j));
  }
  return warnings;
}

std::optional<std::string> ignored_morph_file_warning(const std::filesystem::path& directory) {
  std::error_code error;
  if (!std::filesystem::exists(directory / fortran_morph_file_name, error)) return std::nullopt;
  return std::format(
      "the working directory holds {}, which the Fortran would morph the potential with; this program "
      "ignores it: the input key PESMorphing replaces it",
      fortran_morph_file_name);
}

nlohmann::ordered_json pes_morphing_json(const PesMorphingInput& morphing) {
  nlohmann::ordered_json terms = nlohmann::ordered_json::array();
  for (const PesMorphTerm& t : morphing.terms)
    terms.push_back({{"n", t.n},
                     {"m", t.m},
                     {"J", t.j},
                     {"mJ", t.mj},
                     {"maxZ", t.z_centre},
                     {"wdthZ", t.z_width},
                     {"maxR", t.r_centre},
                     {"wdthR", t.r_width},
                     {"cons", t.cons},
                     {"eps", t.eps}});
  return {{"mode", pes_morph_mode_name(morphing.mode)}, {"terms", terms}};
}

}  // namespace spodvr
