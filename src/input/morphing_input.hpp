#pragma once

#include <array>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include <nlohmann/json.hpp>

#include "input/config.hpp"

namespace spodvr {

// The PES morphing keys PESMorphing and PESMorphingMode (docs/input_schema.md, docs/pes_morphing.md): the
// field names of a term, the mode names, the checks of the Fortran's MorphPotential, its warnings, and the
// keys as the output files record them. The Fortran reads the terms from the file pesmorphparameters.dat in
// the run directory; this program takes them as input keys (morph D1).
// Fortran: Potential.f90 MorphPotential

// The fields of a PESMorphing term, in the order of a line of pesmorphparameters.dat. n, m, J, mJ are
// integers, the others numbers.
inline constexpr std::array<std::string_view, 10> pes_morph_term_fields = {"n",     "m",    "J",     "mJ",   "maxZ",
                                                                           "wdthZ", "maxR", "wdthR", "cons", "eps"};
[[nodiscard]] bool is_pes_morph_term_field(std::string_view field);

// The file through which the Fortran switches the morphing on; this program ignores it (morph D1).
inline constexpr std::string_view fortran_morph_file_name = "pesmorphparameters.dat";

// "Fortran" or "Corrected": the values of PESMorphingMode.
[[nodiscard]] std::string pes_morph_mode_name(PesMorphMode mode);
// The mode of a PESMorphingMode value; none for an unknown name (compared exactly).
[[nodiscard]] std::optional<PesMorphMode> parse_pes_morph_mode(std::string_view name);

// The checks of the terms (throws InputError naming PESMorphing, also for MJMax != JMax, or UseSymmetry): the ERROR
// calls of MorphPotential, and the C++-only width check (morph D4) and refusal of UseSymmetry (morph D2). Nothing is
// checked without PESMorphing. Called after validate_input, as the Fortran checks after ValidateInput.
// Fortran: Potential.f90 MorphPotential
void validate_morphing(const InputParameters& p);

// The WARN calls of MorphPotential for the terms of a valid PESMorphing (empty without it): cons < -1,
// eps < -1, and an odd J for a homonuclear molecule. Fortran: Potential.f90 MorphPotential
[[nodiscard]] std::vector<std::string> morphing_warnings(const InputParameters& p);

// A warning when `directory` (the working directory of a run) holds pesmorphparameters.dat: the Fortran would
// morph the potential with it, this program ignores it (PESMorphing replaces it, morph D1).
[[nodiscard]] std::optional<std::string> ignored_morph_file_warning(const std::filesystem::path& directory);

// The keys as run_info.json, analysis.json and the potential/ manifest record them: {"mode": "Fortran" |
// "Corrected", "terms": [{n, m, J, mJ, maxZ, wdthZ, maxR, wdthR, cons, eps}, ...]}, the input's field names.
[[nodiscard]] nlohmann::ordered_json pes_morphing_json(const PesMorphingInput& morphing);

}  // namespace spodvr
