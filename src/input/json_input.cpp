// Reads the JSON input file into InputParameters and performs the checks that the Fortran
// reader does while reading. Fortran: InputNew.f90 ReadInput
#include "input/json_input.hpp"

#include <format>
#include <fstream>
#include <limits>
#include <optional>
#include <set>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "core/error.hpp"
#include "core/real_compare.hpp"
#include "input/morphing_input.hpp"
#include "input/validate_outputs.hpp"

namespace spodvr {

namespace {

using Json = nlohmann::json;

enum class Presence { Required, Optional };

// Refuses a key given twice in one JSON object: nlohmann keeps the last value without a word, so a
// copy-and-edit slip would change a run silently. Used as the parser callback: one set of keys per
// open object; a repeat inside a nested object (e.g. a PlotSites entry) is reported under the
// top-level key that holds it.
class DuplicateKeyCheck {
 public:
  explicit DuplicateKeyCheck(std::string source) : source_(std::move(source)) {}

  bool operator()(int /*depth*/, Json::parse_event_t event, Json& parsed) {
    if (event == Json::parse_event_t::object_start) open_objects_.emplace_back();
    if (event == Json::parse_event_t::object_end) open_objects_.pop_back();
    if (event == Json::parse_event_t::key) check_key(parsed.get<std::string>());
    // Keep every value (the reader checks the content). Returning false would discard an object without
    // its object_end event and unbalance open_objects_.
    return true;
  }

 private:
  void check_key(const std::string& key) {
    const bool top_level = open_objects_.size() == 1;
    if (top_level) top_level_key_ = key;
    if (open_objects_.back().insert(key).second) return;
    if (top_level) throw InputError(key, "given twice in '" + source_ + "'");
    throw InputError(top_level_key_, "key '" + key + "' given twice in one entry, in '" + source_ + "'");
  }

  std::string source_;
  std::vector<std::set<std::string>> open_objects_;
  std::string top_level_key_;
};

// Reads typed values from the JSON object and remembers which keys were used, so that unknown
// keys can be reported afterwards. An optional key that is absent leaves the target unchanged
// (i.e. at its Fortran default).
class JsonReader {
 public:
  explicit JsonReader(const Json& json) : json_(json) {}

  void read(const std::string& key, double& target, Presence presence) {
    if (present(key, presence)) target = as_real(key, json_.at(key));
  }
  void read(const std::string& key, int& target, Presence presence) {
    if (present(key, presence)) target = as_integer(key, json_.at(key));
  }
  void read(const std::string& key, bool& target, Presence presence) {
    if (present(key, presence)) target = as_logical(key, json_.at(key));
  }
  void read(const std::string& key, std::string& target, Presence presence) {
    if (present(key, presence)) target = as_string(key, json_.at(key));
  }
  void read(const std::string& key, std::optional<double>& target) {
    if (present(key, Presence::Optional)) target = as_real(key, json_.at(key));
  }
  void read(const std::string& key, std::optional<int>& target) {
    if (present(key, Presence::Optional)) target = as_integer(key, json_.at(key));
  }

  // PlotSites: a list of objects with a name (string) and the fractional coordinates x and y (numbers). Their types
  // and fields are checked here (the field names in validate_outputs.hpp), their values by validate_output_keys.
  void read(const std::string& key, std::vector<PlotSite>& target, Presence presence) {
    if (!present(key, presence)) return;
    const Json& list = json_.at(key);
    if (!list.is_array()) throw InputError(key, "expected a list of sites");
    target.clear();
    for (const Json& item : list) {
      if (!item.is_object()) throw InputError(key, "each site must be an object with a name, x and y");
      for (const auto& field : item.items())
        if (!is_plot_site_field(field.key())) throw InputError(key, "unknown site field '" + field.key() + "'");
      for (const std::string& field : plot_site_fields())
        if (!item.contains(field)) throw InputError(key, "a site without '" + field + "'");
      target.push_back({as_string(key, item.at(plot_site_fields()[0])), as_real(key, item.at(plot_site_fields()[1])),
                        as_real(key, item.at(plot_site_fields()[2]))});
    }
  }

  // PESMorphing: a non-empty list of terms, each an object with exactly the fields of pes_morph_term_fields
  // (n, m, J, mJ integers, the others numbers; a repeated field is refused by DuplicateKeyCheck). Their values
  // are checked by validate_morphing. Terms count from 1 in the messages, as the lines of the Fortran's file.
  void read(const std::string& key, std::vector<PesMorphTerm>& target) {
    if (!present(key, Presence::Optional)) return;
    const Json& list = json_.at(key);
    if (!list.is_array()) throw InputError(key, "expected a list of terms");
    if (list.empty()) throw InputError(key, "an empty list: give at least one term, or leave the key out");
    target.clear();
    for (std::size_t k = 0; k < list.size(); ++k) target.push_back(as_morph_term(key, list[k], k + 1));
  }

  // A list of numbers (EnergyResolvedEnergies); their values are checked by validate_output_keys.
  void read(const std::string& key, std::vector<double>& target, Presence presence) {
    if (!present(key, presence)) return;
    const Json& list = json_.at(key);
    if (!list.is_array()) throw InputError(key, "expected a list of numbers");
    target.clear();
    for (const Json& item : list) target.push_back(as_real(key, item));
  }

  // A list of strings (FrameExtras, EnergyResolvedSites); the names are checked by validate_output_keys.
  void read(const std::string& key, std::vector<std::string>& target, Presence presence) {
    if (!present(key, presence)) return;
    const Json& list = json_.at(key);
    if (!list.is_array()) throw InputError(key, "expected a list of names");
    target.clear();
    for (const Json& item : list) target.push_back(as_string(key, item));
  }

  // A key of a Fortran feature this program does not support. Logical keys are accepted when
  // false (the Fortran default, i.e. the feature is off); other keys are rejected if present.
  void reject_logical_if_true(const std::string& key) {
    bool enabled = false;
    read(key, enabled, Presence::Optional);
    if (enabled) throw NotSupportedError(key + " = true is not supported by this program");
  }
  void reject_if_present(const std::string& key) {
    if (json_.contains(key)) throw NotSupportedError(key + " is not supported by this program");
  }

  [[nodiscard]] bool contains(const std::string& key) const { return json_.contains(key); }

  void check_no_unknown_keys() const {
    for (const auto& item : json_.items())
      if (!used_keys_.contains(item.key())) throw InputError(item.key(), "unknown input key");
  }

 private:
  // True if the key is present; a missing required key is an error.
  bool present(const std::string& key, Presence presence) {
    used_keys_.insert(key);
    if (json_.contains(key)) return true;
    if (presence == Presence::Required) throw InputError(key, "required input key is missing");
    return false;
  }

  static double as_real(const std::string& key, const Json& value) {
    if (!value.is_number()) throw InputError(key, "expected a real number");
    return value.get<double>();
  }
  static int as_integer(const std::string& key, const Json& value) {
    if (!value.is_number_integer()) throw InputError(key, "expected an integer");
    const auto v = value.get<long long>();
    if (v < std::numeric_limits<int>::min() || v > std::numeric_limits<int>::max())
      throw InputError(key, "integer out of range");
    return static_cast<int>(v);
  }
  static bool as_logical(const std::string& key, const Json& value) {
    if (!value.is_boolean()) throw InputError(key, "expected true or false");
    return value.get<bool>();
  }
  static std::string as_string(const std::string& key, const Json& value) {
    if (!value.is_string()) throw InputError(key, "expected a string");
    return value.get<std::string>();
  }

  // One PESMorphing term (number `term`, from 1): every field present, no other field, each of its type.
  static PesMorphTerm as_morph_term(const std::string& key, const Json& item, std::size_t term) {
    const std::string where = std::format("term {}: ", term);
    if (!item.is_object())
      throw InputError(key, where +
                                "each term must be an object with the fields n, m, J, mJ, maxZ, wdthZ, maxR, "
                                "wdthR, cons, eps");
    for (const auto& field : item.items())
      if (!is_pes_morph_term_field(field.key())) throw InputError(key, where + "unknown field '" + field.key() + "'");
    for (const std::string_view field : pes_morph_term_fields)
      if (!item.contains(std::string(field)))
        throw InputError(key, where + "the field '" + std::string(field) + "' is missing");
    const auto integer = [&](const char* field) {
      if (!item.at(field).is_number_integer()) throw InputError(key, where + "'" + field + "' must be an integer");
      return as_integer(key, item.at(field));
    };
    const auto number = [&](const char* field) {
      if (!item.at(field).is_number()) throw InputError(key, where + "'" + field + "' must be a number");
      return item.at(field).get<double>();
    };
    PesMorphTerm t;
    t.n = integer("n");
    t.m = integer("m");
    t.j = integer("J");
    t.mj = integer("mJ");
    t.z_centre = number("maxZ");
    t.z_width = number("wdthZ");
    t.r_centre = number("maxR");
    t.r_width = number("wdthR");
    t.cons = number("cons");
    t.eps = number("eps");
    return t;
  }

  const Json& json_;
  std::set<std::string> used_keys_;
};

// Compulsory keys: the fields the Fortran code pre-registers (Set...Field in ReadInput), plus TolSp,
// which has no Fortran default.
void read_required_keys(JsonReader& in, InputParameters& p) {
  constexpr auto required = Presence::Required;
  in.read("Title", p.title, required);
  in.read("SystemID", p.system_id, required);
  in.read("NewCalc", p.new_calculation, required);

  in.read("ZDoF", p.z_dof, required);
  in.read("RDoF", p.r_dof, required);
  in.read("XDoF", p.x_dof, required);
  in.read("YDoF", p.y_dof, required);
  in.read("ThetaDoF", p.theta_dof, required);
  in.read("PhiDoF", p.phi_dof, required);

  in.read("Mass1", p.mass1, required);
  in.read("Mass2", p.mass2, required);
  in.read("HomoNuc", p.homonuclear, required);

  in.read("ZStart", p.z_start, required);
  in.read("dZ", p.dz, required);
  in.read("nZ", p.nz, required);
  in.read("nZSpecular", p.nz_specular, required);
  in.read("RStart", p.r_start, required);
  in.read("dR", p.dr, required);
  in.read("nR", p.nr, required);
  in.read("nX", p.nx, required);
  in.read("nY", p.ny, required);
  in.read("JMax", p.j_max, required);
  in.read("ProjOp", p.projection_operator, required);

  in.read("tStart", p.t_start, required);
  in.read("tEnd", p.t_end, required);
  in.read("dtStep", p.time_step, required);
  in.read("nStep", p.n_steps, required);

  in.read("dtAna", p.dt_analysis, required);
  in.read("DynamZSpAna", p.dynamical_zsp_analysis, required);
  in.read("dtAve", p.dt_averages, required);
  in.read("Zana", p.z_analysis, required);
  in.read("NrOfEs", p.n_energies, required);

  in.read("EMinWP", p.e_min_wave_packet, required);
  in.read("EMaxWP", p.e_max_wave_packet, required);
  in.read("Z0", p.z0, required);

  in.read("ZOptStart", p.z_opt_start, required);
  in.read("ZOptEnd", p.z_opt_end, required);
  in.read("ROptStart", p.r_opt_start, required);
  in.read("ROptEnd", p.r_opt_end, required);
  in.read("ZSpOptStart", p.zsp_opt_start, required);
  in.read("ZSpOptEnd", p.zsp_opt_end, required);

  in.read("EParallel", p.e_parallel, required);
  in.read("PhiParallel", p.phi_parallel, required);

  in.read("writeSMatrix", p.write_s_matrix, required);
  in.read("writeProbs", p.write_probabilities, required);
  in.read("writeRDProbs", p.write_rd_probabilities, required);

  in.read("TolSp", p.tol_specular, required);
}

// The input keys of one low-Z absorber (upstream 5.24); all optional, absent = off.
struct LowZAbsorberKeys {
  std::string start;
  std::string end;
  std::string energy;
  std::string factor;
};
const LowZAbsorberKeys scattering_low_z_keys{"ZOptLowStart", "ZOptLowEnd", "ZOptLowEnergy", "ZOptLowFactor"};
const LowZAbsorberKeys specular_low_z_keys{"ZSpOptLowStart", "ZSpOptLowEnd", "ZSpOptLowEnergy", "ZSpOptLowFactor"};

// The Fortran's check of a low-Z absorber energy (upstream r1718): ZOptLowEnergy .RLT. 0 (tolerant, so
// 0 is valid), ZSpOptLowEnergy <= 0 (exact).
enum class LowZEnergyCheck { below_zero_tolerant, at_most_zero_exact };

// Reads the keys of one low-Z absorber; an absent key leaves its value empty.
void read_low_z_absorber(JsonReader& in, const LowZAbsorberKeys& keys, LowZAbsorberInput& absorber) {
  in.read(keys.start, absorber.start);
  in.read(keys.end, absorber.end);
  in.read(keys.energy, absorber.energy);
  in.read(keys.factor, absorber.factor);
}

// Optional keys; absent keys keep the Fortran defaults of InputParameters.
void read_optional_keys(JsonReader& in, InputParameters& p) {
  constexpr auto optional = Presence::Optional;
  in.read("MJMax", p.mj_max, optional);

  in.read("onlyAnalysis", p.only_analysis, optional);
  in.read("alsoAnalysis", p.also_analysis, optional);
  in.read("JAna", p.j_analysis);
  in.read("VAna", p.v_analysis);
  in.read("DifOrdAna", p.diffraction_order_analysis);
  in.read("ZAnaSp", p.z_analysis_specular);

  in.read("doFluxAnalysis", p.do_flux_analysis, optional);
  in.read("rFluxAnalysis", p.r_flux_analysis, optional);
  in.read("EMinFluxAna", p.e_min_flux_analysis, optional);
  in.read("EMaxFluxAna", p.e_max_flux_analysis, optional);
  in.read("DeltaEFluxAna", p.delta_e_flux_analysis, optional);

  in.read("VIn", p.v_in, optional);
  in.read("JIn", p.j_in, optional);
  in.read("MJIn", p.mj_in, optional);

  in.read("Potential", p.only_potential, optional);
  in.read("ImposeVMin", p.impose_v_min, optional);
  in.read("VMin", p.v_min, optional);
  in.read("ImposeVMax", p.impose_v_max, optional);
  in.read("VMax", p.v_max, optional);
  in.read("UseSwitching", p.use_switching, optional);
  in.read("ZminSwitch", p.z_min_switch, optional);
  in.read("ZmaxSwitch", p.z_max_switch, optional);
  in.read("write2DPES", p.write_2d_pes, optional);
  in.read("x2DPES", p.x_2d_pes, optional);
  in.read("y2DPES", p.y_2d_pes, optional);
  in.read("theta2DPES", p.theta_2d_pes, optional);
  in.read("phi2DPES", p.phi_2d_pes, optional);
  in.read("UseSymmetry", p.use_symmetry, optional);
  in.read("nPhisOptimal", p.phis_optimal, optional);
  in.read("SymmetryTolerance", p.symmetry_tolerance, optional);
  in.read("CRPlibDataSet", p.crp_dataset, optional);
  // The SCM keys (SystemID CRPDistrtSurface; checked in check_scm_keys).
  in.read("DistortedPESMode", p.scm.mode, optional);
  in.read("SCMParFilepath", p.scm.parameter_file, optional);
  in.read("PosFilepath", p.scm.position_file, optional);
  in.read("PosFileSlabNum", p.scm.configuration, optional);
  in.read("EnableSurfExpan", p.scm.rescale, optional);
  in.read("SCMCutoff", p.scm.cutoff, optional);

  in.read("ZOptEnergy", p.z_opt_energy);
  in.read("ZOptFactor", p.z_opt_factor);
  in.read("ROptEnergy", p.r_opt_energy);
  in.read("ROptFactor", p.r_opt_factor);
  in.read("ZSpOptEnergy", p.zsp_opt_energy);
  in.read("ZSpOptFactor", p.zsp_opt_factor);
  read_low_z_absorber(in, scattering_low_z_keys, p.z_opt_low);
  read_low_z_absorber(in, specular_low_z_keys, p.zsp_opt_low);

  in.read("RestartDir", p.restart_dir, optional);
  in.read("RestartFormat", p.restart_format, optional);
  in.read("CheckpointFormat", p.checkpoint_format, optional);

  in.read("writeDensities", p.write_densities, optional);
  in.read("writePotential", p.write_potential, optional);
  in.read("PlotSites", p.plot_sites, optional);
  in.read("dtFrames", p.dt_frames);
  in.read("NormBudget", p.norm_budget, optional);
  in.read("FrameExtras", p.frame_extras, optional);
  in.read("EnergyResolvedSites", p.energy_resolved_sites, optional);
  in.read("EnergyResolvedEnergies", p.energy_resolved_energies, optional);

  // PES morphing (C++ keys; the Fortran reads the file pesmorphparameters.dat, morph D1).
  in.read("PESMorphing", p.morphing.terms);
  std::string morph_mode = pes_morph_mode_name(p.morphing.mode);
  in.read("PESMorphingMode", morph_mode, optional);
  const std::optional<PesMorphMode> mode = parse_pes_morph_mode(morph_mode);
  if (!mode) throw InputError("PESMorphingMode", "PESMorphingMode must be \"Fortran\" or \"Corrected\"");
  p.morphing.mode = *mode;

  in.read("DoDump", p.do_dump, optional);
  in.read("FullSMatrix", p.full_s_matrix, optional);
}

// Fortran input fields of features that are not available in this program.
void reject_unsupported_keys(JsonReader& in) {
  for (const std::string key : {"SystemMix", "UseRCutOff"}) in.reject_logical_if_true(key);
  for (const std::string key : {"SystemID2", "SystemMixCoeff", "RCutOff", "PESMixingAlfa"}) in.reject_if_present(key);
}

// Every optical potential needs its energy or its factor. Fortran reads the factor only when
// the energy is absent; giving both is ambiguous and rejected here.
void require_energy_or_factor(const JsonReader& in, const std::string& energy, const std::string& factor) {
  const bool has_energy = in.contains(energy);
  const bool has_factor = in.contains(factor);
  if (!has_energy && !has_factor) throw InputError(energy, factor + " or " + energy + " should be present.");
  if (has_energy && has_factor) throw InputError(energy, "give either " + energy + " or " + factor + ", not both");
}

// A low-Z absorber (upstream 5.24). The Fortran switches it on only if Start and End are both
// given with Start < End (r1717; before, Start <= End), and then compares with plain < and > (not
// the tolerant .RLT./.RGT.), so the comparisons here are exact. Errors here, ignored or accepted by
// the Fortran: an incomplete set of keys (low-Z D3), Start > End (low-Z D1), Start = End (low-Z D2).
// The energy check follows each key's Fortran operator (energy_check).
// Fortran: InputNew.f90 ReadInput
void require_low_z_absorber(const JsonReader& in, const InputParameters& p, const LowZAbsorberKeys& keys,
                            const LowZAbsorberInput& absorber, LowZEnergyCheck energy_check) {
  const std::string& start_key = keys.start;
  const std::string& end_key = keys.end;
  if (!absorber.start && !absorber.end && !absorber.energy && !absorber.factor) return;  // off
  if (!absorber.start || !absorber.end) {
    const std::string& missing = absorber.start ? end_key : start_key;
    throw InputError(missing, missing + " is missing: a low-Z absorber needs " + start_key + " and " + end_key +
                                  "; give Start, End and one of Energy/Factor, or none of them");
  }
  const double start = *absorber.start;
  const double end = *absorber.end;
  if (start > end)
    throw InputError(start_key, std::format("{} > {} ({} > {} bohr): the absorber would be empty; use {} < {}",
                                            start_key, end_key, start, end, start_key, end_key));
  if (start == end)
    throw InputError(start_key, std::format("{} = {} ({} bohr): the absorber needs a positive length; use {} < {}",
                                            start_key, end_key, start, start_key, end_key));
  if (start < p.z_start)
    throw InputError(start_key,
                     std::format("{} was set smaller than ZStart ({} < {} bohr)", start_key, start, p.z_start));
  if (end > p.z_analysis)
    throw InputError(end_key, std::format("{} was set higher than Zana ({} > {} bohr)", end_key, end, p.z_analysis));
  require_energy_or_factor(in, keys.energy, keys.factor);
  if (!absorber.energy) return;
  if (energy_check == LowZEnergyCheck::below_zero_tolerant && fortran_compare::rlt(*absorber.energy, 0.0))
    throw InputError(keys.energy, std::format("{} < 0 ({} eV)", keys.energy, *absorber.energy));
  if (energy_check == LowZEnergyCheck::at_most_zero_exact && *absorber.energy <= 0.0)
    throw InputError(keys.energy, std::format("{} <= 0 ({} eV)", keys.energy, *absorber.energy));
}

// The SCM keys (SCM D1, D7, D12) and the inputs SCM rejects (SCM D2, D13), checked here since the
// potential is built before validate_input; ScmCrpPotential checks the files. Fortran: InputNew.f90 ReadInput
void check_scm_keys(const JsonReader& in, const InputParameters& p, bool scm) {
  if (!scm) {
    for (const std::string key :
         {"DistortedPESMode", "SCMParFilepath", "PosFilepath", "PosFileSlabNum", "EnableSurfExpan", "SCMCutoff"})
      if (in.contains(key)) throw InputError(key, key + " is only used with SystemID CRPDistrtSurface");
    return;
  }
  // SCM D7: the Fortran stops for every other mode too ("Unknown mode for distorted PES").
  if (p.scm.mode != 1)
    throw InputError("DistortedPESMode", std::format("DistortedPESMode = {}: only mode 1 (SCM) exists", p.scm.mode));
  if (p.scm.parameter_file.empty())
    throw InputError("SCMParFilepath",
                     "SystemID CRPDistrtSurface needs SCMParFilepath (the SCM parameter file, e.g. params.dat); "
                     "there is no default");
  if (p.scm.position_file.empty())
    throw InputError("PosFilepath",
                     "SystemID CRPDistrtSurface needs PosFilepath (the slab position file); there is no default");
  if (p.use_symmetry)
    throw InputError("UseSymmetry",
                     "UseSymmetry = true is not supported with SystemID CRPDistrtSurface: the distorted slab "
                     "breaks the symmetry of the CRP data set");
  if (!p.homonuclear)
    throw InputError("HomoNuc",
                     "HomoNuc = false is not supported with SystemID CRPDistrtSurface: the SCM correction puts "
                     "the two atoms symmetrically about the grid point, the centre of mass only for equal masses");
}

// The ERROR calls of the Fortran reader. Fortran: InputNew.f90 ReadInput
void check_while_reading(const JsonReader& in, const InputParameters& p) {
  using fortran_compare::rlt;

  if (p.projection_operator == 0) throw InputError("ProjOp", "ProjOp = 0 is not supported anymore.");
  // ProjOp = 1 (merge the specular wave into the scattering grid once the norm beyond the
  // scattering grid drops below tolsp) is a legacy option of the Fortran code; not ported.
  if (p.projection_operator == 1)
    throw InputError("ProjOp", "ProjOp = 1 is a legacy option and not supported; use ProjOp = 2.");

  // The CRP data set: required by the CRP PES and by the SCM PES built on it, meaningless for any other.
  const bool scm = fortran_compare::seq(p.system_id, "CRPDistrtSurface");
  const bool crp = scm || fortran_compare::seq(p.system_id, "CRPlibrary");
  if (crp && p.crp_dataset.empty())
    throw InputError("CRPlibDataSet",
                     "SystemID " + p.system_id + " needs CRPlibDataSet (the directory of the CRP data set)");
  if (!crp && in.contains("CRPlibDataSet"))
    throw InputError("CRPlibDataSet", "CRPlibDataSet is only used with SystemID CRPlibrary or CRPDistrtSurface");
  check_scm_keys(in, p, scm);

  if (in.contains("PESMorphingMode") && !p.morphing.enabled())
    throw InputError("PESMorphingMode", "PESMorphingMode is only used with PESMorphing (the terms of the morphing)");

  if (p.do_flux_analysis) {
    for (const std::string key : {"rFluxAnalysis", "EMinFluxAna", "EMaxFluxAna", "DeltaEFluxAna"})
      if (!in.contains(key)) throw InputError(key, key + " must be present");
  }

  const std::pair<std::string, std::string> cap_keys[] = {
      {"ZOptEnergy", "ZOptFactor"}, {"ROptEnergy", "ROptFactor"}, {"ZSpOptEnergy", "ZSpOptFactor"}};
  for (const auto& [energy, factor] : cap_keys) require_energy_or_factor(in, energy, factor);
  // An exact <= 0, as the Fortran since r1718 (absorber D1 is resolved for these three keys).
  if (p.z_opt_energy && *p.z_opt_energy <= 0.0) throw InputError("ZOptEnergy", "ZOptEnergy <= 0.");
  if (p.r_opt_energy && *p.r_opt_energy <= 0.0) throw InputError("ROptEnergy", "ROptEnergy <= 0.");
  if (p.zsp_opt_energy && *p.zsp_opt_energy <= 0.0) throw InputError("ZSpOptEnergy", "ZSpOptEnergy <= 0.");
  require_low_z_absorber(in, p, scattering_low_z_keys, p.z_opt_low, LowZEnergyCheck::below_zero_tolerant);
  require_low_z_absorber(in, p, specular_low_z_keys, p.zsp_opt_low, LowZEnergyCheck::at_most_zero_exact);

  if (p.z_analysis_specular) {
    const double z_ana_sp = *p.z_analysis_specular;
    if (p.dynamical_zsp_analysis) throw InputError("ZAnaSp", "ZAnaSp can only be used with DynamZSpAna set to FALSE");
    if (z_ana_sp > p.zsp_opt_start) throw InputError("ZAnaSp", "ZAnaSp was set > ZSpOptStart");
    if (z_ana_sp < p.z0) throw InputError("ZAnaSp", "ZAnaSp was set < Z0");
  }
}

}  // namespace

InputParameters parse_input(const Json& json) {
  if (!json.is_object()) throw InputError("", "the input must be a JSON object");

  JsonReader in(json);
  InputParameters p;
  reject_unsupported_keys(in);
  read_required_keys(in, p);
  read_optional_keys(in, p);
  in.check_no_unknown_keys();
  check_while_reading(in, p);

  // A negative MJMax means: equal to JMax. Fortran: InputNew.f90 ReadInput
  if (p.mj_max < 0) p.mj_max = p.j_max;
  return p;
}

Json parse_input_text(std::istream& text, const std::string& source) {
  try {
    return Json::parse(text, DuplicateKeyCheck(source), true, /*ignore_comments=*/true);
  } catch (const Json::exception& e) {  // a syntax error, or a number that overflows a double
    throw InputError("", "invalid JSON in '" + source + "': " + e.what());
  }
}

InputParameters read_input_file(const std::filesystem::path& path) {
  std::ifstream file(path);
  if (!file) throw InputError("", "cannot open input file '" + path.string() + "'");
  return parse_input(parse_input_text(file, path.string()));
}

}  // namespace spodvr
