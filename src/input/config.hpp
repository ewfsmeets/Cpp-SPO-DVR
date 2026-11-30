#pragma once

#include <array>
#include <optional>
#include <string>
#include <vector>

#include "input/wave_packet_params.hpp"
#include "potential/potential.hpp"

namespace spodvr {

// An optical potential at the low end of a Z grid (upstream 5.24): strongest at start, zero at
// end. Off unless start and end are given (the reader rejects incomplete sets, low-Z D3).
// Fortran: InputNew.f90 ReadInput (zsplmilow, zsplmalow, ZOptLowEnergy, vabszblow; ssplmilow, …)
struct LowZAbsorberInput {
  std::optional<double> start;   // …LowStart (bohr). Fortran: zsplmilow / ssplmilow
  std::optional<double> end;     // …LowEnd (bohr). Fortran: zsplmalow / ssplmalow
  std::optional<double> energy;  // …LowEnergy (eV). Fortran: ZOptLowEnergy / ZSpOptLowEnergy
  std::optional<double> factor;  // …LowFactor (hartree). Fortran: vabszblow / vabssblow

  [[nodiscard]] bool enabled() const { return start.has_value() && end.has_value(); }
};

// The SCM distorted-surface correction (SystemID CRPDistrtSurface, upstream 5.24). Defaults are the
// Fortran's (globaldata.f90), except that the two paths are required (SCM D12); paths are relative
// to the working directory. Fortran: InputNew.f90 ReadInput (DistPESMode, ParamFile, SlabPosFile,
// SurfNumb, EnabSCMExpan, SCMCutoff)
struct ScmInput {
  int mode = 1;                 // DistortedPESMode / DistPESMode: 1 = SCM, the only mode (SCM D7)
  std::string parameter_file;   // SCMParFilepath / ParamFile: the pair-function parameters (params.dat)
  std::string position_file;    // PosFilepath / SlabPosFile: the slab position file (snapshots)
  int configuration = 1;        // PosFileSlabNum / SurfNumb: the snapshot used, 1-based
  bool rescale = true;          // EnableSurfExpan / EnabSCMExpan: lattice constants a = a_T, CRP at (u/s, v/s)
  double cutoff = 16.0;         // SCMCutoff (bohr): slab atoms farther from the origin are left out
};

// One term of the PES morphing (PESMorphing, docs/pes_morphing.md): the expansion coefficient of V with
// diffraction indices (n, m) and spherical harmonic (J, mJ), and the Gaussian weights in Z and r around it.
// Fields and units are those of one line of the Fortran file pesmorphparameters.dat.
// Fortran: Potential.f90 MorphPotential (n, m, J, mJ, maxZ, wdthZ, maxR, wdthR, cons, eps)
struct PesMorphTerm {
  int n = 0;               // n: diffraction index along the first lattice vector, 0 <= n <= nX/2 - 1
  int m = 0;               // m: diffraction index along the second lattice vector, 0 <= m <= nY/2 - 1
  int j = 0;               // J: degree of the spherical harmonic, 0 <= J <= JMax
  int mj = 0;              // mJ: its order, 0 <= mJ <= J
  double z_centre = 0.0;   // maxZ (bohr): centre of the Gaussian weight in Z
  double z_width = 1.0;    // wdthZ (bohr): its width (standard deviation)
  double r_centre = 0.0;   // maxR (bohr): centre of the Gaussian weight in r
  double r_width = 1.0;    // wdthR (bohr): its width
  double cons = 0.0;       // cons (bohr²): the coefficient is multiplied by 1 + cons·W
  double eps = 0.0;        // eps (hartree·bohr²): eps·W is added to the coefficient

  bool operator==(const PesMorphTerm&) const = default;
};

// How the morphing is applied (PESMorphingMode). fortran: as Potential.f90 MorphPotential, physics Q3
// included (the round trip projects all of V; cons repeats for zero indices). corrected: only the change
// of the chosen coefficients is added to V, cons once per coefficient (morph D3).
enum class PesMorphMode { fortran, corrected };

// PES morphing (C++ keys; the Fortran switches it on by the file pesmorphparameters.dat, morph D1).
// Off when the list of terms is empty.
struct PesMorphingInput {
  std::vector<PesMorphTerm> terms;            // PESMorphing
  PesMorphMode mode = PesMorphMode::fortran;  // PESMorphingMode: "Fortran" (default) | "Corrected"

  [[nodiscard]] bool enabled() const { return !terms.empty(); }
};

// What identifies an SCM run beyond its keys, from its two files (restart parameters, analysis.json).
// The atom positions enter through their statistics (scm_diagnostics.hpp slab_statistics).
struct ScmIdentity {
  std::string slab_tag;                                // first field of line 1. Fortran: SlabFileTag
  int position_file_version = 0;                       // Fortran: PosFileVersion
  double slab_lattice_constant = 0.0;                  // a_T (bohr). Fortran: DistLatticeConstant
  int slab_atoms = 0;                                  // the atoms of layers 1–2 that ΔV uses
  double rms_displacement = 0.0;                       // bohr, of those atoms
  std::array<double, 3> top_layer_shift{};             // bohr: the mean displacement (x, y, z) of layer 1
  double highest_atom = 0.0;                           // bohr: the largest distorted z
  std::array<std::array<double, 18>, 2> parameters{};  // P1–P18 of layers 1 and 2 (params.dat)
};

// A named point of the surface unit cell for the plot data (PlotSites, C++ only): fractional coordinates along
// the two lattice vectors, which must lie on a grid point (validate_outputs.cpp).
struct PlotSite {
  std::string name;
  double x = 0.0;  // fraction of the first lattice vector (alat)
  double y = 0.0;  // fraction of the second lattice vector (blat)
};

// The input parameters as read from the JSON input file, in input units (bohr, eV, amu, a.u. of
// time, degrees). Defaults are those of the Fortran code (globaldata.f90 SetupGlobalDataModule);
// keys that the Fortran code requires have no meaningful default here and must be present.
// The comment after each member gives the JSON key and the Fortran variable.
struct InputParameters {
  // --- general --------------------------------------------------------------------------
  std::string title = "SPO-DVR REACTIVE SCATTERING CALCULATION.";  // Title / title
  std::string system_id;                                           // SystemID / systemID
  bool new_calculation = true;                                     // NewCalc / newcalc
  bool z_dof = false;                                              // ZDoF
  bool r_dof = false;                                              // RDoF
  bool x_dof = false;                                              // XDoF
  bool y_dof = false;                                              // YDoF
  bool theta_dof = false;                                          // ThetaDoF
  bool phi_dof = false;                                            // PhiDoF

  // --- molecule ---------------------------------------------------------------------------
  double mass1 = 1.0078;      // Mass1 / amass1 (amu)
  double mass2 = 1.0078;      // Mass2 / amass2 (amu)
  bool homonuclear = true;    // HomoNuc / lhomo

  // --- grids ------------------------------------------------------------------------------
  double z_start = -1.0;      // ZStart / zmin
  double dz = 0.25;           // dZ / delz
  int nz = 56;                // nZ / nz
  int nz_specular = 80;       // nZSpecular / nzsp
  double r_start = 0.4;       // RStart / rmin
  double dr = 0.25;           // dR / delr
  int nr = 32;                // nR / nr
  int nx = 4;                 // nX / nx
  int ny = 4;                 // nY / ny
  int j_max = 6;              // JMax / jmaxw
  int mj_max = -1;            // MJMax / mjmaxw (a negative value is replaced by JMax on reading)

  int projection_operator = 2;  // ProjOp / nproj

  // --- propagation ------------------------------------------------------------------------
  double t_start = 0.0;       // tStart / starttime
  double t_end = 1000.0;      // tEnd / tottym
  double time_step = 10.0;    // dtStep / dtlan
  int n_steps = 100;          // nStep / nstep

  // --- analysis ---------------------------------------------------------------------------
  bool only_analysis = false;           // onlyAnalysis
  bool also_analysis = false;           // alsoAnalysis
  double dt_analysis = 50.0;            // dtAna / dtAnalysis
  bool dynamical_zsp_analysis = true;   // DynamZSpAna / dynamicalZSpAna
  double dt_averages = 50.0;            // dtAve / dtAverages
  double z_analysis = 7.0;              // Zana / ZAnalysis
  std::optional<int> j_analysis;        // JAna / jana (absent: determined by the program)
  std::optional<int> v_analysis;        // VAna / nviba (absent: determined by the program)
  std::optional<int> diffraction_order_analysis;  // DifOrdAna / mdifa (absent: all open orders)
  int n_energies = 41;                  // NrOfEs / nenrgy
  std::optional<double> z_analysis_specular;  // ZAnaSp / ZAnalysisSp

  // --- flux analysis ----------------------------------------------------------------------
  bool do_flux_analysis = false;        // doFluxAnalysis
  double r_flux_analysis = 0.0;         // rFluxAnalysis (required if doFluxAnalysis)
  double e_min_flux_analysis = 0.0;     // EMinFluxAna (required if doFluxAnalysis)
  double e_max_flux_analysis = 0.0;     // EMaxFluxAna (required if doFluxAnalysis)
  double delta_e_flux_analysis = 0.0;   // DeltaEFluxAna (required if doFluxAnalysis)

  // --- initial wave packet and state ------------------------------------------------------
  double e_min_wave_packet = 0.15;      // EMinWP (eV)
  double e_max_wave_packet = 0.55;      // EMaxWP (eV)
  double z0 = 10.0;                     // Z0 / z0
  int v_in = 0;                         // VIn / vin
  int j_in = 0;                         // JIn / jin
  int mj_in = 0;                        // MJIn / mjin
  double e_parallel = 0.0;              // EParallel / epar (eV)
  double phi_parallel = 0.0;            // PhiParallel / phipar (degrees)

  // --- potential --------------------------------------------------------------------------
  bool only_potential = false;          // Potential / onlyPotential
  bool impose_v_min = false;            // ImposeVMin / lvmin
  double v_min = -5.5;                  // VMin / vmin (eV)
  bool impose_v_max = false;            // ImposeVMax / lvmax
  double v_max = 10.0;                  // VMax / vmax (eV)
  bool use_switching = false;           // UseSwitching / lswitch
  double z_min_switch = 6.0;            // ZminSwitch / zmin_switch
  double z_max_switch = 8.0;            // ZmaxSwitch / zmax_switch
  // write2DPES: the run writes V(r, Z) of the PES at one fixed (x, y, theta, phi) and stops (pes_cut_2d.dat)
  bool write_2d_pes = false;            // write2DPES / write2DPES
  double x_2d_pes = 0.0;                // x2DPES / x2DPES (bohr, along the first lattice vector)
  double y_2d_pes = 0.0;                // y2DPES / y2DPES (bohr, along the second lattice vector)
  double theta_2d_pes = 90.0;           // theta2DPES / theta2DPES (degrees)
  double phi_2d_pes = 0.0;              // phi2DPES / phi2DPES (degrees)
  bool use_symmetry = false;            // UseSymmetry / usePotSymmetry: V on the symmetry-reduced (x, y) grid
  bool phis_optimal = false;            // nPhisOptimal: nphi a multiple of the point group's multiple
  double symmetry_tolerance = 1e-5;     // SymmetryTolerance (eV): allowed asymmetry of the PES (C++ only)
  // CRPlibDataSet: directory of the CRP data set (SystemID CRPlibrary or CRPDistrtSurface), relative
  // to the working directory
  std::string crp_dataset;

  // --- SCM correction (SystemID CRPDistrtSurface: CRPlibDataSet plus these) ---------------
  ScmInput scm;

  // --- PES morphing (PESMorphing, PESMorphingMode; docs/pes_morphing.md) ------------------
  PesMorphingInput morphing;

  // --- complex absorbing potentials (exactly one of energy / factor per CAP) --------------
  double z_opt_start = 7.0;             // ZOptStart / zsplmi
  double z_opt_end = 11.25;             // ZOptEnd / zsplma
  std::optional<double> z_opt_energy;   // ZOptEnergy (eV)
  std::optional<double> z_opt_factor;   // ZOptFactor / vabszb (hartree)
  double r_opt_start = 4.15;            // ROptStart / rsplmi
  double r_opt_end = 8.15;              // ROptEnd / rsplma
  std::optional<double> r_opt_energy;   // ROptEnergy (eV)
  std::optional<double> r_opt_factor;   // ROptFactor / vabsrb (hartree)
  double zsp_opt_start = 13.0;          // ZSpOptStart / ssplmi
  double zsp_opt_end = 18.0;            // ZSpOptEnd / ssplma
  std::optional<double> zsp_opt_energy;  // ZSpOptEnergy (eV)
  std::optional<double> zsp_opt_factor;  // ZSpOptFactor / vabssb (hartree)
  LowZAbsorberInput z_opt_low;          // ZOptLowStart, ZOptLowEnd, ZOptLowEnergy | ZOptLowFactor
  LowZAbsorberInput zsp_opt_low;        // ZSpOptLow…: the same on the specular grid

  // --- output -----------------------------------------------------------------------------
  bool write_s_matrix = false;          // writeSMatrix / lwrit3
  bool write_probabilities = true;      // writeProbs / lwri25
  bool write_rd_probabilities = true;   // writeRDProbs / lwdiro
  bool do_dump = false;                 // DoDump
  bool full_s_matrix = false;           // FullSMatrix

  // --- checkpoint / restart (C++ only) -----------------------------------------------------
  std::string restart_dir;                 // RestartDir: checkpoint of the run to continue (NewCalc = false)
  std::string restart_format = "native";   // RestartFormat: native | fortran (fort.8 + fort.22)
  std::string checkpoint_format = "native";  // CheckpointFormat: native | fortran | both

  // --- plot data (C++ only; output switches, not restart parameters; docs/output_files.md) ------
  bool write_densities = false;  // writeDensities: densities/, the probability per (Z, r) cell every dtAve
  bool write_potential = false;  // writePotential: potential/, the run's potential on its grid at set-up
  std::vector<PlotSite> plot_sites;  // PlotSites: named (x, y) grid points for the plot data
  std::optional<double> dt_frames;   // dtFrames (a.u.): frames/, reductions of psi every dtFrames (C++ only)
  bool norm_budget = false;  // NormBudget: norm_budget/, what each absorber removes per analysis step (C++ only)
  std::vector<std::string> frame_extras;  // FrameExtras: the optional datasets of frames/ (C++ only)
  // EnergyResolvedSites, EnergyResolvedEnergies (C++ only; each requires the other): the energy-resolved sums of the
  // wave packet at these PlotSites (names) and collision energies (eV), energy_resolved/.
  std::vector<std::string> energy_resolved_sites;
  std::vector<double> energy_resolved_energies;

  // --- tolerances -------------------------------------------------------------------------
  double tol_specular = 0.0;            // TolSp / tolsp (required: no Fortran default)
};

// An absorber whose reduced length L/λ lies outside the Vibok & Balint-Kurti table (its strength
// is the value at the table's nearer end) or exactly at its first point (strength 0, absorber D2).
// The set-up report prints a warning for it.
// Fortran: MyFunctions.f90 getACoeffOptPotential (ShowWarning "extrapolating; reduced length …")
struct AbsorberTableWarning {
  std::string energy_key;    // the absorber's energy key, e.g. "ROptEnergy"
  double reduced_length;     // L/λ at that energy
  AbsorberTableRange range;  // below (L/λ < 1), above (L/λ > 15) or at_first_point (L/λ = 1)
};

// Quantities derived from the input. Fortran: InputNew.f90 ProcessInput and the scalar part of
// Setup.f90 MiscellaneousSetup. Atomic units unless stated otherwise.
struct DerivedParameters {
  SystemParameters system;          // from the PES (Fortran: setupParametersH2SurfaceSystem)
  std::optional<ScmIdentity> scm;   // SystemID CRPDistrtSurface only
  double z_asymptotic_unswitched;   // Fortran: zasymp_unswitched
  double z_asymptotic;              // = ZmaxSwitch if switching is used. Fortran: zasymp

  int run_mode;                     // 0 new, 1 restart, 2 analysis only, 6 potential only. Fortran: nread
  // MJMax used for the angular grid and rotational basis: MJMax < 1 means JMax (so MJMax = 0
  // also means JMax; a Fortran quirk that is kept). Fortran: setupdvr.f90 / transform.f90
  int mj_max_basis;
  // nphi must be a multiple of this: the point group's multiple with UseSymmetry and nPhisOptimal,
  // else 1. Fortran: getCxvNumPhisSmallestMultiple (SetupDVRProj argument)
  int phi_points_multiple;
  int v_in_index;                   // vin + 1. Fortran: nvin

  double total_mass;                // Fortran: rmass / totmass (m_e)
  double reduced_mass;              // Fortran: rdmass (m_e)
  double rotational_constant;       // Fortran: rotcon (hartree; 59.304 cm^-1); unused, as in the Fortran

  double z_opt_factor;              // Fortran: vabszb
  double r_opt_factor;              // Fortran: vabsrb
  double zsp_opt_factor;            // Fortran: vabssb
  double z_opt_low_factor;          // 0 without a low-Z absorber. Fortran: vabszblow
  double zsp_opt_low_factor;        // 0 without a low-Z absorber. Fortran: vabssblow
  int optical_potential_power;      // Fortran: nabpow
  // Absorbers given by an energy whose L/λ is not inside the strength table, in the Fortran's
  // order (ProcessInput: ZOpt, ZOptLow, ROpt, ZSpOpt, ZSpOptLow).
  std::vector<AbsorberTableWarning> absorber_table_warnings;
  // The warnings of the PESMorphing terms (cons < -1, eps < -1, odd J of a homonuclear molecule), printed by
  // the set-up report. Fortran: Potential.f90 MorphPotential (WARN)
  std::vector<std::string> morphing_warnings;

  double dx;                        // Fortran: delx
  double dy;                        // Fortran: dely

  double translational_energy;      // eV. Fortran: enrgy
  double wave_packet_alpha;         // Fortran: alfwv
  double theta_incidence;           // rad. Fortran: thtai (after conversion in Setup)
  double phi_incidence;             // rad. Fortran: phii (after conversion in Setup)
  double analysis_energy_start;     // eV. Fortran: enrgi
  double analysis_energy_step;      // eV. Fortran: denrgy

  int steps_per_analysis;           // Fortran: nanspo
  int analyses_per_average;         // Fortran: nave
  int analyses_per_frame = 0;       // dtFrames / dtAna (nint); 0 without frames (C++ only)
  bool fixed_z_analysis_specular;   // Fortran: FixedZAnalysisSpec

  // Setup.f90 MiscellaneousSetup
  double delta_kx;                  // reciprocal lattice spacing. Fortran: delkx
  double delta_ky;                  // Fortran: delky
  double k_total;                   // Fortran: rkt
  double kx;                        // initial momentum, reciprocal coordinates. Fortran: rkx
  double ky;                        // Fortran: rky
  double kz;                        // Fortran: rkz
  double unit_cell_area;            // Fortran: surfun
  double unit_cell_norm;            // Fortran: uclnrm
  double xy_volume_element;         // Fortran: facun
  double xyz_volume_element;        // Fortran: facn3d
  double v_min;                     // hartree. Fortran: vmin (after conversion)
  double v_max;                     // hartree. Fortran: vmax (after conversion)
  double analysis_time_step;        // Fortran: deltat
  double max_analysis_energy;       // eV. Fortran: etomax
  double confidence_e_min;          // eV. Fortran: ectmin
  double confidence_e_max;          // eV. Fortran: ectmax
};

// The complete, validated and processed configuration (immutable once built).
struct Config {
  InputParameters input;
  DerivedParameters derived;
};

}  // namespace spodvr
