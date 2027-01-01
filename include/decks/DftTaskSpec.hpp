/**
 * @file DftTaskSpec.hpp
 * @brief Code-agnostic DFT calculation specification with per-code typed extensions
 *        and raw keyword override maps for CASTEP, VASP, Quantum ESPRESSO, and DMol3.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <array>
#include <cstdint>
#include <expected>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::decks {

/**
 * @brief Target DFT simulation engine.
 */
enum class DftCode : std::uint8_t {
  CASTEP,
  VASP,
  QuantumEspresso,
  DMol3,
};

/**
 * @brief High-level scientific calculation task.
 */
enum class DftTaskType : std::uint8_t {
  SinglePoint,
  Relax,
  CellRelax,
  BandStructure,
  Dos,
  Phonon,
  AIMD,
  Elastic,
  TransitionState,
};

/**
 * @brief Exchange-correlation functional selection.
 */
enum class XcFunctional : std::uint8_t {
  LDA,
  PBE,
  PBEsol,
  RPBE,
  BLYP,
  SCAN,
  R2SCAN,
  HSE06,
  PBE0,
  B3LYP,
};

/**
 * @brief Van der Waals dispersion correction scheme.
 */
enum class DispersionCorrection : std::uint8_t {
  None,
  D2,
  D3Zero,
  D3BJ,
  D4,
  TS,
  MBD,
};

/**
 * @brief Electronic spin and relativistic coupling treatment.
 */
enum class SpinMode : std::uint8_t {
  NonPolarized,
  Collinear,
  NonCollinear,
  SpinOrbit,
};

/**
 * @brief Electronic occupation smearing scheme.
 */
enum class SmearingType : std::uint8_t {
  Gaussian,
  MethfesselPaxton,
  MarzariVanderbilt,
  FermiDirac,
  Tetrahedron,
};

/**
 * @brief Implicit solvation model selection.
 */
enum class SolvationModel : std::uint8_t {
  None,
  ImplicitWater,
  ImplicitCustom,
};

/**
 * @brief Per-species DFT+U (Dudarev / Liechtenstein) correction parameters.
 */
struct HubbardUSpec {
  std::string species;
  int angular_momentum_l{2}; ///< 0=s, 1=p, 2=d, 3=f.
  double u_ev{0.0};
  double j_ev{0.0};
};

/**
 * @brief Per-atom Cartesian degree-of-freedom flags (true = movable, false = fixed).
 */
struct SelectiveDynamics {
  std::vector<std::array<bool, 3>> movable_flags;

  /**
   * @brief Returns true if any per-atom selective dynamics flags are configured.
   */
  [[nodiscard]] bool enabled() const noexcept { return !movable_flags.empty(); }
};

/**
 * @brief CASTEP-specific extension parameters and raw keyword escape hatches.
 */
struct CastepExt {
  std::string elec_method{"density_mixing"};
  double perc_extra_bands{20.0};
  bool write_formatted_density{false};
  bool write_bib{false};
  std::string opt_strategy{"default"};
  double symprec{1e-4};
  std::map<std::string, std::string> raw_param_overrides;
  std::map<std::string, std::string> raw_cell_overrides;
};

/**
 * @brief VASP-specific extension parameters and raw INCAR escape hatch.
 */
struct VaspExt {
  std::string algo{"Normal"};
  std::string lreal{"Auto"};
  std::string prec{"Accurate"};
  bool write_chgcar{false};
  bool write_locpot{false};
  bool write_elfcar{false};
  bool write_wavecar{false};
  int lorbit{11};
  std::map<std::string, std::string> raw_incar_overrides;
};

/**
 * @brief Quantum ESPRESSO-specific extension parameters and namelist overrides.
 */
struct QeExt {
  double ecutrho_ratio{8.0}; ///< Charge density cutoff ratio ecutrho / ecutwfc.
  double mixing_beta{0.7};
  double conv_thr_ry{1e-8};
  std::string pseudo_dir{"./pseudo"};
  std::string outdir{"./out"};
  std::string prefix{"pwscf"};
  std::string pp_set{"sssp_efficiency"};
  std::map<std::string, std::string> raw_control_overrides;
  std::map<std::string, std::string> raw_system_overrides;
  std::map<std::string, std::string> raw_electrons_overrides;
};

/**
 * @brief DMol3-specific extension parameters and raw .input escape hatch.
 */
struct DmolExt {
  std::string basis_set{"dnp"};         ///< min, dn, dnd, dnp, tnp.
  std::string core_treatment{"all"};    ///< all, ecp, dspp, vpsr.
  std::string integration_grid{"fine"}; ///< coarse, medium, fine, xfine.
  std::string multipole_order{"octupole"};
  int max_scf_cycles{200};
  std::map<std::string, std::string> raw_input_overrides;
};

/**
 * @brief Layered DFT task specification shared across CASTEP, VASP, QE, and DMol3.
 */
struct DftTaskSpec {
  DftCode code{DftCode::VASP};
  DftTaskType task{DftTaskType::SinglePoint};
  std::string seed_name{"structure"};

  XcFunctional xc{XcFunctional::PBE};
  DispersionCorrection dispersion{DispersionCorrection::None};
  SpinMode spin{SpinMode::NonPolarized};
  std::map<std::string, double> initial_magmoms;
  std::vector<HubbardUSpec> hubbard_u;

  double cutoff_energy_ev{520.0};
  double kpoint_spacing_inv_a{0.04};
  bool gamma_only{false};
  SmearingType smearing{SmearingType::Gaussian};
  double smearing_width_ev{0.05};

  double scf_energy_tol_ev{1e-6};
  double force_tol_ev_a{0.02};
  double stress_tol_gpa{0.1};
  int max_ionic_steps{100};
  bool calculate_stress{true};

  SolvationModel solvation{SolvationModel::None};
  double dielectric_constant{78.54};

  double md_temperature_k{300.0};
  double md_timestep_fs{1.0};
  int md_num_steps{1000};

  SelectiveDynamics selective_dynamics;

  CastepExt castep;
  VaspExt vasp;
  QeExt qe;
  DmolExt dmol;
};

/**
 * @brief Converts a DftCode enum to its canonical lowercase identifier.
 * @param[in] code Target DFT code.
 * @return Canonical string identifier.
 */
[[nodiscard]] std::string_view toString(DftCode code) noexcept;

/**
 * @brief Converts a DftTaskType enum to its canonical lowercase identifier.
 * @param[in] task Target calculation task.
 * @return Canonical string identifier.
 */
[[nodiscard]] std::string_view toString(DftTaskType task) noexcept;

/**
 * @brief Converts an XcFunctional enum to its canonical identifier.
 * @param[in] xc Exchange-correlation functional.
 * @return Canonical string identifier.
 */
[[nodiscard]] std::string_view toString(XcFunctional functional) noexcept;

/**
 * @brief Converts a DispersionCorrection enum to its canonical identifier.
 * @param[in] disp Dispersion correction scheme.
 * @return Canonical string identifier.
 */
[[nodiscard]] std::string_view toString(DispersionCorrection disp) noexcept;

/**
 * @brief Converts a SpinMode enum to its canonical identifier.
 * @param[in] spin Spin polarization mode.
 * @return Canonical string identifier.
 */
[[nodiscard]] std::string_view toString(SpinMode spin) noexcept;

/**
 * @brief Parses a case-insensitive DFT code name (e.g. "castep", "vasp", "qe", "dmol3").
 * @param[in] text Input string.
 * @return Parsed DftCode or error description.
 */
[[nodiscard]] std::expected<DftCode, std::string> parseDftCode(std::string_view text);

/**
 * @brief Parses a case-insensitive DFT task name (e.g. "singlepoint", "relax", "bands").
 * @param[in] text Input string.
 * @return Parsed DftTaskType or error description.
 */
[[nodiscard]] std::expected<DftTaskType, std::string> parseDftTaskType(std::string_view text);

/**
 * @brief Parses a case-insensitive XC functional name (e.g. "PBE", "HSE06", "r2SCAN").
 * @param[in] text Input string.
 * @return Parsed XcFunctional or error description.
 */
[[nodiscard]] std::expected<XcFunctional, std::string> parseXcFunctional(std::string_view text);

/**
 * @brief Returns true if the given XC functional is a hybrid functional.
 * @param[in] xc Exchange-correlation functional.
 * @return True for HSE06, PBE0, and B3LYP.
 */
[[nodiscard]] bool isHybridFunctional(XcFunctional functional) noexcept;

} // namespace correlation::decks
