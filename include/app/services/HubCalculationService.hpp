/**
 * @file HubCalculationService.hpp
 * @brief GUI-agnostic service backing the Calculation Hub (project parsing, electronic/phonon/
 *        thermo summaries, symmetry analysis, and CASTEP/LAMMPS input deck generation).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "results/CalculationResult.hpp"

#include <expected>
#include <filesystem>
#include <memory>
#include <string>

namespace correlation::app {

/**
 * @brief Formatted project summary displayed in the Calculation Hub panel.
 */
struct HubProjectSummary {
  bool has_result{false};
  std::string origin_label{"None"};
  std::string source_path;
  std::string converged_label{"—"};
  std::string total_energy_ev{"—"};
  std::string fermi_energy_ev{"—"};
  std::string band_gap_summary{"—"};
  std::string dos_summary{"—"};
  std::string fat_bands_summary{"—"};
  std::string phonon_summary{"—"};
  std::string dielectric_summary{"—"};
  std::string nmr_summary{"—"};
  std::string thermo_summary{"—"};
  std::string eos_summary{"—"};
  std::string work_function_summary{"—"};
  std::string status_message{"Open a VASP/CASTEP/LAMMPS/Cube run or generate an input deck."};
};

/**
 * @brief Parameters for generating an input deck from the Hub Deck Wizard.
 */
struct HubDeckRequest {
  int code_index{0};   ///< 0 = CASTEP, 1 = LAMMPS, 2 = VASP, 3 = QE, 4 = DMol3.
  int preset_index{0}; ///< Preset index within the selected code.
  int xc_index{0};     ///< 0 = PBE, 1 = PBEsol, 2 = SCAN, 3 = HSE06.
  int disp_index{0};   ///< 0 = None, 1 = D3-BJ, 2 = TS.
  bool spin_polarized{false};
  std::string seed_name{"run"};
  double cutoff_energy_ev{520.0};
  double kpoint_mp_spacing{0.04};
  double temperature_k{300.0};
  std::string dmol_basis{"dnp"};
};

/**
 * @brief Loaded calculation result paired with its formatted Hub summary.
 */
struct HubLoadedResult {
  HubProjectSummary summary;
  std::shared_ptr<results::CalculationResult> result;
};

/**
 * @brief Live pre-flight validation and snippet preview of a generated deck.
 */
struct HubDeckPreview {
  std::string preflight_summary;
  bool has_error{false};
  std::string preview_text;
  std::map<std::string, std::string> files;
};

/**
 * @brief Stateless service coordinating Hub parsing, analysis summaries, and deck generation.
 */
class HubCalculationService {
public:
  /**
   * @brief Parses a single calculation file or run directory and computes all available
   *        electronic, phonon, and thermodynamic summaries.
   * @param[in] path Path to a calculation output file (e.g. .castep, log.lammps) or run directory.
   * @return HubProjectSummary or an error string.
   */
  [[nodiscard]] static std::expected<HubProjectSummary, std::string>
  loadAndSummarize(const std::filesystem::path &path);

  /**
   * @brief Parses a calculation file or run directory and returns both the formatted summary
   *        and the full CalculationResult for 2D/3D post-processing visualization.
   */
  [[nodiscard]] static std::expected<HubLoadedResult, std::string>
  loadFullResult(const std::filesystem::path &path);

  /**
   * @brief Builds a HubProjectSummary directly from an already-parsed CalculationResult.
   * @param[in] result Parsed calculation result.
   * @return Formatted HubProjectSummary.
   */
  [[nodiscard]] static HubProjectSummary summarizeResult(const results::CalculationResult &result);

  /**
   * @brief Runs spglib symmetry analysis on a Cell and formats a compact human-readable label.
   * @param[in] cell Simulation cell.
   * @return Formatted string (e.g. "Fd-3m (#227), cubic") or an error string.
   */
  [[nodiscard]] static std::expected<std::string, std::string>
  summarizeSymmetry(const core::Cell &cell);

  /**
   * @brief Generates a CASTEP or LAMMPS input deck from a Cell and writes it to `output_dir`.
   * @param[in] cell Input structure.
   * @param[in] request Code, preset, and key parameters.
   * @param[in] output_dir Target directory where deck files are written.
   * @return Summary status message or an error string.
   */
  [[nodiscard]] static std::expected<HubDeckPreview, std::string>
  previewDeck(const core::Cell &cell, const HubDeckRequest &request);

  [[nodiscard]] static std::expected<std::string, std::string>
  generateDeck(const core::Cell &cell, const HubDeckRequest &request,
               const std::filesystem::path &output_dir);

  /**
   * @brief Scans strain subdirectories and fits an equation of state, returning a formatted
   * summary.
   */
  [[nodiscard]] static std::expected<std::string, std::string>
  fitEosDirectory(const std::filesystem::path &root_dir, int model_index = 0);

  /**
   * @brief Computes slab work function from a potential file (LOCPOT/.pot_fmt/.cube).
   */
  [[nodiscard]] static std::expected<std::string, std::string>
  computeWorkFunction(const std::filesystem::path &potential_path, size_t axis = 2U);
};

} // namespace correlation::app
