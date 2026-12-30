/**
 * @file ActiveLearningSelector.hpp
 * @brief Active-learning frame selector (MLIP uncertainty or structural FPS diversity) with
 *        VASP/CASTEP single-point deck export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Trajectory.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "mlip/MLIPInterface.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <filesystem>
#include <string>
#include <vector>

namespace correlation::simulation {

/**
 * @brief Strategy used to rank and select frames for DFT labeling.
 */
enum class SelectionStrategy : std::uint8_t {
  CommitteeUncertainty,  ///< Rank by MLIP energy/force committee variance (or max |F| fallback).
  StructuralDiversityFPS ///< Farthest-point sampling on radial pair-distance descriptors.
};

/**
 * @brief Target DFT code for exported active-learning single-point decks.
 */
enum class ActiveLearningDeckCode : std::uint8_t {
  VASP,
  CASTEP,
};

/**
 * @brief Options controlling ActiveLearningSelector::select and exportDecks.
 */
struct ActiveLearningOptions {
  SelectionStrategy strategy{SelectionStrategy::CommitteeUncertainty};
  std::size_t num_select{5U};
  double min_score_threshold{0.0};
  double descriptor_r_max{6.0};
  std::size_t descriptor_bins{32U};
  ActiveLearningDeckCode deck_code{ActiveLearningDeckCode::VASP};
  decks::VaspDeckSpec vasp_spec{};
  decks::CastepDeckSpec castep_spec{};
};

/**
 * @brief Metadata for a single frame selected by ActiveLearningSelector.
 */
struct SelectedFrame {
  std::size_t frame_index{0U};
  double score{0.0};
  double energy_variance{0.0};
  double max_force_variance{0.0};
};

/**
 * @brief Result returned by ActiveLearningSelector::select.
 */
struct ActiveLearningResult {
  std::vector<SelectedFrame> selected;
  std::vector<double> all_scores;
  core::Trajectory selected_trajectory;
};

/**
 * @class ActiveLearningSelector
 * @brief Selects high-uncertainty or structurally diverse frames and exports DFT input decks.
 */
class ActiveLearningSelector {
public:
  /**
   * @brief Ranks and selects frames from `trajectory`.
   * @param[in] trajectory Input MD/RMC trajectory.
   * @param[in] model MLIP model (required for CommitteeUncertainty; ignored for FPS).
   * @param[in] options Selection parameters.
   */
  [[nodiscard]] static std::expected<ActiveLearningResult, std::string>
  select(const core::Trajectory &trajectory, const mlip::MLIPInterface *model,
         const ActiveLearningOptions &options = {});

  /**
   * @brief Exports selected frames as `frame_XXXX/` VASP or CASTEP decks under `output_dir`.
   * @return List of created relative subdirectory names.
   */
  [[nodiscard]] static std::expected<std::vector<std::string>, std::string>
  exportDecks(const core::Trajectory &trajectory, const std::vector<SelectedFrame> &selected,
              const std::filesystem::path &output_dir, const ActiveLearningOptions &options = {});
};

} // namespace correlation::simulation
