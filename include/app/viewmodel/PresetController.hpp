/**
 * @file PresetController.hpp
 * @brief Preset management logic.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "app/core/AppOptions.hpp"
#include "app/services/PresetManager.hpp"

#include <string>
#include <vector>

class AppWindow;

namespace correlation::app {

class AppController;

/**
 * @class PresetController
 * @brief Manages parameter presets and material type configurations.
 */
class PresetController {
public:
  /**
   * @brief Constructs the PresetController with injected options.
   * @param[in,out] window Reference to the UI window.
   * @param[in,out] options Reference to program options.
   * @param[in,out] controller Reference to the main AppController.
   */
  PresetController(::AppWindow &window, ProgramOptions &options, AppController &controller);

  ~PresetController() = default;
  PresetController(const PresetController &) = delete;
  PresetController &operator=(const PresetController &) = delete;
  PresetController(PresetController &&) = delete;
  PresetController &operator=(PresetController &&) = delete;

  /**
   * @brief Loads a preset configuration by UI index.
   * @param[in] index Target index in the preset list.
   */
  void handleLoadPreset(int index);

  /**
   * @brief Saves the current UI configuration as a named preset.
   * @param[in] name Descriptive preset identifier string.
   */
  void handleSavePreset(const std::string &name);

  /**
   * @brief Deletes a saved preset by UI index.
   * @param[in] index Target index in the preset list.
   */
  void handleDeletePreset(int index);

  /**
   * @brief Deletes the currently selected user-saved profile in the unified dropdown.
   */
  void handleDeleteSelectedProfile();

  /**
   * @brief Refreshes the unified Analysis Profile dropdown model (general + domain + user presets).
   */
  void refreshPresetList();

  /**
   * @brief Applies a profile by its unified dropdown index.
   * @param[in] index Unified index (0: General Amorphous, 1: General Liquid, 2..N+1: Domain
   * templates, N+2..: User-saved presets).
   */
  void handleSelectProfile(int index);

  /**
   * @brief Applies default parameters when material type changes (e.g., auto-detection on load).
   * @param[in] type Selected material type enum/index (0: Amorphous, 1: Liquid, 2: Crystalline).
   */
  void handleMaterialTypeChanged(int type);

  /**
   * @brief Initializes the unified profile list in the UI.
   */
  void initDomainPresets();

  /**
   * @brief Applies a scientific domain preset by ID.
   * @param[in] preset_id Domain preset ID.
   */
  void handleApplyDomainPreset(int preset_id);

private:
  void applyGeneralRegime(int material_type, int profile_index);
  void updateProfileState(int profile_index, bool is_user, int material_type, real_t r_bin_width,
                          bool clamped_for_cell) const;

  ::AppWindow &window_;
  ProgramOptions &options_;
  AppController &controller_;

  std::vector<Preset> presets_;
};

} // namespace correlation::app
