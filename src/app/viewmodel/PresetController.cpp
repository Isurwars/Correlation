/**
 * @file PresetController.cpp
 * @brief Implementation of PresetController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PresetController.hpp"
#include "AppWindow.h"
#include "app/core/AppController.hpp"
#include "app/services/DomainPresetRegistry.hpp"
#include "app/services/InputValidator.hpp"
#include "app/services/PresetManager.hpp"
#include "core/Cell.hpp"

#include <array>
#include <format>

namespace correlation::app {

namespace {

constexpr int GENERAL_PROFILE_COUNT = 2; // 0: General Amorphous, 1: General Liquid

[[nodiscard]] int findDomainProfileIndex(DomainPresetId target_id) noexcept {
  const auto &domain_presets = DomainPresetRegistry::getPresets();
  for (size_t i = 0; i < domain_presets.size(); ++i) {
    if (domain_presets[i].id == target_id) {
      return GENERAL_PROFILE_COUNT + static_cast<int>(i);
    }
  }
  return 0;
}

} // namespace

PresetController::PresetController(::AppWindow &window, ProgramOptions &options,
                                   AppController &controller)
    : window_(window), options_(options), controller_(controller) {}

void PresetController::updateProfileState(int profile_index, bool is_user, int material_type,
                                          real_t r_bin_width, bool clamped_for_cell) const {
  const auto &panel = window_.global<AnalysisPanelState>();
  panel.set_selected_profile_index(profile_index);
  panel.set_selected_profile_is_user(is_user);

  std::string caption;
  if (material_type == 2) {
    caption = std::format("Regime: Crystalline · dr {:.3f} Å · allows r_max > L/2", r_bin_width);
  } else if (material_type == 1) {
    caption = std::format("Regime: Liquid · dr {:.3g} Å{}", r_bin_width,
                          clamped_for_cell ? " · clamped to L/2" : "");
  } else {
    caption = std::format("Regime: Amorphous · dr {:.3g} Å{}", r_bin_width,
                          clamped_for_cell ? " · clamped to L/2" : "");
  }
  panel.set_active_profile_caption(slint::SharedString(caption));
}

void PresetController::handleLoadPreset(int index) {
  if (index < 0 || static_cast<size_t>(index) >= presets_.size()) {
    return;
  }

  const Preset &preset = presets_[static_cast<size_t>(index)];

  // Update options
  const std::string input = options_.input_file;
  const std::string output = options_.output_file_base;
  options_ = preset.options;
  options_.input_file = input;
  options_.output_file_base = output;

  // Update UI components with the new options
  controller_.handleOptionstoUI();
  controller_.populateCalculatorGroups();
  controller_.updateActiveGroupFlags();
  static_cast<void>(controller_.getInputValidator()->validateInputs());

  const int domain_count = static_cast<int>(DomainPresetRegistry::getPresets().size());
  updateProfileState(GENERAL_PROFILE_COUNT + domain_count + index, true, options_.material_type,
                     options_.r_bin_width, false);

  window_.set_analysis_status_text(
      slint::SharedString(std::string("Loaded preset: ") + preset.name));
}

void PresetController::handleSavePreset(const std::string &name) {
  if (name.empty()) {
    return;
  }

  Preset preset;
  preset.name = name;
  preset.description = "Saved from Correlation UI";
  preset.options = controller_.handleOptionsfromUI();

  PresetManager::save(preset);

  window_.set_analysis_status_text(slint::SharedString(std::string("Saved preset: ") + name));
  refreshPresetList();

  // Select the newly saved preset in the unified dropdown
  const int domain_count = static_cast<int>(DomainPresetRegistry::getPresets().size());
  for (size_t i = 0; i < presets_.size(); ++i) {
    if (presets_[i].name == name) {
      updateProfileState(GENERAL_PROFILE_COUNT + domain_count + static_cast<int>(i), true,
                         preset.options.material_type, preset.options.r_bin_width, false);
      break;
    }
  }
}

void PresetController::handleDeletePreset(int index) {
  if (index < 0 || static_cast<size_t>(index) >= presets_.size()) {
    return;
  }

  const std::string name = presets_[static_cast<size_t>(index)].name;
  PresetManager::remove(name);

  window_.set_analysis_status_text(slint::SharedString(std::string("Deleted preset: ") + name));
  refreshPresetList();
  updateProfileState(0, false, options_.material_type, options_.r_bin_width, false);
}

void PresetController::handleDeleteSelectedProfile() {
  const int selected = window_.global<AnalysisPanelState>().get_selected_profile_index();
  const int user_offset =
      GENERAL_PROFILE_COUNT + static_cast<int>(DomainPresetRegistry::getPresets().size());
  if (selected >= user_offset) {
    handleDeletePreset(selected - user_offset);
  }
}

void PresetController::refreshPresetList() {
  presets_ = PresetManager::loadAll();

  const auto make_item = [](std::string_view text) {
    MenuItem item;
    item.text = slint::SharedString(text);
    item.enabled = true;
    return item;
  };

  auto const menu_model = std::make_shared<slint::VectorModel<MenuItem>>();
  menu_model->push_back(make_item("General Amorphous"));
  menu_model->push_back(make_item("General Liquid"));

  for (const auto &domain : DomainPresetRegistry::getPresets()) {
    menu_model->push_back(make_item(domain.name));
  }

  for (const auto &preset : presets_) {
    menu_model->push_back(make_item(std::string("★ ") + preset.name));
  }

  const auto &panel = window_.global<AnalysisPanelState>();
  panel.set_profile_items(menu_model);
}

void PresetController::applyGeneralRegime(int material_type, int profile_index) {
  const auto ui_state = controller_.handleOptionsfromUI();
  options_.time_step = ui_state.time_step;
  options_.min_frame = ui_state.min_frame;
  options_.max_frame = ui_state.max_frame;
  options_.frame_stride = ui_state.frame_stride;

  const auto defaults = AppDefaults::forMaterialType(material_type);
  const auto *cell = controller_.getTrajectoryLoader().cell();
  const std::array<real_t, 3> perp_widths =
      (cell != nullptr) ? cell->perpendicularWidths()
                        : std::array<real_t, 3>{static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                                                static_cast<real_t>(0.0)};
  const auto [r_max, r_int_max] = AppDefaults::clampRadialCutoffs(
      defaults.r_max, defaults.r_int_max, material_type, perp_widths);
  const bool clamped_for_cell = (r_max < defaults.r_max);

  options_.material_type = material_type;
  options_.r_max = r_max;
  options_.r_int_max = r_int_max;
  options_.r_bin_width = defaults.r_bin_width;
  options_.q_max = defaults.q_max;
  options_.q_bin_width = defaults.q_bin_width;
  options_.angle_bin_width = defaults.angle_bin_width;
  options_.dihedral_bin_width = defaults.dihedral_bin_width;
  options_.xrd_params.bin_width = defaults.xrd_bin_width;
  options_.smoothing = true;
  options_.smoothing_sigma = defaults.smoothing_sigma;
  options_.lef_cutoff = defaults.lef_cutoff;

  options_.active_calculators.clear();
  if (material_type == 1) {
    for (const char *calc : {"RDF", "PAD", "S(Q)", "MSD", "VACF"}) {
      options_.active_calculators[calc] = true;
    }
  } else {
    for (const char *calc : {"RDF", "PAD", "S(Q)", "XRD"}) {
      options_.active_calculators[calc] = true;
    }
  }

  controller_.handleOptionstoUI();
  controller_.populateCalculatorGroups();
  controller_.updateActiveGroupFlags();
  controller_.markResultsStaleIfDone();
  static_cast<void>(controller_.getInputValidator()->validateInputs());
  updateProfileState(profile_index, false, material_type, defaults.r_bin_width, clamped_for_cell);
}

void PresetController::handleSelectProfile(int index) {
  if (index < 0) {
    return;
  }
  if (index == 0) {
    applyGeneralRegime(0, 0);
    return;
  }
  if (index == 1) {
    applyGeneralRegime(1, 1);
    return;
  }

  const auto &domain_presets = DomainPresetRegistry::getPresets();
  const int domain_idx = index - GENERAL_PROFILE_COUNT;
  if (domain_idx >= 0 && static_cast<size_t>(domain_idx) < domain_presets.size()) {
    handleApplyDomainPreset(static_cast<int>(domain_presets[static_cast<size_t>(domain_idx)].id));
    return;
  }

  const int user_idx = domain_idx - static_cast<int>(domain_presets.size());
  if (user_idx >= 0 && static_cast<size_t>(user_idx) < presets_.size()) {
    handleLoadPreset(user_idx);
  }
}

void PresetController::handleMaterialTypeChanged(int type) {
  if (type == 2) {
    handleApplyDomainPreset(static_cast<int>(DomainPresetId::CrystallineSolids));
    return;
  }
  applyGeneralRegime(type == 1 ? 1 : 0, type == 1 ? 1 : 0);
}

void PresetController::initDomainPresets() { refreshPresetList(); }

void PresetController::handleApplyDomainPreset(int preset_id) {
  const auto domain_id = static_cast<DomainPresetId>(preset_id);
  const auto ui_state = controller_.handleOptionsfromUI();
  options_.time_step = ui_state.time_step;
  options_.min_frame = ui_state.min_frame;
  options_.max_frame = ui_state.max_frame;
  options_.frame_stride = ui_state.frame_stride;

  if (!DomainPresetRegistry::applyPreset(domain_id, options_)) {
    return;
  }

  bool clamped_for_cell = false;
  if (const auto *cell = controller_.getTrajectoryLoader().cell(); cell != nullptr) {
    const real_t requested_r_max = options_.r_max;
    const auto [r_max, r_int_max] = AppDefaults::clampRadialCutoffs(
        options_.r_max, options_.r_int_max, options_.material_type, cell->perpendicularWidths());
    options_.r_max = r_max;
    options_.r_int_max = r_int_max;
    clamped_for_cell = (r_max < requested_r_max);
  }

  // Update UI components with the new options
  controller_.handleOptionstoUI();
  controller_.populateCalculatorGroups();
  controller_.updateActiveGroupFlags();
  controller_.markResultsStaleIfDone();
  static_cast<void>(controller_.getInputValidator()->validateInputs());
  window_.global<OnboardingState>().set_preset_suggestion_dismissed(true);

  const int profile_idx = findDomainProfileIndex(domain_id);
  updateProfileState(profile_idx, false, options_.material_type, options_.r_bin_width,
                     clamped_for_cell);

  const auto *preset = DomainPresetRegistry::getPreset(domain_id);
  if (preset != nullptr) {
    std::string msg = std::string("Applied profile: ") + preset->name;
    if (clamped_for_cell) {
      msg += std::format(" (r_max clamped to {:.2f} Å for cell)", options_.r_max);
    }
    window_.set_analysis_status_text(slint::SharedString(msg));
    window_.invoke_show_toast(slint::SharedString(msg), 1);
  }
}

} // namespace correlation::app
