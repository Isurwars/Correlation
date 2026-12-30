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
#include <format>

namespace correlation::app {

PresetController::PresetController(::AppWindow &window, ProgramOptions &options,
                                   AppController &controller)
    : window_(window), options_(options), controller_(controller) {}

void PresetController::handleLoadPreset(int index) {
  if (index < 0 || static_cast<size_t>(index) >= presets_.size()) {
    return;
  }

  const Preset &preset = presets_[index];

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
}

void PresetController::handleDeletePreset(int index) {
  if (index < 0 || static_cast<size_t>(index) >= presets_.size()) {
    return;
  }

  const std::string name = presets_[index].name;
  PresetManager::remove(name);

  window_.set_analysis_status_text(slint::SharedString(std::string("Deleted preset: ") + name));
  refreshPresetList();
}

void PresetController::refreshPresetList() {
  presets_ = PresetManager::loadAll();

  auto const menu_model = std::make_shared<slint::VectorModel<MenuItem>>();
  for (const auto &preset : presets_) {
    MenuItem item;
    item.text = slint::SharedString(preset.name);
    item.enabled = true;
    menu_model->push_back(item);
  }

  window_.global<AnalysisPanelState>().set_preset_items(menu_model);
  window_.global<AnalysisPanelState>().set_selected_preset(-1);
}

void PresetController::handleMaterialTypeChanged(int type) {
  auto opts = window_.get_analysis_options();
  opts.material_type = type;

  if (type == 2) { // Crystalline
    opts.r_bin_width = slint::SharedString(std::format("{:.3f}", AppDefaults::R_BIN_WIDTH_CRYSTAL));
    opts.q_bin_width = slint::SharedString(std::format("{:.3f}", AppDefaults::Q_BIN_WIDTH_CRYSTAL));
    opts.angle_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::ANGLE_BIN_WIDTH_CRYSTAL));
    opts.dihedral_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::ANGLE_BIN_WIDTH_CRYSTAL));
    opts.xrd_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::XRD_BIN_WIDTH_CRYSTAL));
    opts.smoothing_sigma =
        slint::SharedString(std::format("{:.2f}", AppDefaults::SMOOTHING_SIGMA_CRYSTAL));
  } else if (type == 1) { // Liquid
    opts.r_bin_width = slint::SharedString(std::format("{:.2f}", AppDefaults::R_BIN_WIDTH_LIQUID));
    opts.q_bin_width = slint::SharedString(std::format("{:.2f}", AppDefaults::Q_BIN_WIDTH_LIQUID));
    opts.angle_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::ANGLE_BIN_WIDTH_LIQUID));
    opts.dihedral_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::ANGLE_BIN_WIDTH_LIQUID));
    opts.xrd_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::XRD_BIN_WIDTH_LIQUID));
    opts.smoothing_sigma =
        slint::SharedString(std::format("{:.2f}", AppDefaults::SMOOTHING_SIGMA_LIQUID));
  } else if (type == 0) { // Amorphous (0)
    opts.r_bin_width = slint::SharedString(std::format("{:.2f}", AppDefaults::R_BIN_WIDTH));
    opts.q_bin_width = slint::SharedString(std::format("{:.2f}", AppDefaults::Q_BIN_WIDTH));
    opts.angle_bin_width = slint::SharedString(std::format("{:.2f}", AppDefaults::ANGLE_BIN_WIDTH));
    opts.dihedral_bin_width =
        slint::SharedString(std::format("{:.2f}", AppDefaults::ANGLE_BIN_WIDTH));
    opts.xrd_bin_width = slint::SharedString(std::format("{:.2f}", AppDefaults::XRD_BIN_WIDTH));
    opts.smoothing_sigma = slint::SharedString(std::format("{:.2f}", AppDefaults::SMOOTHING_SIGMA));
  }

  window_.set_analysis_options(opts);

  // Force re-validation and update the CLI equivalent
  static_cast<void>(controller_.getInputValidator()->validateInputs());
}

void PresetController::initDomainPresets() {
  const auto &presets = DomainPresetRegistry::getPresets();
  auto const slint_presets = std::make_shared<slint::VectorModel<DomainPresetItem>>();
  for (const auto &preset : presets) {
    slint_presets->push_back(DomainPresetItem{
        .id = static_cast<int>(preset.id),
        .name = slint::SharedString(preset.name),
        .description = slint::SharedString(preset.description),
        .badge_text = slint::SharedString(preset.badge_text),
    });
  }
  window_.global<AnalysisPanelState>().set_domain_presets(slint_presets);
}

void PresetController::handleApplyDomainPreset(int preset_id) {
  const auto domain_id = static_cast<DomainPresetId>(preset_id);
  if (!DomainPresetRegistry::applyPreset(domain_id, options_)) {
    return;
  }

  // Update UI components with the new options
  controller_.handleOptionstoUI();
  controller_.populateCalculatorGroups();
  controller_.updateActiveGroupFlags();
  controller_.markResultsStaleIfDone();
  static_cast<void>(controller_.getInputValidator()->validateInputs());
  window_.global<OnboardingState>().set_preset_suggestion_dismissed(true);

  const auto *preset = DomainPresetRegistry::getPreset(domain_id);
  if (preset != nullptr) {
    const std::string msg = std::string("Applied template: ") + preset->name;
    window_.set_analysis_status_text(slint::SharedString(msg));
    window_.invoke_show_toast(slint::SharedString(msg), 1);
  }
}

} // namespace correlation::app
