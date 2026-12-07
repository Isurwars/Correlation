/**
 * @file OnboardingController.cpp
 * @brief Implementation of OnboardingController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/OnboardingController.hpp"
#include "AppWindow.h"
#include "app/core/AppController.hpp"
#include "app/services/DomainPresetRegistry.hpp"
#include "app/services/InputValidator.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "app/viewmodel/PresetController.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <format>
#include <vector>

namespace correlation::app {

namespace {

[[nodiscard]] std::string formatSpecies(const std::vector<std::pair<std::string, int>> &counts) {
  std::string out;
  for (const auto &[symbol, count] : counts) {
    if (!out.empty()) {
      out += "  ·  ";
    }
    out += std::format("{} {}", symbol, count);
  }
  return out;
}

} // namespace

OnboardingController::OnboardingController(::AppWindow &window, TrajectoryLoader &loader,
                                           AppController &controller)
    : window_(window), loader_(loader), controller_(controller) {}

std::string OnboardingController::formatEta(float progress, double elapsed_s) {
  const float frac = std::clamp(progress, 0.0F, 1.0F);
  const int percent = static_cast<int>(std::lround(frac * 100.0F));
  constexpr float MIN_RELIABLE_PROGRESS = 0.05F;
  constexpr double MIN_RELIABLE_SECONDS = 1.0;
  if (frac < MIN_RELIABLE_PROGRESS || elapsed_s < MIN_RELIABLE_SECONDS || frac >= 1.0F) {
    return std::format("{}%", percent);
  }
  const double remaining =
      elapsed_s * (1.0 - static_cast<double>(frac)) / static_cast<double>(frac);
  if (remaining >= 60.0) {
    const int mins = static_cast<int>(remaining / 60.0);
    const int secs = static_cast<int>(std::lround(remaining)) % 60;
    return std::format("{}% · ~{} m {} s left", percent, mins, secs);
  }
  return std::format("{}% · ~{} s left", percent, static_cast<int>(std::ceil(remaining)));
}

void OnboardingController::beginRun() {
  run_start_ = std::chrono::steady_clock::now();
  window_.global<OnboardingState>().set_eta_text("");
}

void OnboardingController::updateProgress(float progress) {
  const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - run_start_;
  window_.global<OnboardingState>().set_eta_text(
      slint::SharedString(formatEta(progress, elapsed.count())));
}

void OnboardingController::endRun() { window_.global<OnboardingState>().set_eta_text(""); }

void OnboardingController::applySuggestedPreset() {
  const int preset_id = window_.global<OnboardingState>().get_preset_suggestion_id();
  if (preset_id < 0) {
    return;
  }
  controller_.getPresetController()->handleApplyDomainPreset(preset_id);
  window_.global<OnboardingState>().set_preset_suggestion_dismissed(true);
}

void OnboardingController::onLoadSuccess() {
  const auto &state = window_.global<OnboardingState>();

  const auto counts = loader_.getOrderedAtomCounts();
  state.set_species_summary(slint::SharedString(formatSpecies(counts)));

  const std::string dims(window_.get_box_dimensions().data());
  const std::string density(window_.get_box_density().data());
  state.set_box_summary(
      slint::SharedString(density.empty() || density == "N/A" ? dims : dims + "  ·  " + density));

  const int removed = window_.get_removed_frames_count();
  state.set_load_warning(slint::SharedString(
      removed > 0 ? std::format("{} incomplete frame(s) were removed on load.", removed)
                  : std::string{}));

  std::vector<std::string> symbols;
  symbols.reserve(counts.size());
  for (const auto &entry : counts) {
    symbols.push_back(entry.first);
  }
  const auto suggested = DomainPresetRegistry::suggestPreset(symbols);
  const auto *def = DomainPresetRegistry::getPreset(suggested);
  state.set_preset_suggestion_dismissed(false);
  state.set_preset_suggestion_id(def != nullptr ? static_cast<int>(suggested) : -1);
  state.set_preset_suggestion_name(slint::SharedString(def != nullptr ? def->name : ""));

  if (quick_start_pending_) {
    quick_start_pending_ = false;
    applySuggestedPreset();
    slint::invoke_from_event_loop([this] { window_.invoke_run_analysis(); });
  }
}

void OnboardingController::registerCallbacks() {
  const auto &state = window_.global<OnboardingState>();

  state.on_quick_start([this](const slint::SharedString &sample) {
    quick_start_pending_ = true;
    window_.invoke_load_sample(sample);
  });

  state.on_apply_suggested_preset([this] { applySuggestedPreset(); });

  state.on_apply_half_box_rmax([this] {
    const float half_min = window_.global<OnboardingState>().get_box_half_min();
    if (half_min <= 0.0F) {
      return;
    }
    auto opts = window_.get_analysis_options();
    opts.r_max = slint::SharedString(std::format("{:.2f}", half_min));
    window_.set_analysis_options(opts);
    controller_.markResultsStaleIfDone();
    if (auto *validator = controller_.getInputValidator(); validator != nullptr) {
      static_cast<void>(validator->validateInputs());
    }
  });

  state.on_jump_to_validation_error([this] {
    const int panel = window_.global<OnboardingState>().get_validation_blocker_panel();
    if (panel < 0) {
      return;
    }
    window_.set_zen_mode(false);
    window_.set_active_panel(panel);
    window_.set_last_active_panel(panel);
    if (window_.get_left_col_width() < 220.0F) {
      const float last_w = window_.get_last_col_width();
      window_.set_left_col_width(last_w >= 220.0F ? last_w : 300.0F);
    }
  });

  state.on_can_drop([](const slint::DataTransfer &data) { return data.has_file_paths(); });

  state.on_files_dropped([this](const slint::DataTransfer &data) {
    const auto paths = data.file_paths();
    if (!paths.has_value() || paths->empty()) {
      return;
    }
    if (paths->size() > 1) {
      window_.invoke_show_toast(slint::SharedString(std::format(
                                    "{} files dropped; loading the first one.", paths->size())),
                                0);
    }
    quick_start_pending_ = false;
    controller_.loadTrajectory(paths->front().string());
  });
}

} // namespace correlation::app
