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
#include <array>
#include <cmath>
#include <format>
#include <string_view>
#include <vector>

namespace correlation::app {

namespace {

constexpr size_t MAX_UNDO_HISTORY = 50;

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

[[nodiscard]] OptionsSnapshot captureSnapshot(const AnalysisOptions &opts,
                                              const std::map<std::string, bool> &active_calcs = {}) {
  return {
      .r_max = std::string(opts.r_max.data()),
      .r_bin_width = std::string(opts.r_bin_width.data()),
      .q_max = std::string(opts.q_max.data()),
      .q_bin_width = std::string(opts.q_bin_width.data()),
      .r_int_max = std::string(opts.r_int_max.data()),
      .sq_exact_direct = opts.sq_exact_direct,
      .angle_bin_width = std::string(opts.angle_bin_width.data()),
      .dihedral_bin_width = std::string(opts.dihedral_bin_width.data()),
      .max_ring_size = std::string(opts.max_ring_size.data()),
      .smoothing_sigma = std::string(opts.smoothing_sigma.data()),
      .smoothing_enabled = opts.smoothing_enabled,
      .min_frame = std::string(opts.min_frame.data()),
      .max_frame = std::string(opts.max_frame.data()),
      .time_step = std::string(opts.time_step.data()),
      .frame_stride = std::string(opts.frame_stride.data()),
      .material_type = opts.material_type,
      .active_calculators = active_calcs,
  };
}

[[nodiscard]] std::string formatStaleDiff(const OptionsSnapshot &prev,
                                          const OptionsSnapshot &curr) {
  struct StringField {
    std::string_view name;
    const std::string *before;
    const std::string *after;
  };
  const std::array<StringField, 13> fields{{
      {.name = "r_max", .before = &prev.r_max, .after = &curr.r_max},
      {.name = "r_bin", .before = &prev.r_bin_width, .after = &curr.r_bin_width},
      {.name = "angle_bin", .before = &prev.angle_bin_width, .after = &curr.angle_bin_width},
      {.name = "dihedral_bin",
       .before = &prev.dihedral_bin_width,
       .after = &curr.dihedral_bin_width},
      {.name = "start", .before = &prev.min_frame, .after = &curr.min_frame},
      {.name = "end", .before = &prev.max_frame, .after = &curr.max_frame},
      {.name = "stride", .before = &prev.frame_stride, .after = &curr.frame_stride},
      {.name = "dt", .before = &prev.time_step, .after = &curr.time_step},
      {.name = "q_max", .before = &prev.q_max, .after = &curr.q_max},
      {.name = "q_bin", .before = &prev.q_bin_width, .after = &curr.q_bin_width},
      {.name = "r_int", .before = &prev.r_int_max, .after = &curr.r_int_max},
      {.name = "rings", .before = &prev.max_ring_size, .after = &curr.max_ring_size},
      {.name = "sigma", .before = &prev.smoothing_sigma, .after = &curr.smoothing_sigma},
  }};

  std::vector<std::string> changes;
  for (const auto &entry : fields) {
    if (*entry.before != *entry.after) {
      changes.push_back(std::format("{} {} → {}", entry.name, *entry.before, *entry.after));
    }
  }
  if (prev.smoothing_enabled != curr.smoothing_enabled) {
    changes.emplace_back(curr.smoothing_enabled ? "smoothing on" : "smoothing off");
  }
  if (prev.sq_exact_direct != curr.sq_exact_direct) {
    changes.emplace_back(curr.sq_exact_direct ? "S(Q) exact" : "S(Q) FFT");
  }
  if (prev.material_type != curr.material_type) {
    changes.emplace_back("material preset");
  }
  if (changes.empty()) {
    return {};
  }

  constexpr size_t MAX_SHOWN = 3;
  std::string out;
  const size_t shown = std::min(changes.size(), MAX_SHOWN);
  for (size_t i = 0; i < shown; ++i) {
    if (i > 0) {
      out += " · ";
    }
    out += changes[i];
  }
  if (changes.size() > MAX_SHOWN) {
    out += std::format(" (+{} more)", changes.size() - MAX_SHOWN);
  }
  return out;
}

[[nodiscard]] std::string buildCliCommand(std::string_view input_file, const OptionsSnapshot &snap,
                                          int total_frames) {
  std::string cmd = std::format("correlation_cli \"{}\"", input_file);
  if (!snap.r_max.empty()) {
    cmd += std::format(" --r-max {}", snap.r_max);
  }
  if (!snap.r_bin_width.empty()) {
    cmd += std::format(" --r-bin {}", snap.r_bin_width);
  }
  if (!snap.angle_bin_width.empty()) {
    cmd += std::format(" --angle-bin {}", snap.angle_bin_width);
  }
  if (!snap.dihedral_bin_width.empty()) {
    cmd += std::format(" --dihedral-bin {}", snap.dihedral_bin_width);
  }
  if (total_frames > 1) {
    if (!snap.min_frame.empty()) {
      cmd += std::format(" --min-frame {}", snap.min_frame);
    }
    if (!snap.max_frame.empty()) {
      cmd += std::format(" --max-frame {}", snap.max_frame);
    }
    if (!snap.time_step.empty()) {
      cmd += std::format(" --time-step {}", snap.time_step);
    }
  }
  if (snap.sq_exact_direct) {
    cmd += " --sq-exact";
  }
  return cmd;
}

} // namespace

OnboardingController::OnboardingController(::AppWindow &window, TrajectoryLoader &loader,
                                           AppController &controller)
    : window_(window), loader_(loader), controller_(controller) {}

std::string OnboardingController::formatEtaFromRemaining(float progress, double remaining_s) {
  const float frac = std::clamp(progress, 0.0F, 1.0F);
  const int percent = static_cast<int>(std::lround(frac * 100.0F));
  if (!(remaining_s > 0.0) || !std::isfinite(remaining_s) || frac >= 1.0F) {
    return std::format("{}%", percent);
  }
  if (remaining_s >= 60.0) {
    const int mins = static_cast<int>(remaining_s / 60.0);
    const int secs = static_cast<int>(std::lround(remaining_s)) % 60;
    return std::format("{}% · ~{} m {} s left", percent, mins, secs);
  }
  return std::format("{}% · ~{} s left", percent, static_cast<int>(std::ceil(remaining_s)));
}

std::string OnboardingController::formatEta(float progress, double elapsed_s) {
  const float frac = std::clamp(progress, 0.0F, 1.0F);
  constexpr float MIN_RELIABLE_PROGRESS = 0.05F;
  constexpr double MIN_RELIABLE_SECONDS = 1.0;
  if (frac < MIN_RELIABLE_PROGRESS || elapsed_s < MIN_RELIABLE_SECONDS || frac >= 1.0F) {
    return formatEtaFromRemaining(frac, -1.0);
  }
  const double remaining =
      elapsed_s * (1.0 - static_cast<double>(frac)) / static_cast<double>(frac);
  return formatEtaFromRemaining(frac, remaining);
}

void OnboardingController::beginRun() {
  run_start_ = std::chrono::steady_clock::now();
  last_progress_time_ = run_start_;
  last_progress_ = 0.0F;
  ewma_rate_ = 0.0;
  rate_samples_ = 0;
  last_run_snapshot_ = captureSnapshot(window_.get_analysis_options());
  const auto &state = window_.global<OnboardingState>();
  state.set_eta_text("");
  state.set_stale_diff_text("");
}

void OnboardingController::updateProgress(float progress) {
  const auto now = std::chrono::steady_clock::now();
  const float frac = std::clamp(progress, 0.0F, 1.0F);
  const std::chrono::duration<double> elapsed = now - run_start_;
  const std::chrono::duration<double> delta_t = now - last_progress_time_;
  const auto delta_p = static_cast<double>(frac - last_progress_);

  if (delta_p > 1e-4 && delta_t.count() > 1e-3) {
    const double inst_rate = delta_p / delta_t.count();
    constexpr double EWMA_ALPHA = 0.35;
    ewma_rate_ = (rate_samples_ == 0) ? inst_rate
                                      : (EWMA_ALPHA * inst_rate + (1.0 - EWMA_ALPHA) * ewma_rate_);
    last_progress_ = frac;
    last_progress_time_ = now;
    ++rate_samples_;
  }

  std::string eta_str;
  if (ewma_rate_ > 1e-9 && frac > 0.01F && frac < 1.0F &&
      (elapsed.count() >= 0.5 || rate_samples_ >= 2)) {
    const double remaining_s = (1.0 - static_cast<double>(frac)) / ewma_rate_;
    eta_str = formatEtaFromRemaining(frac, remaining_s);
  } else {
    eta_str = formatEta(frac, elapsed.count());
  }
  window_.global<OnboardingState>().set_eta_text(slint::SharedString(eta_str));
}

void OnboardingController::endRun() {
  const auto &state = window_.global<OnboardingState>();
  state.set_eta_text("");
  if (window_.get_analysis_done()) {
    has_last_run_ = true;
    state.set_stale_diff_text("");
  }
}

void OnboardingController::onOptionsChanged() {
  const OptionsSnapshot current =
      captureSnapshot(window_.get_analysis_options(), controller_.getOptions().active_calculators);
  const auto &state = window_.global<OnboardingState>();

  if (has_last_run_ && window_.get_results_stale()) {
    state.set_stale_diff_text(slint::SharedString(formatStaleDiff(last_run_snapshot_, current)));
  } else {
    state.set_stale_diff_text("");
  }

  if (applying_history_ || !window_.get_file_loaded()) {
    return;
  }
  if (undo_stack_.empty() || undo_stack_.back() != current) {
    undo_stack_.push_back(current);
    if (undo_stack_.size() > MAX_UNDO_HISTORY) {
      undo_stack_.erase(undo_stack_.begin());
    }
    redo_stack_.clear();
    syncHistoryFlags();
  }
}

void OnboardingController::applySnapshotToUI(const OptionsSnapshot &snap) {
  applying_history_ = true;
  auto opts = window_.get_analysis_options();
  opts.r_max = slint::SharedString(snap.r_max);
  opts.r_bin_width = slint::SharedString(snap.r_bin_width);
  opts.q_max = slint::SharedString(snap.q_max);
  opts.q_bin_width = slint::SharedString(snap.q_bin_width);
  opts.r_int_max = slint::SharedString(snap.r_int_max);
  opts.sq_exact_direct = snap.sq_exact_direct;
  opts.angle_bin_width = slint::SharedString(snap.angle_bin_width);
  opts.dihedral_bin_width = slint::SharedString(snap.dihedral_bin_width);
  opts.max_ring_size = slint::SharedString(snap.max_ring_size);
  opts.smoothing_sigma = slint::SharedString(snap.smoothing_sigma);
  opts.smoothing_enabled = snap.smoothing_enabled;
  opts.min_frame = slint::SharedString(snap.min_frame);
  opts.max_frame = slint::SharedString(snap.max_frame);
  opts.time_step = slint::SharedString(snap.time_step);
  opts.frame_stride = slint::SharedString(snap.frame_stride);
  opts.material_type = snap.material_type;
  window_.set_analysis_options(opts);
  if (!snap.active_calculators.empty()) {
    controller_.getOptions().active_calculators = snap.active_calculators;
    controller_.populateCalculatorGroups();
    controller_.updateActiveGroupFlags();
  }
  controller_.markResultsStaleIfDone();
  if (auto *validator = controller_.getInputValidator(); validator != nullptr) {
    static_cast<void>(validator->validateInputs());
  }
  applying_history_ = false;
  syncHistoryFlags();
}

void OnboardingController::syncHistoryFlags() const {
  const auto &state = window_.global<OnboardingState>();
  state.set_can_undo_options(undo_stack_.size() > 1);
  state.set_can_redo_options(!redo_stack_.empty());
}

void OnboardingController::undoOptions() {
  if (undo_stack_.size() <= 1) {
    return;
  }
  redo_stack_.push_back(std::move(undo_stack_.back()));
  undo_stack_.pop_back();
  applySnapshotToUI(undo_stack_.back());
  window_.invoke_show_toast("Undid parameter change", 0);
}

void OnboardingController::redoOptions() {
  if (redo_stack_.empty()) {
    return;
  }
  undo_stack_.push_back(std::move(redo_stack_.back()));
  redo_stack_.pop_back();
  applySnapshotToUI(undo_stack_.back());
  window_.invoke_show_toast("Redid parameter change", 0);
}

void OnboardingController::copyCliCommand() {
  if (!window_.get_file_loaded()) {
    return;
  }
  const auto input_str = window_.get_in_file_text();
  const OptionsSnapshot snap = captureSnapshot(window_.get_analysis_options());
  const std::string cmd =
      buildCliCommand(std::string_view(input_str.data()), snap, window_.get_num_frames());
  window_.set_clipboard_payload(slint::SharedString(cmd));
  window_.invoke_copy_clipboard_to_system();
  window_.invoke_show_toast("CLI command copied to clipboard", 1);
}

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

  has_last_run_ = false;
  state.set_stale_diff_text("");
  undo_stack_.clear();
  redo_stack_.clear();
  undo_stack_.push_back(captureSnapshot(window_.get_analysis_options()));
  syncHistoryFlags();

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

  state.on_undo_options([this] { undoOptions(); });
  state.on_redo_options([this] { redoOptions(); });
  state.on_copy_cli_command([this] { copyCliCommand(); });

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
