/**
 * @file OnboardingController.hpp
 * @brief First-run workflow helpers: load summary, preset suggestion, quick start, drag & drop,
 * ETA.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <chrono>
#include <map>
#include <string>
#include <vector>

class AppWindow;

namespace correlation::app {

class AppController;
class TrajectoryLoader;

/**
 * @struct OptionsSnapshot
 * @brief Value-type snapshot of key AnalysisOptions for stale-diff and undo/redo tracking.
 */
struct OptionsSnapshot {
  std::string r_max;
  std::string r_bin_width;
  std::string q_max;
  std::string q_bin_width;
  std::string r_int_max;
  bool sq_exact_direct = false;
  std::string angle_bin_width;
  std::string dihedral_bin_width;
  std::string max_ring_size;
  std::string smoothing_sigma;
  bool smoothing_enabled = true;
  std::string min_frame;
  std::string max_frame;
  std::string time_step;
  std::string frame_stride;
  int material_type = 0;
  std::map<std::string, bool> active_calculators;

  [[nodiscard]] bool operator==(const OptionsSnapshot &) const = default;
};

/**
 * @class OnboardingController
 * @brief Drives the shared `OnboardingState` Slint global from backend state.
 */
class OnboardingController {
public:
  /**
   * @brief Constructs the controller.
   * @param[in,out] window Reference to the UI window.
   * @param[in] loader Trajectory loader providing structure composition.
   * @param[in,out] controller Main AppController.
   */
  OnboardingController(::AppWindow &window, TrajectoryLoader &loader, AppController &controller);

  ~OnboardingController() = default;
  OnboardingController(const OnboardingController &) = delete;
  OnboardingController &operator=(const OnboardingController &) = delete;
  OnboardingController(OnboardingController &&) = delete;
  OnboardingController &operator=(OnboardingController &&) = delete;

  /// @brief Connects the `OnboardingState` callbacks (quick start, drop, suggestion).
  void registerCallbacks();

  /// @brief Refreshes summary, warnings and preset suggestion; continues a pending quick start.
  void onLoadSuccess();

  /// @brief Marks the start of an analysis run for ETA estimation and snapshots run options.
  void beginRun();

  /**
   * @brief Updates the live progress/ETA text.
   * @param[in] progress Normalised progress in [0, 1].
   */
  void updateProgress(float progress);

  /// @brief Clears the progress/ETA text and commits the completed run snapshot.
  void endRun();

  /// @brief Refreshes stale parameter diff and records undo history when options change.
  void onOptionsChanged();

  /// @brief Restores the previous parameter snapshot from the undo stack.
  void undoOptions();

  /// @brief Re-applies a previously undone parameter snapshot from the redo stack.
  void redoOptions();

  /// @brief Formats the active configuration as a `correlation_cli` command and copies it.
  void copyCliCommand();

  /**
   * @brief Formats an ETA string such as "42% · ~12 s left".
   * @param[in] progress Normalised progress in [0, 1].
   * @param[in] elapsed_s Seconds since the run started.
   * @return Display text; percent only while the estimate is not yet reliable.
   */
  [[nodiscard]] static std::string formatEta(float progress, double elapsed_s);

  /**
   * @brief Formats an ETA string from a known remaining duration in seconds.
   * @param[in] progress Normalised progress in [0, 1].
   * @param[in] remaining_s Estimated remaining seconds (< 0 suppresses ETA).
   * @return Display text such as "42% · ~12 s left".
   */
  [[nodiscard]] static std::string formatEtaFromRemaining(float progress, double remaining_s);

private:
  void applySuggestedPreset();
  void applySnapshotToUI(const OptionsSnapshot &snap);
  void syncHistoryFlags() const;

  ::AppWindow &window_;
  TrajectoryLoader &loader_;
  AppController &controller_;
  bool quick_start_pending_ = false;
  std::chrono::steady_clock::time_point run_start_{};
  std::chrono::steady_clock::time_point last_progress_time_{};
  float last_progress_ = 0.0F;
  double ewma_rate_ = 0.0;
  size_t rate_samples_ = 0;

  bool has_last_run_ = false;
  OptionsSnapshot last_run_snapshot_{};
  bool applying_history_ = false;
  std::vector<OptionsSnapshot> undo_stack_;
  std::vector<OptionsSnapshot> redo_stack_;
};

} // namespace correlation::app
