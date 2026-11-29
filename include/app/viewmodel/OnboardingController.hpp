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
#include <string>

class AppWindow;

namespace correlation::app {

class AppController;
class TrajectoryLoader;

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

  /// @brief Marks the start of an analysis run for ETA estimation.
  void beginRun();

  /**
   * @brief Updates the live progress/ETA text.
   * @param[in] progress Normalised progress in [0, 1].
   */
  void updateProgress(float progress);

  /// @brief Clears the progress/ETA text.
  void endRun();

  /**
   * @brief Formats an ETA string such as "42% · ~12 s left".
   * @param[in] progress Normalised progress in [0, 1].
   * @param[in] elapsed_s Seconds since the run started.
   * @return Display text; percent only while the estimate is not yet reliable.
   */
  [[nodiscard]] static std::string formatEta(float progress, double elapsed_s);

private:
  void applySuggestedPreset();

  ::AppWindow &window_;
  TrajectoryLoader &loader_;
  AppController &controller_;
  bool quick_start_pending_ = false;
  std::chrono::steady_clock::time_point run_start_{};
};

} // namespace correlation::app
