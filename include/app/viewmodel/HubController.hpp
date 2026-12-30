/**
 * @file HubController.hpp
 * @brief Slint MVVM ViewModel controller for the Calculation Hub panel (Panel 8).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "app/services/HubCalculationService.hpp"
#include "app/services/TrajectoryLoader.hpp"

#include <atomic>
#include <memory>
#include <string>

class AppWindow;

namespace correlation::app {

/**
 * @class HubController
 * @brief Wires Slint HubState callbacks to HubCalculationService and native file dialogs.
 */
class HubController {
public:
  HubController(::AppWindow &window, TrajectoryLoader &loader);
  ~HubController();

  HubController(const HubController &) = delete;
  HubController &operator=(const HubController &) = delete;
  HubController(HubController &&) = delete;
  HubController &operator=(HubController &&) = delete;

  /// @brief Binds all HubState Slint callbacks to this controller.
  void registerCallbacks();

  /// @brief Prompts for a calculation file/directory, parses it, and updates HubState.
  void handleOpenCalculation();

  /// @brief Runs spglib symmetry analysis on the currently loaded Cell.
  void handleAnalyzeSymmetry();

  /// @brief Prompts for an output folder and generates a CASTEP/LAMMPS input deck.
  void handleGenerateDeck();

  /// @brief Prompts for a strain-series directory and fits an EOS on a worker thread.
  void handleFitEos();

  /// @brief Prompts for a volumetric potential file and computes work function on a worker thread.
  void handleComputeWorkFunction();

  /// @brief Resets HubState to its initial empty state.
  void handleClear();

private:
  void applySummaryToUi(const HubProjectSummary &summary);
  void setStatusMessage(const std::string &message);

  ::AppWindow &window_;
  TrajectoryLoader &loader_;
  std::shared_ptr<std::atomic<bool>> alive_;
};

} // namespace correlation::app
