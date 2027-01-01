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
#include "builders/StructureEditStack.hpp"
#include "workflows/WorkflowDag.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>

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

  /// @brief Runs parametric structure builder (Supercell / Slab / Vacancy) via StructureEditStack.
  void handleRunBuilder();
  void handleUndoEdit();
  void handleRedoEdit();

  /// @brief Runs live pre-flight validation and preview of the configured input deck.
  void handlePreviewDeck();

  /// @brief Prompts for an output folder and generates a 4-code DFT / LAMMPS input deck.
  void handleGenerateDeck();

  /// @brief Flowchart DAG canvas interactions.
  void handleFlowchartLoadTemplate(int template_index);
  void handleFlowchartAddStage(int task_index);
  void handleFlowchartMoveNode(int index, float pos_x, float pos_y);
  void handleFlowchartGenerate();
  void handleFlowchartAggregate();

  /// @brief Prompts for a strain-series directory and fits an EOS on a worker thread.
  void handleFitEos();

  /// @brief Prompts for a volumetric potential file and computes work function on a worker thread.
  void handleComputeWorkFunction();

  /// @brief Resets HubState to its initial empty state.
  void handleClear();

private:
  void workerLoop();
  void enqueueTask(std::function<void()> task);
  void syncFlowchartToUi();
  void applySummaryToUi(const HubProjectSummary &summary);
  void setStatusMessage(const std::string &message);

  ::AppWindow &window_;
  TrajectoryLoader &loader_;
  std::unique_ptr<builders::StructureEditStack> edit_stack_;
  workflows::WorkflowDag active_dag_;
  std::shared_ptr<std::atomic<bool>> alive_;
  std::atomic<std::uint64_t> request_gen_{0U};
  std::mutex queue_mutex_;
  std::condition_variable queue_cv_;
  std::deque<std::function<void()>> tasks_;
  bool stop_worker_{false};
  std::jthread worker_;
};

} // namespace correlation::app
