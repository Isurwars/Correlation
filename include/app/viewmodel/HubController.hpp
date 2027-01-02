/**
 * @file HubController.hpp
 * @brief Slint MVVM ViewModel controller for the Unified Workbench Calculation Hub.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "app/services/HubCalculationService.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "builders/StructureEditStack.hpp"
#include "workflows/WorkflowDag.hpp"
#include "workspace/WorkspaceManager.hpp"

#include <atomic>
#include <condition_variable>
#include <cstdint>
#include <deque>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>
#include <utility>
#include <vector>

class AppWindow;
struct SelectedNodeProps;

namespace correlation::app {

/**
 * @class HubController
 * @brief Wires Slint HubState callbacks to HubCalculationService, WorkflowDag, and native dialogs.
 */
class HubController {
public:
  HubController(::AppWindow &window, TrajectoryLoader &loader);
  ~HubController();

  HubController(const HubController &) = delete;
  HubController &operator=(const HubController &) = delete;
  HubController(HubController &&) = delete;
  HubController &operator=(HubController &&) = delete;

  /// @brief Sets callback invoked on the UI thread whenever Build/Undo/Redo updates the Cell.
  void setOnCellModified(std::function<void(const core::Cell &)> callback) {
    on_cell_modified_ = std::move(callback);
  }

  /// @brief Sets callback invoked on the UI thread to open a structure file path.
  void setOnOpenStructureFile(std::function<void(const std::string &)> callback) {
    on_open_structure_file_ = std::move(callback);
  }

  /// @brief Sets callback invoked on the UI thread whenever a full DFT CalculationResult is loaded.
  void setOnResultLoaded(std::function<void(const results::CalculationResult &)> callback) {
    on_result_loaded_ = std::move(callback);
  }

  /// @brief Resets the parametric StructureEditStack when an external structure is loaded.
  void resetEditStack();

  /// @brief Binds all HubState Slint callbacks to this controller.
  void registerCallbacks();

  /// @brief Workspace Explorer actions (New / Open project.json).
  void handleNewWorkspace();
  void handleOpenWorkspace();
  void handleOpenStructureItem(const std::string &structure_name);
  void handleOpenWorkflowItem(const std::string &workflow_name);
  void handleOpenResultItem(const std::string &result_name);

  /// @brief Prompts for a calculation file/directory, parses it, and updates HubState.
  void handleOpenCalculation();

  /// @brief Promotes the final relaxed structure of the active DFT result into Pre-Process mode.
  void handlePromoteResultStructure();

  /// @brief Runs spglib symmetry analysis on the currently loaded Cell.
  void handleAnalyzeSymmetry();

  /// @brief Runs parametric structure builder (Supercell / Slab / Vacancy) via StructureEditStack.
  void handleRunBuilder();
  void handleQuickBuild(int quick_kind);
  void handleUndoEdit();
  void handleRedoEdit();

  /// @brief Runs live pre-flight validation and preview of the configured input deck.
  void handlePreviewDeck();
  void handleDeckBufferDirty();
  void handleFlushDeckBuffer();
  void handleResetDeckEdits();
  void handleSelectDeckFile(int file_index);

  /// @brief Prompts for an output folder and generates a 4-code DFT / LAMMPS input deck.
  void handleGenerateDeck();

  /// @brief Flowchart DAG canvas interactions.
  void handleFlowchartLoadTemplate(int template_index);
  void handleFlowchartAddStage(int task_index);
  void handleFlowchartCommitNodePos(int index, float pos_x, float pos_y);
  void handleFlowchartSelectNode(int index);
  void handleFlowchartUpdateNodeProps(int index, const ::SelectedNodeProps &props);
  void handleFlowchartDeleteNode(int index);
  void handleFlowchartDisconnectEdge(int edge_index);
  void handleFlowchartDuplicateNode(int index);
  void handleFlowchartConnectNodes(int src_index, int dst_index);
  void handleFlowchartGenerate();
  void handleFlowchartAggregate();

  /// @brief Prompts for a strain-series directory and fits an EOS on a worker thread.
  void handleFitEos();

  /// @brief Prompts for a volumetric potential file and computes work function on a worker thread.
  void handleComputeWorkFunction();

  /// @brief Resets HubState to its initial empty state.
  void handleClear();

private:
  struct UiModels;
  struct WorkerLane {
    std::mutex mutex;
    std::condition_variable cv;
    std::deque<std::function<void()>> tasks;
    bool stop{false};
    std::jthread thread;
  };

  static void workerLoop(WorkerLane &lane);
  static void enqueueLane(WorkerLane &lane, std::function<void()> task);
  void beginJob(const std::string &message);
  void endJob();
  void syncWorkspaceToUi();
  void syncFlowchartToUi();
  void syncBuilderUndoRedo();
  void notifyCellUpdated();
  void applySummaryToUi(const HubProjectSummary &summary);
  void setStatusMessage(const std::string &message);

  ::AppWindow &window_;
  TrajectoryLoader &loader_;
  std::function<void(const core::Cell &)> on_cell_modified_;
  std::function<void(const std::string &)> on_open_structure_file_;
  std::function<void(const results::CalculationResult &)> on_result_loaded_;
  std::shared_ptr<results::CalculationResult> last_result_;
  std::unique_ptr<UiModels> ui_models_;
  std::filesystem::path workspace_root_;
  workspace::WorkspaceManifest workspace_manifest_;
  std::vector<std::pair<std::string, std::string>> cached_deck_files_;
  int active_deck_file_index_{0};
  bool deck_buffer_dirty_{false};
  std::unique_ptr<builders::StructureEditStack> edit_stack_;
  workflows::WorkflowDag active_dag_;
  std::shared_ptr<std::atomic<bool>> alive_;
  std::atomic<int> active_jobs_{0};
  std::atomic<std::uint64_t> parse_gen_{0U};
  std::atomic<std::uint64_t> sym_gen_{0U};
  std::atomic<std::uint64_t> deck_gen_{0U};
  std::atomic<std::uint64_t> eos_gen_{0U};
  std::atomic<std::uint64_t> wf_gen_{0U};
  WorkerLane fast_lane_;
  WorkerLane heavy_lane_;
};

} // namespace correlation::app
