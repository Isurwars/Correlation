/**
 * @file PipelineController.hpp
 * @brief ViewModel controller managing the non-destructive OVITO-style modifier pipeline,
 * debounced asynchronous evaluation, and `.corr` session persistence for the desktop GUI.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineState.hpp"

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <thread>

class AppWindow;

namespace correlation::app {

/**
 * @class PipelineController
 * @brief Thread-safe MVVM ViewModel driving PipelinePanel.slint via PipelineEngine.
 *
 * All modifier mutations trigger a 100 ms debounced asynchronous evaluation on a dedicated
 * background worker thread, keeping the Slint UI responsive even for heavy modifiers
 * (PTM, Surface Mesh, DXA). Evaluated PipelineState results are forwarded to a registered
 * consumer callback (typically Structure3DController::applyPipelineState).
 */
class PipelineController {
public:
  using StateReadyCallback = std::function<void(const pipeline::PipelineState &)>;

  /**
   * @brief Constructs the controller and starts the background evaluation worker thread.
   * @param[in] window Reference to the Slint AppWindow.
   * @param[in] on_state_ready Optional callback invoked whenever a pipeline evaluation finishes.
   */
  explicit PipelineController(::AppWindow &window, StateReadyCallback on_state_ready = nullptr);

  /**
   * @brief Stops and joins the background evaluation worker safely.
   */
  ~PipelineController();

  PipelineController(const PipelineController &) = delete;
  PipelineController &operator=(const PipelineController &) = delete;
  PipelineController(PipelineController &&) = delete;
  PipelineController &operator=(PipelineController &&) = delete;

  /** @name Input Source Management */
  ///@{
  void setSourceCell(const core::Cell &cell, std::string source_path = {});
  void setSourceTrajectory(std::shared_ptr<const core::Trajectory> trajectory,
                           std::size_t frame_index = 0U, std::string source_path = {});
  void setActiveFrameIndex(std::size_t frame_index);
  ///@}

  /** @name Modifier Stack Operations */
  ///@{
  bool addModifier(std::string_view type_id);
  void toggleModifier(int index, bool enabled);
  void moveModifier(int from_index, int to_index);
  void removeModifier(int index);
  void updateModifierParams(int index, double param1, double param2, const std::string &text_val,
                            bool flag_val);
  void clearPipeline();
  void clearCache();
  bool undo();
  bool redo();
  [[nodiscard]] bool canUndo() const;
  [[nodiscard]] bool canRedo() const;
  ///@}

  /** @name Session Persistence (.corr) */
  ///@{
  [[nodiscard]] bool saveSession(const std::filesystem::path &file_path);
  [[nodiscard]] bool loadSession(const std::filesystem::path &file_path);
  ///@}

  /** @name Inspection & Telemetry */
  ///@{
  [[nodiscard]] std::size_t modifierCount() const;
  [[nodiscard]] pipeline::PipelineCacheStats cacheStats() const;
  [[nodiscard]] pipeline::PipelineState evaluateNow();
  ///@}

private:
  void workerLoop();
  [[nodiscard]] bool waitForPendingEvaluation(std::uint64_t &out_generation);
  void scheduleEvaluationLocked(bool immediate = false);
  void pushUndoSnapshotLocked();
  void restoreSnapshotLocked(const std::vector<std::shared_ptr<pipeline::IModifier>> &snapshot);
  void syncModifiersToWindow();
  void syncStatusToWindow(bool evaluating, std::size_t atoms, std::size_t selected,
                          std::size_t mesh_tris, std::size_t disloc_segs,
                          const std::string &message);

  template <typename F> void safeInvokeOnWindow(F &&action);

  ::AppWindow &window_;
  StateReadyCallback on_state_ready_;
  std::shared_ptr<std::atomic<bool>> alive_;
  std::thread::id main_thread_id_{std::this_thread::get_id()};

  mutable std::mutex mutex_;
  mutable std::mutex eval_mutex_;
  std::condition_variable cv_;
  pipeline::PipelineEngine engine_;
  pipeline::PipelineEngine eval_engine_;
  pipeline::PipelineCacheStats last_cache_stats_{};
  std::vector<std::vector<std::shared_ptr<pipeline::IModifier>>> undo_stack_;
  std::vector<std::vector<std::shared_ptr<pipeline::IModifier>>> redo_stack_;
  core::Cell source_cell_;
  std::shared_ptr<const core::Trajectory> source_trajectory_;
  std::string source_path_;
  std::size_t active_frame_index_{0U};
  std::uint64_t source_id_counter_{1U};

  std::uint64_t requested_generation_{0U};
  std::uint64_t completed_generation_{0U};
  std::chrono::steady_clock::time_point eval_deadline_;
  bool eval_pending_{false};
  std::atomic<bool> stop_worker_{false};
  std::jthread worker_;
};

} // namespace correlation::app
