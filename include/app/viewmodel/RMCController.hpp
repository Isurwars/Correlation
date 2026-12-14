/**
 * @file RMCController.hpp
 * @brief Slint MVVM ViewModel controller for Reverse Monte Carlo (RMC) & live 3D visualization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/PerFrameDistributionStore.hpp"
#include "app/services/AnalysisDispatcher.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "core/Cell.hpp"
#include "inverse/engine/ParallelTemperingRunner.hpp"
#include "inverse/engine/RMCConfig.hpp"

#include <atomic>
#include <cstdint>
#include <limits>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <vector>

class AppWindow;

namespace correlation::app {

class Structure3DController;

/**
 * @class RMCController
 * @brief Coordinates background Parallel Tempering RMC execution, Slint RMCState updates,
 *        and throttled live structure snapshots into Structure3DController.
 */
class RMCController {
public:
  RMCController(::AppWindow &window, TrajectoryLoader &loader, AnalysisDispatcher &dispatcher,
                Structure3DController *structure_3d_controller);
  ~RMCController();

  RMCController(const RMCController &) = delete;
  RMCController &operator=(const RMCController &) = delete;
  RMCController(RMCController &&) = delete;
  RMCController &operator=(RMCController &&) = delete;

  /// @brief Binds all RMCState Slint callbacks to this controller.
  void registerCallbacks();

  /// @brief Imports g(r) and PAD histograms from the most recent forward analysis as RMC targets.
  void handleUseActiveAnalysis();

  /// @brief Populates RMC composition, density, r_min, and cutoffs from the currently loaded cell.
  void handleSuggestFromLoaded();

  /// @brief Loads an experimental PDF/g(r) CSV/XY curve via native file dialog.
  void handleLoadPdfTarget();

  /// @brief Loads an experimental PAD CSV/XY curve via native file dialog.
  void handleLoadPadTarget();

  /// @brief Packs a random periodic cubic box from RMCState composition, density, and r_min.
  void handlePackRandomBox();

  /// @brief Starts asynchronous Parallel Tempering RMC on a background std::jthread.
  void handleStart();

  /// @brief Requests cooperative cancellation and joins the background RMC worker.
  void handleStop();

  /// @brief Resets RMC telemetry and clears cached best structure.
  void handleReset();

  /// @brief Applies updated objective weights live to a running ParallelTemperingRunner.
  void handleUpdateWeights();

  /// @brief Exports the best reconstructed Cell as an Extended XYZ file via native save dialog.
  void handleExportBestCell();

private:
  void publishStatusMessage(const std::string &message);
  void syncTargetSummaryToUi();
  void initDistributionHud(const inverse::RMCConfig &cfg, const inverse::RMCSnapshot &initial_snap);
  void updateDistributionHudFrame(const inverse::RMCSnapshot &snap);
  void applySnapshotOnUiThread(const std::shared_ptr<const inverse::RMCSnapshot> &snap,
                               bool finished);
  [[nodiscard]] std::optional<core::Cell> resolveInitialCell();
  [[nodiscard]] inverse::RMCConfig buildConfigFromUi(std::size_t num_species) const;

  std::optional<core::Cell> initial_cell_;
  ::AppWindow &window_;
  TrajectoryLoader &loader_;
  AnalysisDispatcher &dispatcher_;
  Structure3DController *structure_3d_controller_{nullptr};
  std::uint64_t last_hud_update_moves_{0};
  double last_hud_best_chi2_{std::numeric_limits<double>::infinity()};

  std::shared_ptr<std::atomic<bool>> alive_{std::make_shared<std::atomic<bool>>(true)};
  std::shared_ptr<const inverse::RMCSnapshot> latest_snapshot_;
  std::shared_ptr<inverse::ParallelTemperingRunner> active_runner_;
  std::shared_ptr<analysis::PerFrameDistributionStore> hud_store_;
  std::vector<inverse::TargetCurve> pdf_targets_;
  std::vector<inverse::TargetCurve> pad_targets_;
  std::vector<inverse::TargetCurve> sq_targets_;
  std::vector<inverse::TargetCurve> xrd_targets_;
  std::mutex state_mutex_;
  std::map<std::string, double> pair_weights_;
  std::jthread worker_;
  std::atomic<bool> ui_update_pending_{false};
  std::atomic<bool> running_{false};
};

} // namespace correlation::app
