/**
 * @file ParallelTemperingRunner.hpp
 * @brief Multi-replica Parallel Tempering orchestrator with live weight updates and snapshots.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/engine/RMCConfig.hpp"
#include "inverse/engine/RMCReplica.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <functional>
#include <memory>
#include <mutex>
#include <random>
#include <stop_token>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Orchestrates R independent RMCReplica instances across a geometric temperature ladder.
 *
 * Uses TBB parallel_for for lock-free sweep execution across replicas, O(1) temperature-only
 * adjacent replica swaps, and thread-safe live weight updates for interactive Slint UI control.
 */
class ParallelTemperingRunner {
  struct PassKey {};

public:
  using SnapshotCallback = std::function<void(std::shared_ptr<const RMCSnapshot>)>;

  ParallelTemperingRunner(PassKey /*key*/, RMCConfig config,
                          std::vector<std::unique_ptr<RMCReplica>> replicas,
                          core::Cell initial_best_cell, double initial_best_chi2);

  /**
   * @brief Creates and initializes a ParallelTemperingRunner from an initial cell and config.
   */
  [[nodiscard]] static std::expected<std::unique_ptr<ParallelTemperingRunner>, InverseError>
  create(const core::Cell &initial_cell, RMCConfig config);

  /**
   * @brief Updates the objective weights atomically; applied on the next exchange round.
   */
  void updateWeights(const RMCWeights &weights);

  /**
   * @brief Returns the currently active objective weights.
   */
  [[nodiscard]] RMCWeights currentWeights() const;

  /**
   * @brief Executes up to @p max_rounds Parallel Tempering rounds until complete or stopped.
   *
   * @param max_rounds Maximum number of exchange rounds (0 => run until stop_token requested).
   * @param stop_token Cooperative cancellation token (e.g., from std::jthread).
   * @param on_snapshot Optional callback invoked with an immutable RMCSnapshot.
   * @param snapshot_interval_rounds Publish a snapshot every N rounds (>= 1).
   * @return Final immutable RMCSnapshot.
   */
  [[nodiscard]] std::shared_ptr<const RMCSnapshot> run(std::size_t max_rounds,
                                                       const std::stop_token &stop_token,
                                                       const SnapshotCallback &on_snapshot = {},
                                                       std::size_t snapshot_interval_rounds = 1);

  /**
   * @brief Builds an immutable snapshot of the current best and coldest-replica state.
   */
  [[nodiscard]] std::shared_ptr<const RMCSnapshot> captureSnapshot(double moves_per_sec) const;

private:
  void performReplicaExchanges(const RMCWeights &weights);
  void refreshGlobalBest(const RMCWeights &weights);
  void applyAdaptiveCooling() noexcept;

  RMCConfig config_;
  std::vector<std::unique_ptr<RMCReplica>> replicas_;
  std::vector<std::size_t> temp_order_; // slot -> replica index (slot 0 is coldest)
  std::mt19937_64 exchange_rng_;

  mutable std::mutex weights_mutex_;
  RMCWeights live_weights_;

  core::Cell best_cell_;
  double best_chi2_{0.0};
  double temp_floor_{1e-12};
  std::uint64_t completed_rounds_{0};
  std::uint64_t exchange_accepts_{0};
  std::size_t rounds_since_improvement_{0};
  bool even_phase_{true};
};

} // namespace correlation::inverse
