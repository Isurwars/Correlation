/**
 * @file ParallelTemperingRunner.cpp
 * @brief Implementation of TBB-parallel Parallel Tempering RMC orchestrator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/engine/ParallelTemperingRunner.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr std::uint64_t SEED_STRIDE = 0x9E3779B97F4A7C15ULL;

[[nodiscard]] double replicaTemperature(std::size_t slot, std::size_t num_replicas, double temp_min,
                                        double temp_max, bool greedy_coldest) noexcept {
  if (num_replicas <= 1) {
    return temp_min;
  }
  if (greedy_coldest) {
    if (slot == 0) {
      return 0.0;
    }
    const std::size_t pt_count = num_replicas - 1;
    if (pt_count <= 1) {
      return temp_min;
    }
    const double frac = static_cast<double>(slot - 1) / static_cast<double>(pt_count - 1);
    return temp_min * std::pow(temp_max / temp_min, frac);
  }
  const double frac = static_cast<double>(slot) / static_cast<double>(num_replicas - 1);
  return temp_min * std::pow(temp_max / temp_min, frac);
}

} // namespace

ParallelTemperingRunner::ParallelTemperingRunner(PassKey /*key*/, RMCConfig config,
                                                 std::vector<std::unique_ptr<RMCReplica>> replicas,
                                                 core::Cell initial_best_cell,
                                                 double initial_best_chi2)
    : config_(std::move(config)), replicas_(std::move(replicas)), temp_order_(replicas_.size()),
      exchange_rng_(config_.seed ^ SEED_STRIDE), live_weights_(config_.weights),
      best_cell_(std::move(initial_best_cell)), best_chi2_(initial_best_chi2),
      temp_floor_(std::max(1e-12, config_.temp_min * 1e-3)) {
  for (std::size_t idx = 0; idx < temp_order_.size(); ++idx) {
    temp_order_[idx] = idx;
  }
}

std::expected<std::unique_ptr<ParallelTemperingRunner>, InverseError>
ParallelTemperingRunner::create(const core::Cell &initial_cell, RMCConfig config) {
  if (config.num_replicas == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "RMCConfig num_replicas must be >= 1.",
    });
  }
  if (!std::isfinite(config.temp_min) || !std::isfinite(config.temp_max) ||
      config.temp_min <= 0.0 || config.temp_max < config.temp_min) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "RMCConfig temperatures must satisfy 0 < temp_min <= temp_max.",
    });
  }
  if (config.exchange_interval == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "RMCConfig exchange_interval must be >= 1.",
    });
  }

  std::vector<std::unique_ptr<RMCReplica>> replicas;
  replicas.reserve(config.num_replicas);
  for (std::size_t slot = 0; slot < config.num_replicas; ++slot) {
    const double temp = replicaTemperature(slot, config.num_replicas, config.temp_min,
                                           config.temp_max, config.greedy_coldest_replica);
    const std::uint64_t rep_seed = config.seed + ((slot + 1) * SEED_STRIDE);
    auto rep_exp = RMCReplica::create(initial_cell, config, temp, rep_seed);
    if (!rep_exp) {
      return std::unexpected(rep_exp.error());
    }
    replicas.push_back(std::move(*rep_exp));
  }

  if (config.auto_calibrate_temperature && !replicas.empty()) {
    const double med_de = replicas[0]->estimateMedianDeltaE(config.weights, 200);
    if (med_de > 0.0) {
      config.temp_min = 0.15 * med_de;
      config.temp_max = 6.0 * med_de;
      for (std::size_t slot = 0; slot < replicas.size(); ++slot) {
        const double temp = replicaTemperature(slot, config.num_replicas, config.temp_min,
                                               config.temp_max, config.greedy_coldest_replica);
        replicas[slot]->setTemperature(temp);
      }
    }
  }

  const double init_chi2 = replicas[0]->currentEnergy(config.weights);
  const core::Cell init_best = replicas[0]->exportCell();
  return std::make_unique<ParallelTemperingRunner>(PassKey{}, std::move(config),
                                                   std::move(replicas), init_best, init_chi2);
}

void ParallelTemperingRunner::updateWeights(const RMCWeights &weights) {
  const std::scoped_lock lock(weights_mutex_);
  live_weights_ = weights;
}

RMCWeights ParallelTemperingRunner::currentWeights() const {
  const std::scoped_lock lock(weights_mutex_);
  return live_weights_;
}

void ParallelTemperingRunner::performReplicaExchanges(const RMCWeights &weights) {
  if (replicas_.size() < 2) {
    return;
  }
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const std::size_t start_slot = even_phase_ ? 0 : 1;
  even_phase_ = !even_phase_;

  for (std::size_t slot = start_slot; slot + 1 < replicas_.size(); slot += 2) {
    auto &rep_lo = *replicas_[temp_order_[slot]];
    auto &rep_hi = *replicas_[temp_order_[slot + 1]];

    const double temp_lo = rep_lo.temperature();
    const double temp_hi = rep_hi.temperature();
    const double energy_lo = rep_lo.currentEnergy(weights);
    const double energy_hi = rep_hi.currentEnergy(weights);

    bool swap_ok = false;
    if (temp_lo <= 0.0) {
      swap_ok = (energy_hi < energy_lo);
    } else {
      const double exponent = ((1.0 / temp_lo) - (1.0 / temp_hi)) * (energy_lo - energy_hi);
      swap_ok = (exponent >= 0.0) || (unit(exchange_rng_) < std::exp(exponent));
    }
    if (swap_ok) {
      rep_lo.setTemperature(temp_hi);
      rep_hi.setTemperature(temp_lo);
      std::swap(temp_order_[slot], temp_order_[slot + 1]);
      ++exchange_accepts_;
    }
  }
}

void ParallelTemperingRunner::refreshGlobalBest(const RMCWeights &weights) {
  bool improved = false;
  for (const auto &replica : replicas_) {
    const double energy = replica->currentEnergy(weights);
    if (energy < best_chi2_) {
      best_chi2_ = energy;
      best_cell_ = replica->exportCell();
      improved = true;
    }
  }
  if (improved) {
    rounds_since_improvement_ = 0;
  } else {
    ++rounds_since_improvement_;
  }
}

void ParallelTemperingRunner::applyAdaptiveCooling() noexcept {
  if (!config_.adaptive_cooling || config_.cooling_stall_rounds == 0 ||
      rounds_since_improvement_ < config_.cooling_stall_rounds) {
    return;
  }
  const double factor = std::clamp(config_.cooling_factor, 0.1, 0.99);
  for (const auto &replica : replicas_) {
    const double cur_temp = replica->temperature();
    if (cur_temp > 0.0) {
      replica->setTemperature(std::max(temp_floor_, cur_temp * factor));
    }
  }
  rounds_since_improvement_ = 0;
}

std::shared_ptr<const RMCSnapshot>
ParallelTemperingRunner::captureSnapshot(double moves_per_sec) const {
  const RMCWeights weights = currentWeights();
  const auto &coldest = *replicas_[temp_order_[0]];

  auto snap = std::make_shared<RMCSnapshot>();
  snap->completed_rounds = completed_rounds_;
  snap->exchange_accepts = exchange_accepts_;
  snap->best_chi2 = best_chi2_;
  snap->current_chi2 = coldest.currentEnergy(weights);
  snap->pdf_chi2 = coldest.pdfChi2();
  snap->pad_chi2 = coldest.padChi2();
  snap->cn_penalty = coldest.cnPenalty();
  snap->sq_chi2 = coldest.sqChi2();
  snap->xrd_chi2 = coldest.xrdChi2();
  snap->moves_per_second = moves_per_sec;
  snap->best_cell = best_cell_;

  snap->replica_chi2.reserve(replicas_.size());
  snap->replica_temps.reserve(replicas_.size());
  for (const std::size_t rep_idx : temp_order_) {
    const auto &rep = *replicas_[rep_idx];
    snap->total_moves += rep.totalMoves();
    snap->accepted_moves += rep.acceptedMoves();
    snap->replica_chi2.push_back(rep.currentEnergy(weights));
    snap->replica_temps.push_back(rep.temperature());
  }
  snap->acceptance_rate =
      (snap->total_moves > 0)
          ? (static_cast<double>(snap->accepted_moves) / static_cast<double>(snap->total_moves))
          : 0.0;

  snap->pdf_bins = coldest.pdfBins();
  snap->pdf_total = coldest.pdfTotal();
  snap->pad_bins = coldest.padBins();
  snap->pad_total = coldest.padTotal();
  if (coldest.hasSqTargets()) {
    snap->sq_bins = coldest.sqBins();
    snap->sq_total = coldest.sqTotal();
  }
  if (coldest.hasXrdTargets()) {
    snap->xrd_bins = coldest.xrdBins();
    snap->xrd_total = coldest.xrdTotal();
  }
  return snap;
}

std::shared_ptr<const RMCSnapshot>
ParallelTemperingRunner::run(std::size_t max_rounds, const std::stop_token &stop_token,
                             const SnapshotCallback &on_snapshot,
                             std::size_t snapshot_interval_rounds) {
  const auto start_time = std::chrono::steady_clock::now();
  const std::size_t snap_every = std::max<std::size_t>(1, snapshot_interval_rounds);
  const std::size_t num_reps = replicas_.size();
  const std::size_t steps_per_round = config_.exchange_interval;

  for (std::size_t round = 0;
       (max_rounds == 0 || round < max_rounds) && !stop_token.stop_requested(); ++round) {
    const RMCWeights weights = currentWeights();

    if (num_reps == 1) {
      replicas_[0]->runSteps(steps_per_round, weights);
    } else {
      tbb::parallel_for(tbb::blocked_range<std::size_t>(0, num_reps),
                        [&](const tbb::blocked_range<std::size_t> &range) {
                          for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                            replicas_[idx]->runSteps(steps_per_round, weights);
                          }
                        });
    }

    performReplicaExchanges(weights);
    refreshGlobalBest(weights);
    applyAdaptiveCooling();
    ++completed_rounds_;

    if (on_snapshot && ((round + 1) % snap_every == 0)) {
      const double elapsed =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
      const auto total_m = static_cast<double>(completed_rounds_ * steps_per_round * num_reps);
      const double mps = (elapsed > 1e-9) ? (total_m / elapsed) : 0.0;
      on_snapshot(captureSnapshot(mps));
    }
  }

  const double elapsed =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - start_time).count();
  const auto total_m = static_cast<double>(completed_rounds_ * steps_per_round * num_reps);
  const double mps = (elapsed > 1e-9) ? (total_m / elapsed) : 0.0;
  return captureSnapshot(mps);
}

} // namespace correlation::inverse
