/**
 * @file RMCConfig.hpp
 * @brief Configuration, live weights, and immutable snapshot payloads for incremental RMC.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "inverse/constraints/CoordinationConstraint.hpp"
#include "inverse/observables/IncrementalPAD.hpp"
#include "inverse/observables/IncrementalPDF.hpp"
#include "inverse/observables/IncrementalSQ.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Live-adjustable objective weights for joint PDF + PAD + CN (+ opt-in S(Q)) fitting.
 */
struct RMCWeights {
  double pdf_weight{1.0}; ///< Weight for g(r) / G(r) chi^2 (default ON).
  double pad_weight{1.0}; ///< Weight for PAD(theta) chi^2 (default ON).
  double cn_weight{1.0};  ///< Weight for coordination-window penalty.
  double sq_weight{0.0};  ///< Opt-in S(Q)/XRD weight (default OFF = 0.0).
};

/**
 * @brief Full configuration for a Parallel Tempering incremental RMC simulation.
 */
struct RMCConfig {
  IncrementalPDFConfig pdf_config;
  IncrementalPADConfig pad_config;
  IncrementalSQConfig sq_config;     ///< Opt-in S(Q) config (zero overhead when sq_weight == 0).
  std::vector<double> min_distances; ///< S x S hard r_min matrix (Angstroms).
  std::vector<double> bond_cutoffs;  ///< S x S bond cutoff matrix for PAD/CN (A).
  std::vector<CoordinationRule> coordination_rules; ///< Optional soft CN window rules.
  RMCWeights weights;                               ///< Initial objective weights.

  std::size_t num_replicas{4};        ///< Number of Parallel Tempering replicas (>= 1).
  double temp_min{0.01};              ///< Effective temperature of coldest replica (slot 0).
  double temp_max{0.5};               ///< Effective temperature of hottest replica (slot R-1).
  double initial_step_size{0.15};     ///< Initial max Cartesian displacement per axis (Angstroms).
  double min_step_size{0.01};         ///< Lower bound for adaptive displacement step size (A).
  double max_step_size{1.0};          ///< Upper bound for adaptive displacement step size (A).
  double swap_probability{0.05};      ///< Probability of proposing a chemical species swap.
  std::size_t exchange_interval{500}; ///< Trial moves per replica between PT swap rounds.
  std::size_t adapt_interval{250};    ///< Trial moves per replica between step-size updates.
  std::uint64_t seed{1337};           ///< Base deterministic PRNG seed.
};

/**
 * @brief Immutable telemetry and best-structure snapshot published to UI / CLI observers.
 */
struct RMCSnapshot {
  std::uint64_t total_moves{0};
  std::uint64_t accepted_moves{0};
  std::uint64_t completed_rounds{0};
  std::uint64_t exchange_accepts{0};
  double best_chi2{0.0};
  double current_chi2{0.0};
  double pdf_chi2{0.0};
  double pad_chi2{0.0};
  double cn_penalty{0.0};
  double sq_chi2{0.0};
  double acceptance_rate{0.0};
  double moves_per_second{0.0};
  std::vector<double> replica_chi2;
  std::vector<double> replica_temps;
  std::vector<double> pdf_bins;
  std::vector<double> pdf_total;
  std::vector<double> pad_bins;
  std::vector<double> pad_total;
  core::Cell best_cell;
};

} // namespace correlation::inverse
