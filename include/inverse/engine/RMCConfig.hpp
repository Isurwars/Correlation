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
#include "inverse/observables/IncrementalXRD.hpp"
#include "mlip/MLIPInterface.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Live-adjustable objective weights for joint PDF + PAD + CN (+ opt-in S(Q)) fitting.
 */
struct RMCWeights {
  double pdf_weight{1.0};  ///< Weight for g(r) / G(r) chi^2 (default ON).
  double pad_weight{1.0};  ///< Weight for PAD(theta) chi^2 (default ON).
  double cn_weight{1.0};   ///< Weight for coordination-window penalty.
  double sq_weight{0.0};   ///< Opt-in S(Q) weight (0.0 disables S(Q) evaluation).
  double xrd_weight{0.0};  ///< Opt-in XRD I(2theta) weight (0.0 disables XRD evaluation).
  double mlip_weight{0.0}; ///< Opt-in Hybrid RMC MLIP energy weight (0.0 disables MLIP term).
};

/**
 * @brief Full configuration for a Parallel Tempering incremental RMC simulation.
 */
struct RMCConfig {
  IncrementalPDFConfig pdf_config;
  IncrementalPADConfig pad_config;
  IncrementalSQConfig sq_config;     ///< Opt-in S(Q) config (zero overhead when sq_weight == 0).
  IncrementalXRDConfig xrd_config;   ///< Opt-in XRD config (zero overhead when xrd_weight == 0).
  std::vector<double> min_distances; ///< S x S hard r_min matrix (Angstroms).
  std::vector<double> bond_cutoffs;  ///< S x S bond cutoff matrix for PAD/CN (A).
  std::vector<CoordinationRule> coordination_rules; ///< Optional soft CN window rules.
  RMCWeights weights;                               ///< Initial objective weights.

  std::size_t num_replicas{4};        ///< Number of Parallel Tempering replicas (>= 1).
  double temp_min{0.01};              ///< Effective temperature of coldest PT replica.
  double temp_max{0.5};               ///< Effective temperature of hottest PT replica.
  double initial_step_size{0.15};     ///< Initial max Cartesian displacement per axis (Angstroms).
  double min_step_size{0.03};         ///< Lower bound for adaptive displacement step size (A).
  double max_step_size{1.0};          ///< Upper bound for adaptive displacement step size (A).
  double swap_probability{0.05};      ///< Probability of proposing a chemical species swap.
  double arc_move_probability{0.25};  ///< Probability of bond-preserving spherical-arc PAD move.
  std::size_t exchange_interval{500}; ///< Trial moves per replica between PT swap rounds.
  std::size_t adapt_interval{250};    ///< Trial moves per replica between step-size updates.
  bool auto_calibrate_temperature{false}; ///< Calibrate PT ladder from median |dE| at startup.
  bool adaptive_cooling{true};            ///< Cool PT ladder automatically when best chi^2 stalls.
  std::size_t cooling_stall_rounds{8};    ///< Stalled rounds before applying cooling_factor.
  double cooling_factor{0.75};            ///< Multiplicative temperature decay factor on stall.
  bool greedy_coldest_replica{true};      ///< Slot 0 runs T=0 greedy quench when num_replicas >= 2.
  std::uint64_t seed{1337};               ///< Base deterministic PRNG seed.
  const mlip::MLIPInterface *mlip_model{nullptr}; ///< Optional MLIP for Hybrid RMC energy penalty.
  double mlip_temperature_k{300.0}; ///< Physical temperature T (K) for MLIP Boltzmann factor.
  std::size_t mlip_eval_stride{1U}; ///< Evaluate MLIP every N valid trial moves (>= 1).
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
  double xrd_chi2{0.0};
  double mlip_energy_ev{0.0};
  double acceptance_rate{0.0};
  double moves_per_second{0.0};
  std::vector<double> replica_chi2;
  std::vector<double> replica_temps;
  std::vector<double> pdf_bins;
  std::vector<double> pdf_total;
  std::vector<double> pad_bins;
  std::vector<double> pad_total;
  std::vector<double> sq_bins;
  std::vector<double> sq_total;
  std::vector<double> xrd_bins;
  std::vector<double> xrd_total;
  core::Cell best_cell;
};

} // namespace correlation::inverse
