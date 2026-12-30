/**
 * @file RMCReplica.hpp
 * @brief Cache-aligned, lock-free single replica for incremental RMC + Parallel Tempering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/constraints/CoordinationConstraint.hpp"
#include "inverse/constraints/MinDistanceConstraint.hpp"
#include "inverse/engine/RMCConfig.hpp"
#include "inverse/observables/IncrementalPAD.hpp"
#include "inverse/observables/IncrementalPDF.hpp"
#include "inverse/observables/IncrementalSQ.hpp"
#include "inverse/observables/IncrementalXRD.hpp"
#include "inverse/state/BondedNeighborList.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <memory>
#include <random>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Self-contained, cache-line-aligned RMC replica with zero shared mutable state.
 */
class alignas(64) RMCReplica {
  struct PassKey {};

public:
  RMCReplica(PassKey /*key*/, MutableCell cell, CellList grid, BondedNeighborList bonds,
             MinDistanceConstraint min_dist, CoordinationConstraint cn_constraint,
             IncrementalPDF pdf, IncrementalPAD pad, IncrementalSQ sq_obs, IncrementalXRD xrd_obs,
             const RMCConfig &config, double temperature, std::uint64_t seed);

  /**
   * @brief Creates and initializes a replica from an initial cell, config, temperature, and seed.
   */
  [[nodiscard]] static std::expected<std::unique_ptr<RMCReplica>, InverseError>
  create(const core::Cell &initial_cell, const RMCConfig &config, double temperature,
         std::uint64_t seed);

  /**
   * @brief Executes @p num_steps Metropolis trial moves using the supplied live weights.
   */
  void runSteps(std::size_t num_steps, const RMCWeights &weights);

  /**
   * @brief Samples dry-run trial moves (immediately rejected) to estimate median |delta E|.
   */
  [[nodiscard]] double estimateMedianDeltaE(const RMCWeights &weights,
                                            std::size_t num_samples = 200);

  [[nodiscard]] double temperature() const noexcept { return temperature_; }
  void setTemperature(double temp) noexcept { temperature_ = temp; }

  [[nodiscard]] double currentEnergy(const RMCWeights &weights) const noexcept;
  [[nodiscard]] double pdfChi2() const noexcept { return pdf_.currentChi2(); }
  [[nodiscard]] double padChi2() const noexcept { return pad_.currentChi2(); }
  [[nodiscard]] double cnPenalty() const noexcept { return cn_constraint_.currentPenalty(); }
  [[nodiscard]] double sqChi2() const noexcept { return sq_.currentChi2(); }
  [[nodiscard]] double xrdChi2() const noexcept { return xrd_.currentChi2(); }
  [[nodiscard]] double mlipEnergyEv() const noexcept { return current_mlip_energy_ev_; }

  [[nodiscard]] std::uint64_t totalMoves() const noexcept { return total_moves_; }
  [[nodiscard]] std::uint64_t acceptedMoves() const noexcept { return accepted_moves_; }
  [[nodiscard]] double stepSize() const noexcept { return step_size_; }

  [[nodiscard]] const std::vector<double> &pdfBins() const noexcept { return pdf_.bins(); }
  [[nodiscard]] std::vector<double> pdfTotal() const { return pdf_.totalG(); }
  [[nodiscard]] const std::vector<double> &padBins() const noexcept { return pad_.bins(); }
  [[nodiscard]] std::vector<double> padTotal() const { return pad_.totalPAD(); }
  [[nodiscard]] bool hasSqTargets() const noexcept { return sq_.hasActiveTargets(); }
  [[nodiscard]] const std::vector<double> &sqBins() const noexcept { return sq_.qBins(); }
  [[nodiscard]] std::vector<double> sqTotal() const { return sq_.computeSQ(pdf_); }
  [[nodiscard]] bool hasXrdTargets() const noexcept { return xrd_.hasActiveTargets(); }
  [[nodiscard]] const std::vector<double> &xrdBins() const noexcept { return xrd_.thetaBins(); }
  [[nodiscard]] std::vector<double> xrdTotal() const { return xrd_.computeXRD(pdf_); }
  [[nodiscard]] core::Cell exportCell() const { return cell_.toCell(); }

private:
  struct ActiveFlags {
    bool use_bonds{false};
    bool use_sq{false};
    bool use_xrd{false};
    bool use_mlip{false};
  };

  [[nodiscard]] MoveProposal sampleProposal();
  [[nodiscard]] MoveProposal sampleArcProposal(std::size_t atom_idx);
  [[nodiscard]] MoveProposal sampleMultiScaleDisplacement(std::size_t atom_idx);
  [[nodiscard]] double evaluateMlipDelta(const MoveProposal &move, const RMCWeights &weights);
  void commitProposal(const MoveProposal &move, ActiveFlags flags) noexcept;
  void rejectProposal(ActiveFlags flags) noexcept;
  void adaptStepSize() noexcept;

  MutableCell cell_;
  CellList grid_;
  BondedNeighborList bonds_;
  MinDistanceConstraint min_dist_;
  CoordinationConstraint cn_constraint_;
  IncrementalPDF pdf_;
  IncrementalPAD pad_;
  IncrementalSQ sq_;
  IncrementalXRD xrd_;

  std::mt19937_64 rng_;
  double temperature_{1.0};
  double step_size_{0.15};
  double min_step_size_{0.01};
  double max_step_size_{1.0};
  double swap_probability_{0.0};
  double arc_move_probability_{0.25};
  std::size_t adapt_interval_{250};

  std::uint64_t total_moves_{0};
  std::uint64_t accepted_moves_{0};
  std::size_t window_moves_{0};
  std::size_t window_accepts_{0};

  const mlip::MLIPInterface *mlip_model_{nullptr};
  double mlip_beta_{1.0};
  std::size_t mlip_eval_stride_{1U};
  double current_mlip_energy_ev_{0.0};
  double proposed_mlip_energy_ev_{0.0};
};

} // namespace correlation::inverse
