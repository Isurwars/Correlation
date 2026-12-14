/**
 * @file CoordinationConstraint.hpp
 * @brief Incremental soft coordination-number window constraint sharing BondedNeighborList.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/state/BondedNeighborList.hpp"
#include "inverse/state/MutableCell.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Per-species-pair coordination window [min_cn, max_cn] with quadratic penalty weight.
 */
struct CoordinationRule {
  std::uint16_t center_species{0};
  std::uint16_t neighbor_species{0}; ///< Or kAnySpecies for total coordination of center_species.
  int min_cn{0};
  int max_cn{12};
  double weight{1.0};

  static constexpr std::uint16_t ANY_SPECIES = 0xFFFFU;
};

/**
 * @brief Incremental coordination-number penalty term updated in O(z) from BondedNeighborList.
 *
 * Computes sum_i sum_r w_r * violation(z_{i,r}, [min_cn, max_cn])^2.
 */
class CoordinationConstraint {
public:
  /**
   * @brief Creates and validates a CoordinationConstraint from a list of rules.
   */
  [[nodiscard]] static std::expected<CoordinationConstraint, InverseError>
  create(std::size_t num_species, std::vector<CoordinationRule> rules);

  /**
   * @brief Initializes per-atom partial coordination counts from committed BondedNeighborList.
   */
  void initialize(const MutableCell &cell, const BondedNeighborList &bonds);

  /**
   * @brief Computes the penalty delta for the move currently pending in @p bonds.
   * @return Proposed delta penalty (new_penalty - current_penalty).
   */
  [[nodiscard]] double proposeMove(const MutableCell &cell, const BondedNeighborList &bonds);

  /**
   * @brief Commits the buffered coordination-count deltas in O(z) time.
   */
  void commitMove() noexcept;

  /**
   * @brief Discards the buffered deltas in O(1) time.
   */
  void rejectMove() noexcept;

  [[nodiscard]] double currentPenalty() const noexcept { return current_penalty_; }

  /**
   * @brief Returns the committed coordination count of @p atom_idx with @p neighbor_species.
   */
  [[nodiscard]] int coordinationOf(std::size_t atom_idx,
                                   std::uint16_t neighbor_species) const noexcept;

private:
  struct CountDelta {
    std::size_t atom_idx{0};
    std::uint16_t neighbor_species{0};
    int delta{0};
  };

  struct AtomDeltaContext {
    std::size_t atom_idx{0};
    std::uint16_t old_species{0};
    std::uint16_t new_species{0};
    std::size_t partner_idx{0};
    std::uint16_t partner_new_species{0};
  };

  CoordinationConstraint(std::size_t num_species, std::vector<CoordinationRule> rules);

  [[nodiscard]] double atomPenalty(std::size_t atom_idx, std::uint16_t atom_species) const noexcept;
  void recordAtomDeltas(const AtomDeltaContext &ctx, std::span<const BondEntry> old_neighs,
                        std::span<const BondEntry> new_neighs, const MutableCell &cell);

  std::size_t num_species_{0};
  std::vector<CoordinationRule> rules_;
  std::vector<int> cn_counts_; // [atom_idx * num_species_ + neighbor_species]

  // Scratch buffers
  std::vector<CountDelta> pending_deltas_;
  std::vector<std::size_t> touched_atoms_;
  MoveProposal pending_move_{};
  double current_penalty_{0.0};
  double proposed_penalty_{0.0};
};

} // namespace correlation::inverse
