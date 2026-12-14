/**
 * @file BondedNeighborList.hpp
 * @brief Shared transactional bonded-neighbor graph for IncrementalPAD and CoordinationConstraint.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Directed bond entry from an atom to a bonded neighbor with pre-normalized direction.
 */
struct BondEntry {
  std::size_t neighbor{0};
  std::array<double, 3> unit_vec{0.0, 0.0, 0.0}; ///< Unit vector pointing from center to neighbor.
};

/**
 * @brief Transactional per-atom bonded neighbor list with O(z) incremental updates.
 *
 * Shared by IncrementalPAD and CoordinationConstraint so bond discovery happens
 * once per trial move.
 */
class BondedNeighborList {
public:
  /**
   * @brief Creates and validates a BondedNeighborList from a symmetric S x S bond cutoff matrix.
   * @param num_species Number of chemical species S.
   * @param bond_cutoffs Flattened S x S cutoff matrix in Angstroms (0 disables bonds for a pair).
   * @return Validated BondedNeighborList or InverseError.
   */
  [[nodiscard]] static std::expected<BondedNeighborList, InverseError>
  create(std::size_t num_species, std::vector<double> bond_cutoffs);

  /**
   * @brief Rebuilds the full bonded neighbor list from scratch for @p cell.
   */
  void initialize(const MutableCell &cell, const CellList &grid);

  /**
   * @brief Computes proposed neighbor-list changes for @p move without mutating committed state.
   */
  void proposeMove(const MutableCell &cell, const CellList &grid, const MoveProposal &move);

  /**
   * @brief Commits the pending move to the adjacency lists in O(z) time.
   */
  void commitMove() noexcept;

  /**
   * @brief Discards the pending move in O(1) time.
   */
  void rejectMove() noexcept;

  /**
   * @brief Returns committed bonded neighbors of @p atom_idx.
   */
  [[nodiscard]] std::span<const BondEntry> neighbors(std::size_t atom_idx) const noexcept {
    return neighbors_[atom_idx];
  }

  /**
   * @brief Returns the pending move proposal.
   */
  [[nodiscard]] const MoveProposal &pendingMove() const noexcept { return pending_move_; }

  /**
   * @brief Returns the proposed new bonded neighbors of the primary moved atom.
   */
  [[nodiscard]] std::span<const BondEntry> pendingPrimaryNeighbors() const noexcept {
    return pending_primary_;
  }

  /**
   * @brief Returns the proposed new bonded neighbors of the swap partner (empty if not a swap).
   */
  [[nodiscard]] std::span<const BondEntry> pendingPartnerNeighbors() const noexcept {
    return pending_partner_;
  }

  [[nodiscard]] double maxCutoff() const noexcept { return max_cutoff_; }
  [[nodiscard]] std::size_t numSpecies() const noexcept { return num_species_; }

private:
  BondedNeighborList(std::size_t num_species, std::vector<double> cutoff_sq,
                     double max_cutoff) noexcept;

  void findNeighborsFor(const MutableCell &cell, const CellList &grid, std::size_t atom_idx,
                        std::uint16_t species, std::array<double, 3> pos, std::size_t partner_idx,
                        std::uint16_t partner_species, std::vector<BondEntry> &out) const;

  void applySingleAtomUpdate(std::size_t atom_idx, const std::vector<BondEntry> &new_neighs);
  void removeNeighborEntry(std::size_t host_idx, std::size_t target_idx) noexcept;
  void upsertNeighborEntry(std::size_t host_idx, BondEntry entry);

  std::size_t num_species_{0};
  std::vector<double> cutoff_sq_;
  double max_cutoff_{0.0};

  std::vector<std::vector<BondEntry>> neighbors_;

  // Transactional scratch state
  MoveProposal pending_move_{};
  std::vector<BondEntry> pending_primary_;
  std::vector<BondEntry> pending_partner_;
  bool has_pending_{false};
};

} // namespace correlation::inverse
