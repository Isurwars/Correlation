/**
 * @file BondedNeighborList.cpp
 * @brief Implementation of shared transactional bonded-neighbor graph.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/state/BondedNeighborList.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double MIN_BOND_DIST_SQ = 1e-18;

[[nodiscard]] std::array<double, 3> negateVec(std::array<double, 3> vec) noexcept {
  return {-vec[0], -vec[1], -vec[2]};
}

} // namespace

BondedNeighborList::BondedNeighborList(std::size_t num_species, std::vector<double> cutoff_sq,
                                       double max_cutoff) noexcept
    : num_species_(num_species), cutoff_sq_(std::move(cutoff_sq)), max_cutoff_(max_cutoff) {
  pending_primary_.reserve(32);
  pending_partner_.reserve(32);
}

std::expected<BondedNeighborList, InverseError>
BondedNeighborList::create(std::size_t num_species, std::vector<double> bond_cutoffs) {
  if (num_species == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "BondedNeighborList requires num_species > 0.",
    });
  }
  if (bond_cutoffs.size() != num_species * num_species) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "BondedNeighborList cutoff matrix must have size S*S.",
    });
  }

  std::vector<double> cut_sq(num_species * num_species, 0.0);
  double max_cut = 0.0;
  for (std::size_t i = 0; i < num_species; ++i) {
    for (std::size_t j = 0; j < num_species; ++j) {
      const double c_ij = bond_cutoffs[(i * num_species) + j];
      const double c_ji = bond_cutoffs[(j * num_species) + i];
      if (!std::isfinite(c_ij) || c_ij < 0.0 || !std::isfinite(c_ji) || c_ji < 0.0) {
        return std::unexpected(InverseError{
            .code = InverseErrorCode::InvalidConfiguration,
            .message = "Bond cutoffs must be finite and >= 0.",
        });
      }
      const double sym = std::max(c_ij, c_ji);
      cut_sq[(i * num_species) + j] = sym * sym;
      max_cut = std::max(max_cut, sym);
    }
  }

  return BondedNeighborList(num_species, std::move(cut_sq), max_cut);
}

void BondedNeighborList::initialize(const MutableCell &cell, const CellList &grid) {
  const std::size_t atom_count = cell.atomCount();
  neighbors_.assign(atom_count, {});
  has_pending_ = false;
  pending_primary_.clear();
  pending_partner_.clear();

  if (max_cutoff_ <= 0.0) {
    return;
  }

  const auto sp_span = cell.species();
  for (std::size_t i = 0; i < atom_count; ++i) {
    const auto pos_i = cell.position(i);
    const std::size_t row = static_cast<std::size_t>(sp_span[i]) * num_species_;
    grid.forEachCandidate(cell, pos_i, [&](std::size_t neigh_idx) {
      if (neigh_idx <= i) {
        return;
      }
      const double thresh_sq = cutoff_sq_[row + sp_span[neigh_idx]];
      if (thresh_sq <= 0.0) {
        return;
      }
      const auto delta = cell.minImageVector(pos_i, cell.position(neigh_idx));
      const double dist_sq = (delta[0] * delta[0]) + (delta[1] * delta[1]) + (delta[2] * delta[2]);
      if (dist_sq <= MIN_BOND_DIST_SQ || dist_sq >= thresh_sq) {
        return;
      }
      const double inv_dist = 1.0 / std::sqrt(dist_sq);
      const std::array<double, 3> unit{delta[0] * inv_dist, delta[1] * inv_dist,
                                       delta[2] * inv_dist};
      neighbors_[i].push_back({.neighbor = neigh_idx, .unit_vec = unit});
      neighbors_[neigh_idx].push_back({.neighbor = i, .unit_vec = negateVec(unit)});
    });
  }
}

void BondedNeighborList::findNeighborsFor(const MutableCell &cell, const CellList &grid,
                                          std::size_t atom_idx, std::uint16_t species,
                                          std::array<double, 3> pos, std::size_t partner_idx,
                                          std::uint16_t partner_species,
                                          std::vector<BondEntry> &out) const {
  out.clear();
  if (max_cutoff_ <= 0.0) {
    return;
  }
  const auto sp_span = cell.species();
  const std::size_t row = static_cast<std::size_t>(species) * num_species_;
  grid.forEachCandidate(cell, pos, [&](std::size_t neigh_idx) {
    if (neigh_idx == atom_idx) {
      return;
    }
    const std::uint16_t neigh_sp =
        (neigh_idx == partner_idx) ? partner_species : sp_span[neigh_idx];
    const double thresh_sq = cutoff_sq_[row + neigh_sp];
    if (thresh_sq <= 0.0) {
      return;
    }
    const auto delta = cell.minImageVector(pos, cell.position(neigh_idx));
    const double dist_sq = (delta[0] * delta[0]) + (delta[1] * delta[1]) + (delta[2] * delta[2]);
    if (dist_sq <= MIN_BOND_DIST_SQ || dist_sq >= thresh_sq) {
      return;
    }
    const double inv_dist = 1.0 / std::sqrt(dist_sq);
    out.push_back({
        .neighbor = neigh_idx,
        .unit_vec = {delta[0] * inv_dist, delta[1] * inv_dist, delta[2] * inv_dist},
    });
  });
}

void BondedNeighborList::proposeMove(const MutableCell &cell, const CellList &grid,
                                     const MoveProposal &move) {
  pending_move_ = move;
  has_pending_ = true;
  pending_primary_.clear();
  pending_partner_.clear();

  if (move.is_swap) {
    findNeighborsFor(cell, grid, move.atom_index, move.new_species, cell.position(move.atom_index),
                     move.swap_partner, move.old_species, pending_primary_);
    findNeighborsFor(cell, grid, move.swap_partner, move.old_species,
                     cell.position(move.swap_partner), move.atom_index, move.new_species,
                     pending_partner_);
    return;
  }

  constexpr std::size_t NO_PARTNER = std::numeric_limits<std::size_t>::max();
  findNeighborsFor(cell, grid, move.atom_index, move.old_species, move.new_pos, NO_PARTNER, 0,
                   pending_primary_);
}

void BondedNeighborList::removeNeighborEntry(std::size_t host_idx,
                                             std::size_t target_idx) noexcept {
  auto &list = neighbors_[host_idx];
  for (std::size_t i = 0; i < list.size(); ++i) {
    if (list[i].neighbor == target_idx) {
      list[i] = list.back();
      list.pop_back();
      return;
    }
  }
}

void BondedNeighborList::upsertNeighborEntry(std::size_t host_idx, BondEntry entry) {
  auto &list = neighbors_[host_idx];
  for (auto &existing : list) {
    if (existing.neighbor == entry.neighbor) {
      existing.unit_vec = entry.unit_vec;
      return;
    }
  }
  list.push_back(entry);
}

void BondedNeighborList::applySingleAtomUpdate(std::size_t atom_idx,
                                               const std::vector<BondEntry> &new_neighs) {
  for (const auto &old_entry : neighbors_[atom_idx]) {
    removeNeighborEntry(old_entry.neighbor, atom_idx);
  }
  neighbors_[atom_idx] = new_neighs;
  for (const auto &new_entry : new_neighs) {
    upsertNeighborEntry(new_entry.neighbor,
                        {.neighbor = atom_idx, .unit_vec = negateVec(new_entry.unit_vec)});
  }
}

void BondedNeighborList::commitMove() noexcept {
  if (!has_pending_) {
    return;
  }
  applySingleAtomUpdate(pending_move_.atom_index, pending_primary_);
  if (pending_move_.is_swap) {
    applySingleAtomUpdate(pending_move_.swap_partner, pending_partner_);
  }
  has_pending_ = false;
  pending_primary_.clear();
  pending_partner_.clear();
}

void BondedNeighborList::rejectMove() noexcept {
  has_pending_ = false;
  pending_primary_.clear();
  pending_partner_.clear();
}

} // namespace correlation::inverse
