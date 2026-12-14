/**
 * @file CoordinationConstraint.cpp
 * @brief Implementation of incremental O(z) coordination-number window constraint.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/constraints/CoordinationConstraint.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace correlation::inverse {

namespace {

[[nodiscard]] double ruleViolationSq(int count, int min_cn, int max_cn) noexcept {
  if (count < min_cn) {
    const auto diff = static_cast<double>(min_cn - count);
    return diff * diff;
  }
  if (count > max_cn) {
    const auto diff = static_cast<double>(count - max_cn);
    return diff * diff;
  }
  return 0.0;
}

} // namespace

CoordinationConstraint::CoordinationConstraint(std::size_t num_species,
                                               std::vector<CoordinationRule> rules)
    : num_species_(num_species), rules_(std::move(rules)) {
  pending_deltas_.reserve(64);
  touched_atoms_.reserve(32);
}

std::expected<CoordinationConstraint, InverseError>
CoordinationConstraint::create(std::size_t num_species, std::vector<CoordinationRule> rules) {
  if (num_species == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "CoordinationConstraint requires num_species > 0.",
    });
  }
  for (const auto &rule : rules) {
    if (rule.center_species >= num_species) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "CoordinationRule center_species out of range.",
      });
    }
    if (rule.neighbor_species != CoordinationRule::ANY_SPECIES &&
        rule.neighbor_species >= num_species) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "CoordinationRule neighbor_species out of range.",
      });
    }
    if (rule.min_cn < 0 || rule.max_cn < rule.min_cn || !std::isfinite(rule.weight) ||
        rule.weight < 0.0) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "CoordinationRule has invalid min_cn/max_cn/weight.",
      });
    }
  }
  return CoordinationConstraint(num_species, std::move(rules));
}

void CoordinationConstraint::initialize(const MutableCell &cell, const BondedNeighborList &bonds) {
  const std::size_t atom_count = cell.atomCount();
  const auto sp_span = cell.species();
  cn_counts_.assign(atom_count * num_species_, 0);

  for (std::size_t i = 0; i < atom_count; ++i) {
    const std::size_t row = i * num_species_;
    for (const auto &entry : bonds.neighbors(i)) {
      ++cn_counts_[row + sp_span[entry.neighbor]];
    }
  }

  current_penalty_ = 0.0;
  for (std::size_t i = 0; i < atom_count; ++i) {
    current_penalty_ += atomPenalty(i, sp_span[i]);
  }
  proposed_penalty_ = current_penalty_;
  pending_deltas_.clear();
  touched_atoms_.clear();
}

int CoordinationConstraint::coordinationOf(std::size_t atom_idx,
                                           std::uint16_t neighbor_species) const noexcept {
  return cn_counts_[(atom_idx * num_species_) + neighbor_species];
}

double CoordinationConstraint::atomPenalty(std::size_t atom_idx,
                                           std::uint16_t atom_species) const noexcept {
  const std::size_t row = atom_idx * num_species_;
  double sum = 0.0;
  for (const auto &rule : rules_) {
    if (rule.center_species != atom_species) {
      continue;
    }
    int count = 0;
    if (rule.neighbor_species == CoordinationRule::ANY_SPECIES) {
      for (std::size_t sp_idx = 0; sp_idx < num_species_; ++sp_idx) {
        count += cn_counts_[row + sp_idx];
      }
    } else {
      count = cn_counts_[row + rule.neighbor_species];
    }
    sum += rule.weight * ruleViolationSq(count, rule.min_cn, rule.max_cn);
  }
  return sum;
}

void CoordinationConstraint::recordAtomDeltas(const AtomDeltaContext &ctx,
                                              std::span<const BondEntry> old_neighs,
                                              std::span<const BondEntry> new_neighs,
                                              const MutableCell &cell) {
  const auto sp_span = cell.species();
  touched_atoms_.push_back(ctx.atom_idx);

  for (const auto &entry : old_neighs) {
    const std::size_t neigh = entry.neighbor;
    pending_deltas_.push_back(
        {.atom_idx = ctx.atom_idx, .neighbor_species = sp_span[neigh], .delta = -1});
    if (neigh != ctx.partner_idx) {
      pending_deltas_.push_back(
          {.atom_idx = neigh, .neighbor_species = ctx.old_species, .delta = -1});
      touched_atoms_.push_back(neigh);
    }
  }

  for (const auto &entry : new_neighs) {
    const std::size_t neigh = entry.neighbor;
    const std::uint16_t neigh_new_sp =
        (neigh == ctx.partner_idx) ? ctx.partner_new_species : sp_span[neigh];
    pending_deltas_.push_back(
        {.atom_idx = ctx.atom_idx, .neighbor_species = neigh_new_sp, .delta = 1});
    if (neigh != ctx.partner_idx) {
      pending_deltas_.push_back(
          {.atom_idx = neigh, .neighbor_species = ctx.new_species, .delta = 1});
      touched_atoms_.push_back(neigh);
    }
  }
}

double CoordinationConstraint::proposeMove(const MutableCell &cell,
                                           const BondedNeighborList &bonds) {
  pending_deltas_.clear();
  touched_atoms_.clear();
  pending_move_ = bonds.pendingMove();

  if (rules_.empty()) {
    proposed_penalty_ = current_penalty_;
    return 0.0;
  }

  if (pending_move_.is_swap) {
    const AtomDeltaContext primary_ctx{
        .atom_idx = pending_move_.atom_index,
        .old_species = pending_move_.old_species,
        .new_species = pending_move_.new_species,
        .partner_idx = pending_move_.swap_partner,
        .partner_new_species = pending_move_.old_species,
    };
    const AtomDeltaContext partner_ctx{
        .atom_idx = pending_move_.swap_partner,
        .old_species = pending_move_.new_species,
        .new_species = pending_move_.old_species,
        .partner_idx = pending_move_.atom_index,
        .partner_new_species = pending_move_.new_species,
    };
    recordAtomDeltas(primary_ctx, bonds.neighbors(pending_move_.atom_index),
                     bonds.pendingPrimaryNeighbors(), cell);
    recordAtomDeltas(partner_ctx, bonds.neighbors(pending_move_.swap_partner),
                     bonds.pendingPartnerNeighbors(), cell);
  } else {
    constexpr std::size_t NO_PARTNER = std::numeric_limits<std::size_t>::max();
    const AtomDeltaContext disp_ctx{
        .atom_idx = pending_move_.atom_index,
        .old_species = pending_move_.old_species,
        .new_species = pending_move_.old_species,
        .partner_idx = NO_PARTNER,
        .partner_new_species = 0,
    };
    recordAtomDeltas(disp_ctx, bonds.neighbors(pending_move_.atom_index),
                     bonds.pendingPrimaryNeighbors(), cell);
  }

  std::ranges::sort(touched_atoms_);
  const auto unique_end = std::ranges::unique(touched_atoms_).begin();
  touched_atoms_.erase(unique_end, touched_atoms_.end());

  const auto sp_span = cell.species();
  double old_partial = 0.0;
  for (const std::size_t idx : touched_atoms_) {
    old_partial += atomPenalty(idx, sp_span[idx]);
  }

  for (const auto &entry : pending_deltas_) {
    cn_counts_[(entry.atom_idx * num_species_) + entry.neighbor_species] += entry.delta;
  }

  double new_partial = 0.0;
  for (const std::size_t idx : touched_atoms_) {
    std::uint16_t eff_sp = sp_span[idx];
    if (pending_move_.is_swap) {
      if (idx == pending_move_.atom_index) {
        eff_sp = pending_move_.new_species;
      } else if (idx == pending_move_.swap_partner) {
        eff_sp = pending_move_.old_species;
      }
    }
    new_partial += atomPenalty(idx, eff_sp);
  }

  const double delta = new_partial - old_partial;
  proposed_penalty_ = current_penalty_ + delta;
  return delta;
}

void CoordinationConstraint::commitMove() noexcept {
  current_penalty_ = proposed_penalty_;
  pending_deltas_.clear();
  touched_atoms_.clear();
}

void CoordinationConstraint::rejectMove() noexcept {
  for (const auto &entry : pending_deltas_) {
    cn_counts_[(entry.atom_idx * num_species_) + entry.neighbor_species] -= entry.delta;
  }
  proposed_penalty_ = current_penalty_;
  pending_deltas_.clear();
  touched_atoms_.clear();
}

} // namespace correlation::inverse
