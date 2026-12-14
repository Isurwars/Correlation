/**
 * @file MinDistanceConstraint.cpp
 * @brief Implementation of hard-sphere minimum approach distance early-reject constraint.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/constraints/MinDistanceConstraint.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace correlation::inverse {

MinDistanceConstraint::MinDistanceConstraint(std::size_t num_species,
                                             std::vector<double> min_dist_sq,
                                             double max_cutoff) noexcept
    : num_species_(num_species), min_dist_sq_(std::move(min_dist_sq)), max_cutoff_(max_cutoff) {}

std::expected<MinDistanceConstraint, InverseError>
MinDistanceConstraint::create(std::size_t num_species, std::vector<double> min_distances) {
  if (num_species == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "MinDistanceConstraint requires num_species > 0.",
    });
  }
  if (min_distances.size() != num_species * num_species) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "MinDistanceConstraint matrix must have size S*S.",
    });
  }

  std::vector<double> dist_sq(num_species * num_species, 0.0);
  double max_cut = 0.0;
  for (std::size_t i = 0; i < num_species; ++i) {
    for (std::size_t j = 0; j < num_species; ++j) {
      const double d_ij = min_distances[(i * num_species) + j];
      const double d_ji = min_distances[(j * num_species) + i];
      if (!std::isfinite(d_ij) || d_ij < 0.0 || !std::isfinite(d_ji) || d_ji < 0.0) {
        return std::unexpected(InverseError{
            .code = InverseErrorCode::InvalidConfiguration,
            .message = "Minimum distances must be finite and >= 0.",
        });
      }
      const double sym = std::max(d_ij, d_ji);
      dist_sq[(i * num_species) + j] = sym * sym;
      max_cut = std::max(max_cut, sym);
    }
  }

  return MinDistanceConstraint(num_species, std::move(dist_sq), max_cut);
}

bool MinDistanceConstraint::checkAtomAt(const MutableCell &cell, const CellList &grid,
                                        std::size_t atom_idx, std::uint16_t species,
                                        std::array<double, 3> pos,
                                        std::size_t ignore_idx) const noexcept {
  if (max_cutoff_ <= 0.0) {
    return true;
  }
  const auto sp_span = cell.species();
  const std::size_t row_offset = static_cast<std::size_t>(species) * num_species_;
  bool valid = true;

  grid.forEachCandidate(cell, pos, [&](std::size_t neigh_idx) noexcept {
    if (!valid || neigh_idx == atom_idx || neigh_idx == ignore_idx) {
      return;
    }
    const double thresh_sq = min_dist_sq_[row_offset + sp_span[neigh_idx]];
    if (thresh_sq <= 0.0) {
      return;
    }
    if (cell.minImageDistanceSq(pos, cell.position(neigh_idx)) < thresh_sq) {
      valid = false;
    }
  });
  return valid;
}

bool MinDistanceConstraint::isMoveValid(const MutableCell &cell, const CellList &grid,
                                        const MoveProposal &move) const noexcept {
  if (max_cutoff_ <= 0.0) {
    return true;
  }
  if (move.is_swap) {
    const bool first_ok = checkAtomAt(cell, grid, move.atom_index, move.new_species,
                                      cell.position(move.atom_index), move.swap_partner);
    if (!first_ok) {
      return false;
    }
    return checkAtomAt(cell, grid, move.swap_partner, move.old_species,
                       cell.position(move.swap_partner), move.atom_index);
  }
  return checkAtomAt(cell, grid, move.atom_index, move.old_species, move.new_pos,
                     std::numeric_limits<std::size_t>::max());
}

bool MinDistanceConstraint::isCellValid(const MutableCell &cell,
                                        const CellList &grid) const noexcept {
  if (max_cutoff_ <= 0.0) {
    return true;
  }
  const auto sp_span = cell.species();
  const std::size_t atom_count = cell.atomCount();
  for (std::size_t i = 0; i < atom_count; ++i) {
    if (!checkAtomAt(cell, grid, i, sp_span[i], cell.position(i),
                     std::numeric_limits<std::size_t>::max())) {
      return false;
    }
  }
  return true;
}

} // namespace correlation::inverse
