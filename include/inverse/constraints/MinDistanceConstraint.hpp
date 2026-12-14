/**
 * @file MinDistanceConstraint.hpp
 * @brief Fast hard-sphere minimum-approach-distance (r_min^{ab}) early-reject constraint.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Enforces hard minimum pair distances r_min^{ab} between chemical species.
 */
class MinDistanceConstraint {
public:
  /**
   * @brief Constructs a validated symmetric r_min matrix of size num_species x num_species.
   * @param num_species Number of chemical species S.
   * @param min_distances Flattened S x S matrix of non-negative cutoffs in Angstroms.
   * @return Validated MinDistanceConstraint or InverseError.
   */
  [[nodiscard]] static std::expected<MinDistanceConstraint, InverseError>
  create(std::size_t num_species, std::vector<double> min_distances);

  /**
   * @brief Returns true if the proposed move satisfies all r_min^{ab} constraints.
   */
  [[nodiscard]] bool isMoveValid(const MutableCell &cell, const CellList &grid,
                                 const MoveProposal &move) const noexcept;

  /**
   * @brief Verifies that no pair in the entire cell violates r_min^{ab}.
   */
  [[nodiscard]] bool isCellValid(const MutableCell &cell, const CellList &grid) const noexcept;

  /**
   * @brief Returns the maximum r_min cutoff across all species pairs.
   */
  [[nodiscard]] double maxCutoff() const noexcept { return max_cutoff_; }

private:
  MinDistanceConstraint(std::size_t num_species, std::vector<double> min_dist_sq,
                        double max_cutoff) noexcept;

  [[nodiscard]] bool checkAtomAt(const MutableCell &cell, const CellList &grid,
                                 std::size_t atom_idx, std::uint16_t species,
                                 std::array<double, 3> pos, std::size_t ignore_idx) const noexcept;

  std::size_t num_species_{0};
  std::vector<double> min_dist_sq_;
  double max_cutoff_{0.0};
};

} // namespace correlation::inverse
