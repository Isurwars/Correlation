/**
 * @file MutableCell.hpp
 * @brief Cache-aligned Structure-of-Arrays (SoA) mutable periodic cell for incremental RMC.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "inverse/InverseError.hpp"
#include "math/LinearAlgebra.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Describes an atomic displacement or two-atom chemical species swap proposal.
 */
struct MoveProposal {
  std::size_t atom_index{0};
  std::array<double, 3> old_pos{0.0, 0.0, 0.0};
  std::array<double, 3> new_pos{0.0, 0.0, 0.0};
  std::uint16_t old_species{0};
  std::uint16_t new_species{0};
  bool is_swap{false};
  std::size_t swap_partner{0};
};

/**
 * @brief High-throughput mutable periodic cell storing double-precision SoA coordinates.
 *
 * Designed for drift-free incremental Monte Carlo updates over millions of moves,
 * even when Correlation is compiled with USE_SINGLE_PRECISION=ON.
 */
class alignas(64) MutableCell {
public:
  /**
   * @brief Constructs a MutableCell from a core::Cell, wrapping all atoms into [0, 1)^3.
   * @param cell Input simulation cell with positive volume and at least one atom.
   * @return MutableCell on success, or InverseError on empty/degenerate cell.
   */
  [[nodiscard]] static std::expected<MutableCell, InverseError> fromCell(const core::Cell &cell);

  /**
   * @brief Exports the current atomic state back into an immutable core::Cell snapshot.
   * @return Equivalent core::Cell with current lattice, elements, and positions.
   */
  [[nodiscard]] core::Cell toCell() const;

  [[nodiscard]] std::span<const double> x() const noexcept { return x_; }
  [[nodiscard]] std::span<const double> y() const noexcept { return y_; }
  [[nodiscard]] std::span<const double> z() const noexcept { return z_; }
  [[nodiscard]] std::span<const std::uint16_t> species() const noexcept { return species_; }

  [[nodiscard]] std::size_t atomCount() const noexcept { return x_.size(); }
  [[nodiscard]] std::size_t speciesCount() const noexcept { return element_symbols_.size(); }
  [[nodiscard]] const std::vector<std::string> &elementSymbols() const noexcept {
    return element_symbols_;
  }
  [[nodiscard]] std::span<const std::size_t> speciesCounts() const noexcept {
    return species_counts_;
  }

  [[nodiscard]] double volume() const noexcept { return volume_; }
  [[nodiscard]] const math::Matrix3<double> &lattice() const noexcept { return lattice_; }
  [[nodiscard]] const math::Matrix3<double> &inverseLattice() const noexcept {
    return inv_lattice_;
  }
  [[nodiscard]] std::array<double, 3> perpendicularWidths() const noexcept { return perp_widths_; }
  [[nodiscard]] bool isOrthorhombic() const noexcept { return is_orthorhombic_; }

  /**
   * @brief Returns the Cartesian position of atom @p index.
   */
  [[nodiscard]] std::array<double, 3> position(std::size_t index) const noexcept {
    return {x_[index], y_[index], z_[index]};
  }

  /**
   * @brief Wraps a Cartesian position into the primary periodic cell [0, 1)^3.
   */
  [[nodiscard]] std::array<double, 3> wrapPosition(std::array<double, 3> pos) const noexcept;

  /**
   * @brief Converts a Cartesian position to fractional coordinates in [0, 1)^3.
   */
  [[nodiscard]] std::array<double, 3> toFractional(std::array<double, 3> pos) const noexcept;

  /**
   * @brief Computes the minimum-image displacement vector (pos_b - pos_a) under PBC.
   */
  [[nodiscard]] std::array<double, 3> minImageVector(std::array<double, 3> pos_a,
                                                     std::array<double, 3> pos_b) const noexcept;

  /**
   * @brief Computes the squared minimum-image distance between two Cartesian points.
   */
  [[nodiscard]] double minImageDistanceSq(std::array<double, 3> pos_a,
                                          std::array<double, 3> pos_b) const noexcept;

  /**
   * @brief Applies an accepted single-atom displacement or species swap in-place.
   */
  void applyMove(const MoveProposal &move) noexcept;

private:
  math::Matrix3<double> lattice_;
  math::Matrix3<double> inv_lattice_;
  std::array<double, 3> perp_widths_{0.0, 0.0, 0.0};
  double volume_{0.0};
  bool is_orthorhombic_{false};

  std::vector<std::string> element_symbols_;
  std::vector<std::size_t> species_counts_;
  std::vector<double> x_;
  std::vector<double> y_;
  std::vector<double> z_;
  std::vector<std::uint16_t> species_;
};

} // namespace correlation::inverse
