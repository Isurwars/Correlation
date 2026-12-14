/**
 * @file CellList.hpp
 * @brief Periodic spatial cell-linked list supporting O(1) incremental atom updates.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/state/MutableCell.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Fractional-space 3D linked-cell spatial grid for periodic orthorhombic/triclinic cells.
 *
 * Uses fractional bins so both orthorhombic and triclinic periodic cells map uniformly
 * to a 3D grid whose cell perpendicular widths are at least @p cutoff_radius.
 */
class CellList {
public:
  /**
   * @brief Builds a spatial cell-linked list over all atoms in @p cell.
   * @param cell Periodic simulation cell.
   * @param cutoff_radius Maximum neighbor query radius in Angstroms.
   */
  CellList(const MutableCell &cell, double cutoff_radius);

  /**
   * @brief Updates the cell membership of a moved atom in O(1) time.
   * @param atom_idx Index of the moved atom.
   * @param cell Cell providing fractional coordinate conversion.
   * @param new_pos New wrapped Cartesian position.
   */
  void updateAtom(std::size_t atom_idx, const MutableCell &cell,
                  std::array<double, 3> new_pos) noexcept;

  /**
   * @brief Rebuilds the entire grid from @p cell (e.g., after a volume scaling move).
   */
  void rebuild(const MutableCell &cell);

  /**
   * @brief Returns the grid dimensions {nx, ny, nz}.
   */
  [[nodiscard]] std::array<int, 3> gridDims() const noexcept { return {nx_, ny_, nz_}; }

  /**
   * @brief Iterates over all candidate neighbor atom indices in the 27-cell stencil around @p pos.
   *
   * When any grid dimension is < 3, the stencil avoids visiting duplicate bins so each
   * atom is yielded at most once.
   *
   * @tparam Callback Callable with signature void(std::size_t neighbor_idx).
   * @param cell Cell providing fractional coordinate conversion.
   * @param pos Query Cartesian position.
   * @param callback Callback invoked for each candidate atom index.
   */
  template <typename Callback>
  void forEachCandidate(const MutableCell &cell, std::array<double, 3> pos,
                        const Callback &callback) const noexcept {
    const auto [cell_x, cell_y, cell_z] = fractionalToCoords(cell.toFractional(pos));
    const int offset_x_min = (nx_ >= 3) ? -1 : 0;
    const int offset_x_max = (nx_ >= 3) ? 1 : (nx_ - 1);
    const int offset_y_min = (ny_ >= 3) ? -1 : 0;
    const int offset_y_max = (ny_ >= 3) ? 1 : (ny_ - 1);
    const int offset_z_min = (nz_ >= 3) ? -1 : 0;
    const int offset_z_max = (nz_ >= 3) ? 1 : (nz_ - 1);

    for (int off_x = offset_x_min; off_x <= offset_x_max; ++off_x) {
      const int idx_x = wrapIndex(cell_x + off_x, nx_);
      for (int off_y = offset_y_min; off_y <= offset_y_max; ++off_y) {
        const int idx_y = wrapIndex(cell_y + off_y, ny_);
        for (int off_z = offset_z_min; off_z <= offset_z_max; ++off_z) {
          const int idx_z = wrapIndex(cell_z + off_z, nz_);
          const std::size_t bin = linearBin(idx_x, idx_y, idx_z);
          for (int cur = head_[bin]; cur != EMPTY_BIN; cur = next_[static_cast<std::size_t>(cur)]) {
            callback(static_cast<std::size_t>(cur));
          }
        }
      }
    }
  }

private:
  static constexpr int EMPTY_BIN = -1;

  [[nodiscard]] static int wrapIndex(int idx, int dim) noexcept {
    if (idx < 0) {
      return idx + dim;
    }
    if (idx >= dim) {
      return idx - dim;
    }
    return idx;
  }

  [[nodiscard]] std::array<int, 3> fractionalToCoords(std::array<double, 3> frac) const noexcept;
  [[nodiscard]] std::size_t linearBin(int idx_x, int idx_y, int idx_z) const noexcept {
    return ((static_cast<std::size_t>(idx_x) * static_cast<std::size_t>(ny_)) +
            static_cast<std::size_t>(idx_y)) *
               static_cast<std::size_t>(nz_) +
           static_cast<std::size_t>(idx_z);
  }

  void insertAtom(std::size_t atom_idx, std::size_t bin) noexcept;
  void removeAtom(std::size_t atom_idx, std::size_t bin) noexcept;

  double cutoff_{1.0};
  int nx_{1};
  int ny_{1};
  int nz_{1};
  std::vector<int> head_;
  std::vector<int> next_;
  std::vector<int> prev_;
  std::vector<std::size_t> atom_bin_;
};

} // namespace correlation::inverse
