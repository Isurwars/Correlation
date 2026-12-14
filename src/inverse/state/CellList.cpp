/**
 * @file CellList.cpp
 * @brief Implementation of the periodic fractional-space linked-cell spatial grid.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/state/CellList.hpp"

#include <algorithm>
#include <cmath>

namespace correlation::inverse {

namespace {

[[nodiscard]] int computeGridAxisDim(double perp_width, double cutoff) noexcept {
  if (cutoff <= 0.0 || perp_width <= cutoff) {
    return 1;
  }
  return std::max(1, static_cast<int>(std::floor(perp_width / cutoff)));
}

} // namespace

CellList::CellList(const MutableCell &cell, double cutoff_radius) : cutoff_(cutoff_radius) {
  rebuild(cell);
}

void CellList::rebuild(const MutableCell &cell) {
  const auto widths = cell.perpendicularWidths();
  nx_ = computeGridAxisDim(widths[0], cutoff_);
  ny_ = computeGridAxisDim(widths[1], cutoff_);
  nz_ = computeGridAxisDim(widths[2], cutoff_);

  const std::size_t total_bins =
      static_cast<std::size_t>(nx_) * static_cast<std::size_t>(ny_) * static_cast<std::size_t>(nz_);
  const std::size_t n_atoms = cell.atomCount();

  head_.assign(total_bins, EMPTY_BIN);
  next_.assign(n_atoms, EMPTY_BIN);
  prev_.assign(n_atoms, EMPTY_BIN);
  atom_bin_.assign(n_atoms, 0);

  for (std::size_t i = 0; i < n_atoms; ++i) {
    const auto [cell_x, cell_y, cell_z] = fractionalToCoords(cell.toFractional(cell.position(i)));
    const std::size_t bin = linearBin(cell_x, cell_y, cell_z);
    insertAtom(i, bin);
  }
}

void CellList::updateAtom(std::size_t atom_idx, const MutableCell &cell,
                          std::array<double, 3> new_pos) noexcept {
  const auto [cell_x, cell_y, cell_z] = fractionalToCoords(cell.toFractional(new_pos));
  const std::size_t new_bin = linearBin(cell_x, cell_y, cell_z);
  const std::size_t old_bin = atom_bin_[atom_idx];
  if (new_bin == old_bin) {
    return;
  }
  removeAtom(atom_idx, old_bin);
  insertAtom(atom_idx, new_bin);
}

std::array<int, 3> CellList::fractionalToCoords(std::array<double, 3> frac) const noexcept {
  const int idx_x = std::clamp(static_cast<int>(frac[0] * static_cast<double>(nx_)), 0, nx_ - 1);
  const int idx_y = std::clamp(static_cast<int>(frac[1] * static_cast<double>(ny_)), 0, ny_ - 1);
  const int idx_z = std::clamp(static_cast<int>(frac[2] * static_cast<double>(nz_)), 0, nz_ - 1);
  return {idx_x, idx_y, idx_z};
}

void CellList::insertAtom(std::size_t atom_idx, std::size_t bin) noexcept {
  const int idx = static_cast<int>(atom_idx);
  const int old_head = head_[bin];
  head_[bin] = idx;
  prev_[atom_idx] = EMPTY_BIN;
  next_[atom_idx] = old_head;
  if (old_head != EMPTY_BIN) {
    prev_[static_cast<std::size_t>(old_head)] = idx;
  }
  atom_bin_[atom_idx] = bin;
}

void CellList::removeAtom(std::size_t atom_idx, std::size_t bin) noexcept {
  const int prev_atom = prev_[atom_idx];
  const int next_atom = next_[atom_idx];
  if (prev_atom != EMPTY_BIN) {
    next_[static_cast<std::size_t>(prev_atom)] = next_atom;
  } else {
    head_[bin] = next_atom;
  }
  if (next_atom != EMPTY_BIN) {
    prev_[static_cast<std::size_t>(next_atom)] = prev_atom;
  }
  prev_[atom_idx] = EMPTY_BIN;
  next_[atom_idx] = EMPTY_BIN;
}

} // namespace correlation::inverse
