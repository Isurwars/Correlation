/**
 * @file StructureEditStack.hpp
 * @brief Undoable command-pattern structure editing stack supporting light 3D atom/bond edits,
 *        selective dynamics tagging, parametric builders, and MLIP quick-clean, designed as
 *        the foundation for full 3D molecular sketching and polymer building.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "decks/DftTaskSpec.hpp"

#include <array>
#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::builders {

/**
 * @brief Snapshot entry stored in StructureEditStack for deterministic Undo/Redo.
 */
struct StructureEditSnapshot {
  std::string label;
  core::Cell cell;
  decks::SelectiveDynamics selective_dynamics;
};

/**
 * @brief Undoable editing session managing a mutable Cell and per-atom selective dynamics.
 */
class StructureEditStack {
public:
  /**
   * @brief Initializes an edit stack from a starting structure `initial_cell`.
   */
  explicit StructureEditStack(core::Cell initial_cell, std::size_t max_history = 50U);

  [[nodiscard]] const core::Cell &currentCell() const noexcept { return current_.cell; }
  [[nodiscard]] const decks::SelectiveDynamics &selectiveDynamics() const noexcept {
    return current_.selective_dynamics;
  }
  [[nodiscard]] bool canUndo() const noexcept { return !undo_stack_.empty(); }
  [[nodiscard]] bool canRedo() const noexcept { return !redo_stack_.empty(); }
  [[nodiscard]] std::size_t undoDepth() const noexcept { return undo_stack_.size(); }
  [[nodiscard]] std::size_t redoDepth() const noexcept { return redo_stack_.size(); }

  /**
   * @brief Appends a new atom at Cartesian `position` (in Angstroms).
   */
  [[nodiscard]] std::expected<void, std::string>
  addAtom(std::string_view symbol, const math::Vector3<real_t> &position);

  /**
   * @brief Removes all atoms at the given zero-based `indices`.
   */
  [[nodiscard]] std::expected<void, std::string>
  deleteAtoms(std::span<const std::size_t> indices);

  /**
   * @brief Translates atoms at `indices` by Cartesian `delta` (in Angstroms).
   */
  [[nodiscard]] std::expected<void, std::string>
  translateAtoms(std::span<const std::size_t> indices, const math::Vector3<real_t> &delta);

  /**
   * @brief Replaces the chemical species of atom `atom_index` with `new_symbol`.
   */
  [[nodiscard]] std::expected<void, std::string>
  substituteAtom(std::size_t atom_index, std::string_view new_symbol);

  /**
   * @brief Sets per-atom selective dynamics movable flags `{move_x, move_y, move_z}`.
   */
  [[nodiscard]] std::expected<void, std::string>
  setMovableFlags(std::span<const std::size_t> indices, std::array<bool, 3> movable);

  /**
   * @brief Commits an externally transformed Cell (e.g. parametric builder or MLIP quick-clean).
   */
  void applyCellSnapshot(std::string label, core::Cell new_cell);

  /**
   * @brief Reverts the most recent edit.
   * @return True if undo was performed.
   */
  bool undo();

  /**
   * @brief Re-applies the most recently undone edit.
   * @return True if redo was performed.
   */
  bool redo();

  /**
   * @brief Returns ordered descriptions of edits on the undo stack.
   */
  [[nodiscard]] std::vector<std::string> historyLabels() const;

private:
  void pushUndoState(std::string label);

  StructureEditSnapshot current_;
  std::vector<StructureEditSnapshot> undo_stack_;
  std::vector<StructureEditSnapshot> redo_stack_;
  std::size_t max_history_{50U};
};

} // namespace correlation::builders
