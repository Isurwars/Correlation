/**
 * @file StructureEditStack.cpp
 * @brief Implementation of undoable StructureEditStack for light 3D editing and builders.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders/StructureEditStack.hpp"
#include "builders/StructureBuilders.hpp"

#include <algorithm>
#include <format>
#include <set>

namespace correlation::builders {

StructureEditStack::StructureEditStack(core::Cell initial_cell, std::size_t max_history)
    : current_{.label = "Initial", .cell = std::move(initial_cell), .selective_dynamics = {}},
      max_history_(std::max<std::size_t>(1U, max_history)) {}

void StructureEditStack::pushUndoState(std::string label) {
  undo_stack_.push_back(current_);
  if (undo_stack_.size() > max_history_) {
    undo_stack_.erase(undo_stack_.begin());
  }
  redo_stack_.clear();
  current_.label = std::move(label);
}

std::expected<void, std::string>
StructureEditStack::addAtom(std::string_view symbol, const math::Vector3<real_t> &position) {
  if (symbol.empty()) {
    return std::unexpected("StructureEditStack::addAtom: empty species symbol.");
  }
  pushUndoState(std::format("Add {}", symbol));
  current_.cell.addAtom(symbol, position);
  if (current_.selective_dynamics.enabled()) {
    current_.selective_dynamics.movable_flags.push_back({true, true, true});
  }
  return {};
}

std::expected<void, std::string>
StructureEditStack::deleteAtoms(std::span<const std::size_t> indices) {
  if (indices.empty()) {
    return {};
  }
  std::set<std::size_t> unique_idx;
  for (const std::size_t idx : indices) {
    if (idx >= current_.cell.atomCount()) {
      return std::unexpected("StructureEditStack::deleteAtoms: atom index out of range.");
    }
    unique_idx.insert(idx);
  }

  pushUndoState(std::format("Delete {} atom(s)", unique_idx.size()));
  const auto &lat = current_.cell.latticeVectors();
  core::Cell rebuilt(math::Vector3<real_t>{lat[0][0], lat[0][1], lat[0][2]},
                     math::Vector3<real_t>{lat[1][0], lat[1][1], lat[1][2]},
                     math::Vector3<real_t>{lat[2][0], lat[2][1], lat[2][2]});
  decks::SelectiveDynamics new_sd{};
  const bool had_sd = current_.selective_dynamics.enabled();

  for (std::size_t idx = 0U; idx < current_.cell.atomCount(); ++idx) {
    if (unique_idx.contains(idx)) {
      continue;
    }
    const auto &atom = current_.cell.atoms()[idx];
    rebuilt.addAtom(atom.element().symbol, atom.position());
    if (had_sd && idx < current_.selective_dynamics.movable_flags.size()) {
      new_sd.movable_flags.push_back(current_.selective_dynamics.movable_flags[idx]);
    }
  }
  current_.cell = std::move(rebuilt);
  current_.selective_dynamics = std::move(new_sd);
  return {};
}

std::expected<void, std::string>
StructureEditStack::translateAtoms(std::span<const std::size_t> indices,
                                   const math::Vector3<real_t> &delta) {
  for (const std::size_t idx : indices) {
    if (idx >= current_.cell.atomCount()) {
      return std::unexpected("StructureEditStack::translateAtoms: atom index out of range.");
    }
  }
  pushUndoState(std::format("Translate {} atom(s)", indices.size()));
  for (const std::size_t idx : indices) {
    auto &atom = current_.cell.atoms()[idx];
    atom.setPosition(atom.position() + delta);
  }
  return {};
}

std::expected<void, std::string> StructureEditStack::substituteAtom(std::size_t atom_index,
                                                                    std::string_view new_symbol) {
  auto replaced = DefectBuilder::substituteAtom(current_.cell, atom_index, new_symbol);
  if (!replaced) {
    return std::unexpected(replaced.error());
  }
  pushUndoState(std::format("Substitute #{} -> {}", atom_index, new_symbol));
  current_.cell = std::move(*replaced);
  return {};
}

std::expected<void, std::string>
StructureEditStack::setMovableFlags(std::span<const std::size_t> indices,
                                    std::array<bool, 3> movable) {
  for (const std::size_t idx : indices) {
    if (idx >= current_.cell.atomCount()) {
      return std::unexpected("StructureEditStack::setMovableFlags: atom index out of range.");
    }
  }
  pushUndoState(std::format("Set constraints on {} atom(s)", indices.size()));
  if (!current_.selective_dynamics.enabled()) {
    current_.selective_dynamics.movable_flags.assign(current_.cell.atomCount(), {true, true, true});
  }
  for (const std::size_t idx : indices) {
    current_.selective_dynamics.movable_flags[idx] = movable;
  }
  return {};
}

void StructureEditStack::applyCellSnapshot(std::string label, core::Cell new_cell) {
  pushUndoState(std::move(label));
  current_.cell = std::move(new_cell);
  current_.selective_dynamics.movable_flags.clear();
}

bool StructureEditStack::undo() {
  if (undo_stack_.empty()) {
    return false;
  }
  redo_stack_.push_back(std::move(current_));
  current_ = std::move(undo_stack_.back());
  undo_stack_.pop_back();
  return true;
}

bool StructureEditStack::redo() {
  if (redo_stack_.empty()) {
    return false;
  }
  undo_stack_.push_back(std::move(current_));
  current_ = std::move(redo_stack_.back());
  redo_stack_.pop_back();
  return true;
}

std::vector<std::string> StructureEditStack::historyLabels() const {
  std::vector<std::string> labels;
  labels.reserve(undo_stack_.size() + 1U);
  for (const auto &snap : undo_stack_) {
    labels.push_back(snap.label);
  }
  labels.push_back(current_.label);
  return labels;
}

} // namespace correlation::builders
