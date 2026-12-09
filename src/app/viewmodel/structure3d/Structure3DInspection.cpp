/**
 * @file Structure3DInspection.cpp
 * @brief Ray-sphere atom picking, hover tooltips, coordination-shell isolation, and inspection HUD.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "render3d/RayPicker.hpp"

#include <algorithm>
#include <cstddef>
#include <format>
#include <string>
#include <vector>

namespace correlation::app {

void Structure3DController::handlePickAtom(float norm_x, float norm_y) {
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      picked_atom_index_.reset();
    } else {
      picked_atom_index_ = render3d::pickAtom(camera_, *scene_, norm_x, norm_y);
    }
    updateScenePhaseVisualsLocked();
  }
  syncInspectedAtomToWindow();
  requestRender(true);
}

void Structure3DController::clearPickedAtom() {
  {
    const std::scoped_lock lock(mutex_);
    if (!picked_atom_index_.has_value()) {
      return;
    }
    picked_atom_index_.reset();
    isolate_shell_mode_ = 0;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow(
      [this] { window_.global<Structure3DState>().set_structure_3d_isolate_shell_mode(0); });
  syncInspectedAtomToWindow();
  requestRender(true);
}

void Structure3DController::handleSetIsolateShellMode(int mode) {
  const int clamped = std::clamp(mode, 0, 2);
  {
    const std::scoped_lock lock(mutex_);
    if (isolate_shell_mode_ == clamped) {
      return;
    }
    isolate_shell_mode_ = clamped;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow([this, clamped] {
    window_.global<Structure3DState>().set_structure_3d_isolate_shell_mode(clamped);
  });
  requestRender(true);
}

void Structure3DController::handleHoverAtom(float norm_x, float norm_y) {
  HoveredAtomInfo hover{};
  hover.valid = false;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ != nullptr) {
      const auto hit = render3d::pickAtom(camera_, *scene_, norm_x, norm_y);
      if (hit.has_value() && *hit < scene_->atoms().size()) {
        const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
        const core::Cell &active_cell =
            (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
                ? current_trajectory_->getFrame(active_frame)
                : current_cell_;
        const std::string sym =
            (*hit < active_cell.atoms().size()) ? active_cell.atoms()[*hit].element().symbol : "X";
        hover.valid = true;
        hover.label = slint::SharedString(std::format("{} #{}", sym, scene_->atoms()[*hit].id + 1));
        hover.norm_x = std::clamp(norm_x, 0.0F, 1.0F);
        hover.norm_y = std::clamp(norm_y, 0.0F, 1.0F);
      }
    }
  }
  safeInvokeOnWindow(
      [this, hover] { window_.global<Structure3DState>().set_structure_3d_hovered_atom(hover); });
}

void Structure3DController::clearHoverAtom() {
  HoveredAtomInfo empty{};
  empty.valid = false;
  safeInvokeOnWindow(
      [this, empty] { window_.global<Structure3DState>().set_structure_3d_hovered_atom(empty); });
}

namespace {

void markBondedShell(const std::vector<render3d::AtomInstance> &atoms, std::size_t source_idx,
                     float scale, std::vector<std::uint8_t> &shell_rank, std::uint8_t target_rank) {
  const auto &src = atoms[source_idx];
  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (shell_rank[idx] != 0) {
      continue;
    }
    const float cutoff = (src.covalent_radius + atoms[idx].covalent_radius) * scale;
    const float dist = math::norm(atoms[idx].position - src.position);
    if (dist > 0.01F && dist <= cutoff) {
      shell_rank[idx] = target_rank;
    }
  }
}

} // namespace

void Structure3DController::applyAtomInspectionHighlightLocked() {
  if (scene_ == nullptr || !picked_atom_index_.has_value()) {
    return;
  }
  auto &atoms = scene_->atoms();
  const std::size_t sel_idx = *picked_atom_index_;
  if (sel_idx >= atoms.size()) {
    return;
  }
  const auto scale = static_cast<float>(bond_cutoff_scale_);
  std::vector<std::uint8_t> shell_rank(atoms.size(), 0);
  shell_rank[sel_idx] = 1; // 1 = center, 2 = 1st shell, 3 = 2nd shell
  markBondedShell(atoms, sel_idx, scale, shell_rank, 2);

  if (isolate_shell_mode_ >= 2) {
    for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
      if (shell_rank[idx] == 2) {
        markBondedShell(atoms, idx, scale, shell_rank, 3);
      }
    }
  }

  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (shell_rank[idx] == 1) {
      atoms[idx].halo_color = {.r = 64, .g = 215, .b = 215, .a = 230};
      atoms[idx].halo_radius_ratio = 2.4F;
      atoms[idx].dim_factor = 1.0F;
    } else if (shell_rank[idx] == 2) {
      atoms[idx].halo_color = {.r = 255, .g = 196, .b = 0, .a = 200};
      atoms[idx].halo_radius_ratio = 2.0F;
      atoms[idx].dim_factor = 1.0F;
    } else if (shell_rank[idx] == 3) {
      atoms[idx].halo_color = {.r = 97, .g = 175, .b = 239, .a = 150};
      atoms[idx].halo_radius_ratio = 1.7F;
      atoms[idx].dim_factor = 1.0F;
    } else if (isolate_shell_mode_ > 0) {
      atoms[idx].dim_factor = 0.0F;
      atoms[idx].halo_color.a = 0;
    } else {
      atoms[idx].dim_factor = std::min(atoms[idx].dim_factor, 0.35F);
    }
  }
}

namespace {

struct NeighborStats {
  int count{0};
  float sum_distance{0.0F};
};

[[nodiscard]] NeighborStats computeFirstShellStats(const std::vector<render3d::AtomInstance> &atoms,
                                                   std::size_t center_idx, float cutoff_scale) {
  NeighborStats stats{};
  const auto &center = atoms[center_idx];
  for (std::size_t other = 0; other < atoms.size(); ++other) {
    if (other == center_idx) {
      continue;
    }
    const float cutoff = (center.covalent_radius + atoms[other].covalent_radius) * cutoff_scale;
    const float dist = math::norm(atoms[other].position - center.position);
    if (dist > 0.01F && dist <= cutoff) {
      ++stats.count;
      stats.sum_distance += dist;
    }
  }
  return stats;
}

} // namespace

void Structure3DController::syncInspectedAtomToWindow() {
  InspectedAtomInfo info{};
  info.valid = false;
  std::size_t idx = 0;
  std::size_t active_frame = 0;
  bool should_query_phase = false;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr || !picked_atom_index_.has_value() ||
        *picked_atom_index_ >= scene_->atoms().size()) {
      safeInvokeOnWindow([this, info] {
        window_.global<Structure3DState>().set_structure_3d_inspected_atom(info);
      });
      return;
    }

    idx = *picked_atom_index_;
    const auto &atoms = scene_->atoms();
    const auto &atom = atoms[idx];
    active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
    const core::Cell &active_cell =
        (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
            ? current_trajectory_->getFrame(active_frame)
            : current_cell_;
    info.valid = true;
    info.atom_id = static_cast<int>(atom.id + 1);
    info.element = slint::SharedString(
        idx < active_cell.atoms().size() ? active_cell.atoms()[idx].element().symbol : "X");
    info.coords_text = slint::SharedString(std::format("{:.2f}, {:.2f}, {:.2f}", atom.position.x(),
                                                       atom.position.y(), atom.position.z()));

    const auto stats = computeFirstShellStats(atoms, idx, static_cast<float>(bond_cutoff_scale_));
    info.cn_text = slint::SharedString(std::to_string(stats.count));
    if (stats.count > 0) {
      info.avg_bond_text = slint::SharedString(
          std::format("{:.3f} Å", stats.sum_distance / static_cast<float>(stats.count)));
    }
    should_query_phase = (phase_service_ != nullptr);
  }

  // Query PhaseSearchService outside mutex_ to prevent self-deadlock with cell_provider_
  // and avoid blocking the Slint UI thread on synchronous Steinhardt calculation.
  if (should_query_phase) {
    const auto desc = phase_service_->lruCache().peek(active_frame);
    if (desc != nullptr && desc->steinhardt != nullptr) {
      if (idx < desc->steinhardt->Q6_bar.size()) {
        info.q6_text = slint::SharedString(std::format("{:.3f}", desc->steinhardt->Q6_bar[idx]));
      }
      if (idx < desc->steinhardt->Q4_bar.size()) {
        info.q4_text = slint::SharedString(std::format("{:.3f}", desc->steinhardt->Q4_bar[idx]));
      }
    } else {
      const bool playing = (std::this_thread::get_id() == main_thread_id_) &&
                           window_.global<Structure3DState>().get_structure_3d_is_playing();
      if (!playing) {
        phase_service_->requestCalculation(active_frame);
      }
    }
  }
  safeInvokeOnWindow(
      [this, info] { window_.global<Structure3DState>().set_structure_3d_inspected_atom(info); });
}

} // namespace correlation::app
