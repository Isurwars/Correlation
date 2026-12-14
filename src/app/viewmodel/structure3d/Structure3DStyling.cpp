/**
 * @file Structure3DStyling.cpp
 * @brief 3D representation presets, core atom coloring, polyhedra, motion trails, and lighting.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "plotters/ColormapService.hpp"
#include "render3d/PolyhedraBuilder.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::app {

void Structure3DController::handleToggleDepthCueing(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    depth_cueing_ = enabled;
  }
  safeInvokeOnWindow([this, enabled] {
    window_.global<Structure3DState>().set_structure_3d_depth_cueing(enabled);
  });
  requestRender();
}

void Structure3DController::handleToggleSsao(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    ssao_enabled_ = enabled;
  }
  safeInvokeOnWindow([this, enabled] {
    window_.global<Structure3DState>().set_structure_3d_ssao_enabled(enabled);
  });
  requestRender();
}

void Structure3DController::handleSetVisualSupercell(int rep_a, int rep_b, int rep_c) {
  const std::array<int, 3> clamped{
      std::clamp(rep_a, 1, 3),
      std::clamp(rep_b, 1, 3),
      std::clamp(rep_c, 1, 3),
  };
  {
    const std::scoped_lock lock(mutex_);
    supercell_dims_ = clamped;
    scene_dirty_ = true;
  }
  safeInvokeOnWindow([this, clamped] {
    window_.global<Structure3DState>().set_structure_3d_supercell_x(clamped[0]);
    window_.global<Structure3DState>().set_structure_3d_supercell_y(clamped[1]);
    window_.global<Structure3DState>().set_structure_3d_supercell_z(clamped[2]);
  });
  requestRender();
}

void Structure3DController::handleResetVisualSupercell() { handleSetVisualSupercell(1, 1, 1); }

void Structure3DController::handleToggleBonds(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    render_bonds_ = enabled;
    if (render_bonds_ && scene_ != nullptr) {
      scene_->recomputeBonds(bond_cutoff_scale_, in_cell_mode_, activeBondCutoffsLocked());
      scene_dirty_ = true;
    }
  }
  safeInvokeOnWindow([this, enabled] {
    window_.global<Structure3DState>().set_structure_3d_bonds_enabled(enabled);
  });
  requestRender();
}

void Structure3DController::handleToggleWireframe(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    render_wireframe_ = enabled;
  }
  safeInvokeOnWindow([this, enabled] {
    window_.global<Structure3DState>().set_structure_3d_wireframe_enabled(enabled);
  });
  requestRender();
}

void Structure3DController::handleToggleInCell(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    in_cell_mode_ = enabled;
    if (scene_ != nullptr) {
      if (streamer_.hasTrajectory() && streamer_.totalFrames() > 0) {
        static_cast<void>(streamer_.seekFrame(streamer_.currentFrameIndex(), *scene_, render_bonds_,
                                              bond_cutoff_scale_, in_cell_mode_,
                                              activeBondCutoffsLocked()));
      } else {
        scene_ = render3d::Scene3D::fromCell(current_cell_, bond_cutoff_scale_, render_bonds_,
                                             in_cell_mode_, activeBondCutoffsLocked());
        if (scene_ != nullptr) {
          scene_->setBondRadius(bond_radius_);
        }
      }
      updateScenePhaseVisualsLocked();
    }
  }
  safeInvokeOnWindow(
      [this, enabled] { window_.global<Structure3DState>().set_structure_3d_in_cell(enabled); });
  requestRender();
}

void Structure3DController::handleToggleProjection(bool isometric) {
  {
    const std::scoped_lock lock(mutex_);
    camera_.setProjectionMode(isometric ? render3d::ProjectionMode::Orthographic
                                        : render3d::ProjectionMode::Perspective);
  }
  safeInvokeOnWindow([this, isometric] {
    window_.global<Structure3DState>().set_structure_3d_isometric(isometric);
  });
  requestRender();
}

void Structure3DController::setAtomScale(float scale) {
  if (phase_service_ != nullptr) {
    phase_service_->setAtomScale(scale);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

void Structure3DController::setBondRadius(float radius) {
  const float clamped = std::clamp(radius, 0.02F, 0.40F);
  {
    const std::scoped_lock lock(mutex_);
    bond_radius_ = clamped;
    if (scene_ != nullptr) {
      scene_->setBondRadius(clamped);
      scene_dirty_ = true;
    }
  }
  safeInvokeOnWindow([this, clamped] {
    window_.global<Structure3DState>().set_structure_3d_bond_radius(clamped);
  });
  requestRender(true);
}

float Structure3DController::atomScale() const noexcept {
  return phase_service_ ? phase_service_->atomScale() : 0.35F;
}

void Structure3DController::handleSetRepresentationPreset(int preset_idx) {
  const int clamped = std::clamp(preset_idx, 0, 3);
  const auto preset = static_cast<render3d::RepresentationPreset>(clamped);
  float next_scale = 0.35F;
  float next_bond_radius = bond_radius_;
  bool next_bonds = true;
  {
    const std::scoped_lock lock(mutex_);
    rep_preset_ = clamped;
    render_bonds_ = (preset != render3d::RepresentationPreset::SpaceFilling);
    next_bonds = render_bonds_;
    if (scene_ != nullptr) {
      scene_->applyRepresentationPreset(preset);
      next_scale = scene_->atomScale();
      bond_radius_ = scene_->bondRadius();
      next_bond_radius = bond_radius_;
      updateScenePhaseVisualsLocked();
    }
  }
  safeInvokeOnWindow([this, clamped, next_scale, next_bond_radius, next_bonds] {
    window_.global<Structure3DState>().set_structure_3d_rep_preset(clamped);
    window_.global<Structure3DState>().set_structure_3d_atom_scale(next_scale);
    window_.global<Structure3DState>().set_structure_3d_bond_radius(next_bond_radius);
    window_.global<Structure3DState>().set_structure_3d_bonds_enabled(next_bonds);
  });
  requestRender(true);
}

void Structure3DController::handleSetAtomColorMode(int mode) {
  const int clamped = std::clamp(mode, 0, 3);
  {
    const std::scoped_lock lock(mutex_);
    if (atom_color_mode_ == clamped) {
      return;
    }
    atom_color_mode_ = clamped;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow(
      [this, clamped] { window_.global<Structure3DState>().set_structure_3d_color_mode(clamped); });
  requestRender(true);
}

void Structure3DController::handleSetViewportBackground(int bg_mode) {
  const int clamped = std::clamp(bg_mode, 0, 2);
  {
    const std::scoped_lock lock(mutex_);
    viewport_bg_mode_ = clamped;
  }
  safeInvokeOnWindow([this, clamped] {
    window_.global<Structure3DState>().set_structure_3d_viewport_bg(clamped);
  });
  requestRender(true);
}

void Structure3DController::handleSetLightingPreset(int preset_idx) {
  const int clamped = std::clamp(preset_idx, 0, 2);
  {
    const std::scoped_lock lock(mutex_);
    lighting_preset_ = clamped;
  }
  safeInvokeOnWindow([this, clamped] {
    window_.global<Structure3DState>().set_structure_3d_lighting_preset(clamped);
  });
  requestRender(true);
}

void Structure3DController::handleToggleMotionTrails(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    if (motion_trails_enabled_ == enabled) {
      return;
    }
    motion_trails_enabled_ = enabled;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow([this, enabled] {
    window_.global<Structure3DState>().set_structure_3d_motion_trails(enabled);
  });
  requestRender(true);
}

namespace {

void colorAtomsByCoordination(std::vector<render3d::AtomInstance> &atoms, float scale) {
  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    int cn_count = 0;
    const auto &center = atoms[idx];
    for (std::size_t other = 0; other < atoms.size(); ++other) {
      if (other == idx) {
        continue;
      }
      const float cutoff = (center.covalent_radius + atoms[other].covalent_radius) * scale;
      const float dist = math::norm(atoms[other].position - center.position);
      if (dist > 0.01F && dist <= cutoff) {
        ++cn_count;
      }
    }
    const double norm_cn = std::clamp(static_cast<double>(cn_count) / 12.0, 0.0, 1.0);
    atoms[idx].color = plotters::ColormapService::sample(norm_cn, plotters::ColormapType::Viridis);
  }
}

void colorAtomsByDisplacement(std::vector<render3d::AtomInstance> &atoms,
                              const core::Cell &ref_cell) {
  const std::size_t count = std::min(atoms.size(), ref_cell.atoms().size());
  float max_disp = 0.01F;
  std::vector<float> disps(count, 0.0F);
  for (std::size_t idx = 0; idx < count; ++idx) {
    const math::Vector3<float> ref_f(ref_cell.atoms()[idx].position());
    disps[idx] = math::norm(atoms[idx].position - ref_f);
    max_disp = std::max(max_disp, disps[idx]);
  }
  for (std::size_t idx = 0; idx < count; ++idx) {
    atoms[idx].color = plotters::ColormapService::sample(static_cast<double>(disps[idx] / max_disp),
                                                         plotters::ColormapType::Viridis);
  }
}

} // namespace

void Structure3DController::applyCoreAtomColoringLocked() {
  if (scene_ == nullptr) {
    return;
  }
  auto &atoms = scene_->atoms();
  const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
  const core::Cell &active_cell =
      (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
          ? current_trajectory_->getFrame(active_frame)
          : current_cell_;

  if (atom_color_mode_ == 0) {
    const std::size_t count = std::min(atoms.size(), active_cell.atoms().size());
    for (std::size_t idx = 0; idx < count; ++idx) {
      atoms[idx].color = render3d::getElementColor(active_cell.atoms()[idx].element().symbol);
    }
    return;
  }
  if (atom_color_mode_ == 1) {
    colorAtomsByCoordination(atoms, static_cast<float>(bond_cutoff_scale_));
  } else if (atom_color_mode_ == 2) {
    const core::Cell &ref_cell = (current_trajectory_ && current_trajectory_->getFrameCount() > 0)
                                     ? current_trajectory_->getFrame(0)
                                     : active_cell;
    colorAtomsByDisplacement(atoms, ref_cell);
  } else if (atom_color_mode_ == 3) {
    const float z_min = scene_->boundsMin().z();
    const float z_span = std::max(scene_->boundsMax().z() - z_min, 1e-4F);
    for (auto &atom : atoms) {
      const double z_norm =
          std::clamp(static_cast<double>((atom.position.z() - z_min) / z_span), 0.0, 1.0);
      atom.color = plotters::ColormapService::sample(z_norm, plotters::ColormapType::Viridis);
    }
  }
}

void Structure3DController::applyPolyhedraLocked() {
  if (scene_ == nullptr) {
    return;
  }
  if (rep_preset_ != static_cast<int>(render3d::RepresentationPreset::Polyhedra)) {
    if (!scene_->polyhedra().empty()) {
      scene_->setPolyhedra({});
    }
    return;
  }
  const render3d::PolyhedraConfig poly_cfg{
      .bond_cutoff_scale = bond_cutoff_scale_,
      .min_coordination = 4,
      .max_coordination = 8,
      .face_alpha = 110,
  };
  scene_->setPolyhedra(render3d::buildCoordinationPolyhedra(*scene_, poly_cfg));
}

void Structure3DController::applyMotionTrailsLocked() {
  if (scene_ == nullptr || !motion_trails_enabled_ || !current_trajectory_ ||
      current_trajectory_->getFrameCount() < 2) {
    return;
  }
  const std::size_t cur_frame = streamer_.currentFrameIndex();
  if (cur_frame == 0) {
    return;
  }
  constexpr std::size_t K_TRAIL_LEN = 8;
  const std::size_t first_frame = (cur_frame > K_TRAIL_LEN) ? (cur_frame - K_TRAIL_LEN) : 0;
  const std::size_t num_atoms = current_trajectory_->getFrame(cur_frame).atoms().size();
  if (num_atoms == 0) {
    return;
  }

  std::vector<std::size_t> tracked;
  if (picked_atom_index_.has_value() && *picked_atom_index_ < num_atoms) {
    tracked.push_back(*picked_atom_index_);
  } else {
    const std::size_t stride = std::max<std::size_t>(1, num_atoms / 32);
    for (std::size_t idx = 0; idx < num_atoms && tracked.size() < 32; idx += stride) {
      tracked.push_back(idx);
    }
  }

  auto guides = scene_->guideLines();
  const auto span_frames = static_cast<float>(cur_frame - first_frame);
  for (std::size_t frame = first_frame; frame < cur_frame; ++frame) {
    const core::Cell &frame_a = current_trajectory_->getFrame(frame);
    const core::Cell &frame_b = current_trajectory_->getFrame(frame + 1);
    const auto &cell_a = frame_a.atoms();
    const auto &cell_b = frame_b.atoms();
    const float age_frac =
        static_cast<float>(frame + 1 - first_frame) / std::max(1.0F, span_frames);
    const auto alpha = static_cast<std::uint8_t>(std::clamp(age_frac * 230.0F, 40.0F, 230.0F));
    const render3d::RgbaColor trail_col{.r = 86, .g = 211, .b = 250, .a = alpha};
    for (const std::size_t atom_idx : tracked) {
      if (atom_idx >= cell_a.size() || atom_idx >= cell_b.size()) {
        continue;
      }
      const math::Vector3<float> start_pt(cell_a[atom_idx].position());
      const math::Vector3<float> end_pt(cell_b[atom_idx].position());
      // Skip periodic wrap jumps (> 4 A between consecutive frames)
      if (math::norm(end_pt - start_pt) <= 4.0F) {
        guides.push_back(render3d::LineSegment{
            .start = start_pt,
            .end = end_pt,
            .color = trail_col,
        });
      }
    }
  }
  scene_->setGuideLines(std::move(guides));
}

} // namespace correlation::app
