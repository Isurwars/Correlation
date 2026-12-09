/**
 * @file Structure3DOverlays.cpp
 * @brief Oblique slice plane overlays, slab clipping bounds, and element visibility legend.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"

#include <algorithm>
#include <cstddef>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace correlation::app {

void Structure3DController::handleToggleElementVisibility(const std::string &symbol) {
  if (symbol.empty()) {
    return;
  }
  {
    const std::scoped_lock lock(mutex_);
    if (hidden_elements_.contains(symbol)) {
      hidden_elements_.erase(symbol);
    } else {
      hidden_elements_.insert(symbol);
    }
    updateScenePhaseVisualsLocked();
    if (scene_ != nullptr && render_bonds_) {
      scene_->recomputeBonds(bond_cutoff_scale_, in_cell_mode_, activeBondCutoffsLocked());
      scene_dirty_ = true;
    }
  }
  syncElementLegendToWindow();
  requestRender();
}

void Structure3DController::handleShowAllElements() {
  {
    const std::scoped_lock lock(mutex_);
    if (hidden_elements_.empty()) {
      return;
    }
    hidden_elements_.clear();
    updateScenePhaseVisualsLocked();
    if (scene_ != nullptr && render_bonds_) {
      scene_->recomputeBonds(bond_cutoff_scale_, in_cell_mode_, activeBondCutoffsLocked());
      scene_dirty_ = true;
    }
  }
  syncElementLegendToWindow();
  requestRender();
}

void Structure3DController::applySceneOverlaysLocked() {
  if (scene_ == nullptr) {
    return;
  }
  math::Vector3<float> normal(overlays_cfg_.slice_nx, overlays_cfg_.slice_ny,
                              overlays_cfg_.slice_nz);
  const float len = math::norm(normal);
  if (len > 1e-4F) {
    normal = normal * (1.0F / len);
  } else {
    normal = math::Vector3<float>(0.0F, 0.0F, 1.0F);
  }
  scene_->setSlicePlane(render3d::SlicePlaneConfig{
      .enabled = overlays_cfg_.slice_enabled,
      .normal = normal,
      .offset = overlays_cfg_.slice_offset,
      .slab_width = overlays_cfg_.slice_slab_width,
      .invert = overlays_cfg_.slice_invert,
  });
  for (auto &mesh : scene_->meshes()) {
    mesh.visible = overlays_cfg_.meshes_visible;
    mesh.wireframe = overlays_cfg_.meshes_wireframe;
    mesh.opacity = std::clamp(overlays_cfg_.meshes_opacity, 0.05F, 1.0F);
  }
  if (overlays_cfg_.arrows_visible) {
    scene_->setArrows(cached_pipeline_arrows_);
  } else {
    scene_->setArrows({});
  }
}

void Structure3DController::syncSceneOverlaysToWindow() {
  SceneOverlaysConfig cfg_copy;
  {
    const std::scoped_lock lock(mutex_);
    cfg_copy = overlays_cfg_;
  }
  safeInvokeOnWindow([this, cfg_copy] {
    window_.global<Structure3DState>().set_structure_3d_overlays(SceneOverlaysState{
        .slice_enabled = cfg_copy.slice_enabled,
        .slice_nx = cfg_copy.slice_nx,
        .slice_ny = cfg_copy.slice_ny,
        .slice_nz = cfg_copy.slice_nz,
        .slice_offset = cfg_copy.slice_offset,
        .slice_slab_width = cfg_copy.slice_slab_width,
        .slice_invert = cfg_copy.slice_invert,
        .meshes_visible = cfg_copy.meshes_visible,
        .meshes_wireframe = cfg_copy.meshes_wireframe,
        .meshes_opacity = cfg_copy.meshes_opacity,
        .arrows_visible = cfg_copy.arrows_visible,
        .show_scale_bar = cfg_copy.show_scale_bar,
        .show_colorbar = cfg_copy.show_colorbar,
        .caption_text = slint::SharedString(cfg_copy.caption_text),
    });
  });
}

void Structure3DController::handleSetSceneOverlays(const SceneOverlaysConfig &config) {
  {
    const std::scoped_lock lock(mutex_);
    overlays_cfg_ = config;
    applySceneOverlaysLocked();
    scene_dirty_ = true;
  }
  syncSceneOverlaysToWindow();
  requestRender();
}

void Structure3DController::handleResetSceneOverlays() {
  handleSetSceneOverlays(SceneOverlaysConfig{});
}

void Structure3DController::setSlabClipConfig(const SlabClipConfig &config) {
  SlabClipConfig sanitized = config;
  sanitized.x_min = std::clamp(sanitized.x_min, 0.0F, 1.0F);
  sanitized.x_max = std::clamp(sanitized.x_max, sanitized.x_min, 1.0F);
  sanitized.y_min = std::clamp(sanitized.y_min, 0.0F, 1.0F);
  sanitized.y_max = std::clamp(sanitized.y_max, sanitized.y_min, 1.0F);
  sanitized.z_min = std::clamp(sanitized.z_min, 0.0F, 1.0F);
  sanitized.z_max = std::clamp(sanitized.z_max, sanitized.z_min, 1.0F);
  {
    const std::scoped_lock lock(mutex_);
    slab_clip_ = sanitized;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow([this, sanitized] {
    SlabClipState ui_state{};
    ui_state.enabled = sanitized.enabled;
    ui_state.x_min = sanitized.x_min;
    ui_state.x_max = sanitized.x_max;
    ui_state.y_min = sanitized.y_min;
    ui_state.y_max = sanitized.y_max;
    ui_state.z_min = sanitized.z_min;
    ui_state.z_max = sanitized.z_max;
    window_.global<Structure3DState>().set_structure_3d_slab_clip(ui_state);
  });
  requestRender(true);
}

void Structure3DController::resetSlabClip() { setSlabClipConfig(SlabClipConfig{}); }

void Structure3DController::applyElementVisibilityLocked() {
  if (scene_ == nullptr || hidden_elements_.empty()) {
    return;
  }
  const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
  const core::Cell &active_cell =
      (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
          ? current_trajectory_->getFrame(active_frame)
          : current_cell_;
  const auto &cell_atoms = active_cell.atoms();
  auto &scene_atoms = scene_->atoms();
  const std::size_t count = std::min(cell_atoms.size(), scene_atoms.size());
  for (std::size_t idx = 0; idx < count; ++idx) {
    if (hidden_elements_.contains(cell_atoms[idx].element().symbol)) {
      scene_atoms[idx].dim_factor = 0.0F;
      scene_atoms[idx].halo_color.a = 0;
    }
  }
}

void Structure3DController::syncElementLegendToWindow() {
  std::map<std::string, int> counts;
  std::unordered_set<std::string> hidden_copy;
  {
    const std::scoped_lock lock(mutex_);
    hidden_copy = hidden_elements_;
    const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
    const core::Cell &active_cell =
        (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
            ? current_trajectory_->getFrame(active_frame)
            : current_cell_;
    for (const auto &atom : active_cell.atoms()) {
      ++counts[atom.element().symbol];
    }
  }

  auto model = std::make_shared<slint::VectorModel<ElementLegendItem>>();
  for (const auto &[symbol, cnt] : counts) {
    const auto rgba = render3d::getElementColor(symbol);
    model->push_back(ElementLegendItem{
        .symbol = slint::SharedString(symbol),
        .count = cnt,
        .color = slint::Color::from_rgb_uint8(rgba.r, rgba.g, rgba.b),
        .visible = !hidden_copy.contains(symbol),
    });
  }
  const bool has_hidden = !hidden_copy.empty();
  safeInvokeOnWindow([this, model = std::move(model), has_hidden] {
    window_.global<Structure3DState>().set_structure_3d_element_legend(model);
    window_.global<Structure3DState>().set_structure_3d_has_hidden_elements(has_hidden);
  });
}

void Structure3DController::applySlabClippingLocked() {
  if (scene_ == nullptr || !slab_clip_.enabled) {
    return;
  }
  const auto &min_b = scene_->boundsMin();
  const auto &max_b = scene_->boundsMax();
  const float span_x = std::max(max_b.x() - min_b.x(), 1e-4F);
  const float span_y = std::max(max_b.y() - min_b.y(), 1e-4F);
  const float span_z = std::max(max_b.z() - min_b.z(), 1e-4F);

  const float lo_x = min_b.x() + (slab_clip_.x_min * span_x);
  const float hi_x = min_b.x() + (slab_clip_.x_max * span_x);
  const float lo_y = min_b.y() + (slab_clip_.y_min * span_y);
  const float hi_y = min_b.y() + (slab_clip_.y_max * span_y);
  const float lo_z = min_b.z() + (slab_clip_.z_min * span_z);
  const float hi_z = min_b.z() + (slab_clip_.z_max * span_z);

  for (auto &atom : scene_->atoms()) {
    const auto &pos = atom.position;
    if (pos.x() < lo_x || pos.x() > hi_x || pos.y() < lo_y || pos.y() > hi_y || pos.z() < lo_z ||
        pos.z() > hi_z) {
      atom.dim_factor = 0.0F;
      atom.halo_color.a = 0;
    }
  }

  // Append subtle wireframe guide box around the active slab slice
  auto guides = scene_->guideLines();
  constexpr render3d::RgbaColor K_SLAB_COLOR{.r = 255, .g = 196, .b = 0, .a = 180};
  const std::array<math::Vector3<float>, 8> corners{{
      {lo_x, lo_y, lo_z},
      {hi_x, lo_y, lo_z},
      {hi_x, hi_y, lo_z},
      {lo_x, hi_y, lo_z},
      {lo_x, lo_y, hi_z},
      {hi_x, lo_y, hi_z},
      {hi_x, hi_y, hi_z},
      {lo_x, hi_y, hi_z},
  }};
  constexpr std::array<std::pair<std::size_t, std::size_t>, 12> K_EDGES{{
      {0, 1},
      {1, 2},
      {2, 3},
      {3, 0},
      {4, 5},
      {5, 6},
      {6, 7},
      {7, 4},
      {0, 4},
      {1, 5},
      {2, 6},
      {3, 7},
  }};
  for (const auto &[idx_a, idx_b] : K_EDGES) {
    guides.push_back(render3d::LineSegment{
        .start = corners.at(idx_a),
        .end = corners.at(idx_b),
        .color = K_SLAB_COLOR,
    });
  }
  scene_->setGuideLines(std::move(guides));
}

} // namespace correlation::app
