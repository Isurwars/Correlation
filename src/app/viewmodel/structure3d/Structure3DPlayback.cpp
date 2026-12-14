/**
 * @file Structure3DPlayback.cpp
 * @brief Cell/trajectory loading, frame stepping, pipeline state application, and distribution HUD.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "pipeline/PipelineState.hpp"

#include <algorithm>
#include <cstddef>
#include <format>
#include <memory>
#include <utility>
#include <vector>

namespace correlation::app {

bool Structure3DController::canAdvancePlaybackFrameLocked(bool forward) const {
  if (phase_service_ == nullptr || !phase_service_->isEnabled()) {
    return true;
  }
  const std::size_t total = streamer_.totalFrames();
  if (total <= 1) {
    return true;
  }
  const std::size_t current = streamer_.currentFrameIndex();
  const std::size_t next_frame =
      forward ? ((current + 1) % total) : ((current + total - 1) % total);
  if (phase_service_->isFrameReady(next_frame)) {
    return true;
  }
  phase_service_->requestCalculation(next_frame);
  return false;
}

void Structure3DController::handleSeekFrame(int frame_index) {
  if (frame_index < 0) {
    return;
  }
  int actual_frame = frame_index;
  bool has_picked = false;
  bool has_measured = false;
  {
    const std::scoped_lock lock(mutex_);
    if (streamer_.totalFrames() > 0 && scene_ != nullptr) {
      const auto target = std::min(static_cast<size_t>(frame_index), streamer_.totalFrames() - 1);
      static_cast<void>(streamer_.seekFrame(target, *scene_, render_bonds_, bond_cutoff_scale_,
                                            in_cell_mode_, activeBondCutoffsLocked()));
      actual_frame = static_cast<int>(streamer_.currentFrameIndex());
      updateScenePhaseVisualsLocked();
      has_picked = picked_atom_index_.has_value();
      has_measured = !measured_atom_indices_.empty();
    }
  }
  safeInvokeOnWindow([this, actual_frame] {
    window_.global<Structure3DState>().set_structure_3d_current_frame(actual_frame);
  });
  if (has_picked) {
    syncInspectedAtomToWindow();
  }
  if (has_measured) {
    syncMeasurementToWindow();
  }
  syncDistributionHUDToWindow();
  if (isPhaseSearchEnabled()) {
    syncPhaseSearchToWindow();
  }
  requestRender();
}

namespace {

[[nodiscard]] std::size_t computeNextLoopFrame(std::size_t cur_frame, std::size_t total_frames,
                                               int loop_start, int loop_end,
                                               bool forward) noexcept {
  if (total_frames == 0) {
    return 0;
  }
  const std::size_t lo_frame =
      std::min<std::size_t>(static_cast<std::size_t>(std::max(0, loop_start)), total_frames - 1);
  const std::size_t hi_frame = (loop_end >= 0 && std::cmp_less(loop_end, total_frames))
                                   ? std::max(lo_frame, static_cast<std::size_t>(loop_end))
                                   : (total_frames - 1);
  if (forward) {
    return (cur_frame >= hi_frame || cur_frame < lo_frame) ? lo_frame : cur_frame + 1;
  }
  return (cur_frame <= lo_frame || cur_frame > hi_frame) ? hi_frame : cur_frame - 1;
}

} // namespace

void Structure3DController::handleStepFrame(bool forward) {
  const bool is_playing = (std::this_thread::get_id() == main_thread_id_) &&
                          window_.global<Structure3DState>().get_structure_3d_is_playing();
  int current_idx = 0;
  bool has_picked = false;
  bool has_measured = false;
  bool stepped = false;
  {
    const std::scoped_lock lock(mutex_);
    if (streamer_.totalFrames() > 0 && scene_ != nullptr) {
      if (is_playing && !canAdvancePlaybackFrameLocked(forward)) {
        // Hold on current cached frame while pre-bake / worker computes next frame
        stepped = false;
      } else {
        const std::size_t next_frame =
            computeNextLoopFrame(streamer_.currentFrameIndex(), streamer_.totalFrames(),
                                 loop_start_frame_, loop_end_frame_, forward);
        static_cast<void>(streamer_.seekFrame(next_frame, *scene_, render_bonds_,
                                              bond_cutoff_scale_, in_cell_mode_,
                                              activeBondCutoffsLocked()));
        current_idx = static_cast<int>(streamer_.currentFrameIndex());
        updateScenePhaseVisualsLocked();
        has_picked = picked_atom_index_.has_value();
        has_measured = !measured_atom_indices_.empty();
        stepped = true;
      }
    }
  }
  if (!stepped) {
    if (isPhaseSearchEnabled()) {
      syncPhaseSearchToWindow();
    }
    return;
  }
  safeInvokeOnWindow([this, current_idx] {
    window_.global<Structure3DState>().set_structure_3d_current_frame(current_idx);
  });
  if (has_picked) {
    syncInspectedAtomToWindow();
  }
  if (has_measured) {
    syncMeasurementToWindow();
  }
  syncDistributionHUDToWindow();
  if (isPhaseSearchEnabled()) {
    syncPhaseSearchToWindow();
  }
  requestRender();
}

void Structure3DController::updateBondCutoffScale(double cutoff_scale) {
  if (cutoff_scale <= 0.0) {
    return;
  }
  {
    const std::scoped_lock lock(mutex_);
    bond_cutoff_scale_ = cutoff_scale;
    if (scene_ != nullptr && render_bonds_) {
      scene_->recomputeBonds(bond_cutoff_scale_, in_cell_mode_, activeBondCutoffsLocked());
      scene_dirty_ = true;
    }
  }
  requestRender();
}

void Structure3DController::setCell(const core::Cell &cell) {
  {
    const std::scoped_lock lock(mutex_);
    current_cell_ = cell;
    current_trajectory_.reset();
    picked_atom_index_.reset();
    measured_atom_indices_.clear();
    radial_brush_r_.reset();
    hidden_elements_.clear();
    if (phase_service_ != nullptr) {
      phase_service_->clearCache();
    }
    scene_ = render3d::Scene3D::fromCell(cell, bond_cutoff_scale_, render_bonds_, in_cell_mode_,
                                         activeBondCutoffsLocked());
    if (scene_ != nullptr) {
      scene_->setBondRadius(bond_radius_);
      camera_.fitToBox(scene_->boundsMin(), scene_->boundsMax());
      updateScenePhaseVisualsLocked();
    }
  }
  safeInvokeOnWindow([this] {
    window_.global<Structure3DState>().set_structure_3d_current_frame(0);
    window_.global<Structure3DState>().set_structure_3d_total_frames(1);
    window_.global<Structure3DState>().set_structure_3d_radial_brush_text("");
  });
  syncInspectedAtomToWindow();
  syncMeasurementToWindow();
  syncElementLegendToWindow();
  syncCameraHudToWindow();
  requestRender();
  syncPhaseSearchToWindow();
}

void Structure3DController::setTrajectory(std::shared_ptr<const core::Trajectory> trajectory) {
  if (!trajectory) {
    return;
  }
  const auto total_frames = trajectory->getFrameCount();
  if (total_frames == 0) {
    return;
  }

  {
    const std::scoped_lock lock(mutex_);
    current_trajectory_ = trajectory;
    picked_atom_index_.reset();
    measured_atom_indices_.clear();
    radial_brush_r_.reset();
    hidden_elements_.clear();
    if (phase_service_ != nullptr) {
      phase_service_->clearCache();
    }
    const auto &first_cell = trajectory->getFrame(0);
    current_cell_ = first_cell;
    scene_ = render3d::Scene3D::fromCell(first_cell, bond_cutoff_scale_, render_bonds_,
                                         in_cell_mode_, activeBondCutoffsLocked());
    if (scene_ != nullptr) {
      scene_->setBondRadius(bond_radius_);
      camera_.fitToBox(scene_->boundsMin(), scene_->boundsMax());
    }
    streamer_.setTrajectory(std::move(trajectory));
    updateScenePhaseVisualsLocked();
  }
  if (phase_service_ != nullptr && phase_service_->isEnabled()) {
    phase_service_->startPrebake();
  }
  safeInvokeOnWindow([this, total_frames] {
    window_.global<Structure3DState>().set_structure_3d_current_frame(0);
    window_.global<Structure3DState>().set_structure_3d_total_frames(
        static_cast<int>(total_frames));
  });
  syncElementLegendToWindow();
  requestRender();
  syncPhaseSearchToWindow();
}

void Structure3DController::applyPipelineState(const pipeline::PipelineState &state) {
  if (state.cell().isEmpty()) {
    return;
  }
  {
    const std::scoped_lock lock(mutex_);
    current_cell_ = state.cell();
    scene_ = render3d::Scene3D::fromCell(current_cell_, bond_cutoff_scale_, render_bonds_,
                                         in_cell_mode_, activeBondCutoffsLocked());
    if (scene_ != nullptr) {
      scene_->setBondRadius(bond_radius_);
      scene_->applyPropertyOverrides(current_cell_);
      scene_->meshes() = state.meshes();
      cached_pipeline_arrows_ = state.arrows();
      if (state.slicePlane().has_value()) {
        const auto &plane = *state.slicePlane();
        overlays_cfg_.slice_enabled = plane.enabled;
        overlays_cfg_.slice_nx = plane.normal.x();
        overlays_cfg_.slice_ny = plane.normal.y();
        overlays_cfg_.slice_nz = plane.normal.z();
        overlays_cfg_.slice_offset = plane.offset;
        overlays_cfg_.slice_slab_width = plane.slab_width;
        overlays_cfg_.slice_invert = plane.invert;
      }
      applySceneOverlaysLocked();
      scene_dirty_ = true;
    }
  }
  syncSceneOverlaysToWindow();
  syncElementLegendToWindow();
  requestRender();
}

void Structure3DController::refreshBonds() {
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ != nullptr && render_bonds_) {
      scene_->recomputeBonds(bond_cutoff_scale_, in_cell_mode_, activeBondCutoffsLocked());
      scene_dirty_ = true;
    }
  }
  requestRender();
}

void Structure3DController::handleSetLoopRange(int start_frame, int end_frame) {
  int sanitized_start = std::max(0, start_frame);
  int sanitized_end = end_frame;
  {
    const std::scoped_lock lock(mutex_);
    const int total = static_cast<int>(streamer_.totalFrames());
    if (total > 0) {
      sanitized_start = std::clamp(sanitized_start, 0, total - 1);
      if (sanitized_end >= 0) {
        sanitized_end = std::clamp(sanitized_end, sanitized_start, total - 1);
      }
    } else {
      sanitized_start = 0;
      sanitized_end = -1;
    }
    loop_start_frame_ = sanitized_start;
    loop_end_frame_ = sanitized_end;
  }
  safeInvokeOnWindow([this, sanitized_start, sanitized_end] {
    window_.global<Structure3DState>().set_structure_3d_loop_start(sanitized_start);
    window_.global<Structure3DState>().set_structure_3d_loop_end(sanitized_end);
  });
}

void Structure3DController::setDistributionStore(
    std::shared_ptr<const analysis::PerFrameDistributionStore> store) {
  {
    const std::scoped_lock lock(mutex_);
    distribution_store_ = std::move(store);
  }
  syncDistributionHUDToWindow();
}

void Structure3DController::handleSelectDistributionMetric(int metric_index) {
  if (metric_index < 0 || metric_index > 3) {
    return;
  }
  const auto requested = static_cast<analysis::DistributionMetric>(metric_index);
  {
    const std::scoped_lock lock(mutex_);
    if (!distribution_store_ || !distribution_store_->hasData(requested)) {
      return;
    }
    active_dist_metric_ = requested;
  }
  syncDistributionHUDToWindow();
}

void Structure3DController::handleToggleDistributionHUD(bool visible) {
  {
    const std::scoped_lock lock(mutex_);
    dist_hud_visible_ = visible;
  }
  syncDistributionHUDToWindow();
}

void Structure3DController::setMetricPlotLimits(analysis::DistributionMetric metric,
                                                const render3d::MiniPlotConfig &config) {
  const auto idx = static_cast<std::size_t>(metric);
  if (idx < metric_plot_configs_.size()) {
    {
      const std::scoped_lock lock(mutex_);
      metric_plot_configs_.at(idx) = config;
    }
    syncDistributionHUDToWindow();
  }
}

void Structure3DController::syncDistributionHUDToWindow() {
  safeInvokeOnWindow([this] {
    std::shared_ptr<const analysis::PerFrameDistributionStore> store;
    analysis::DistributionMetric metric = analysis::DistributionMetric::RDF;
    render3d::MiniPlotConfig plot_cfg{};
    bool visible = false;
    std::size_t active_frame = 0;

    {
      const std::scoped_lock lock(mutex_);
      store = distribution_store_;
      metric = active_dist_metric_;
      visible = dist_hud_visible_;
      const auto idx = static_cast<std::size_t>(metric);
      if (idx < metric_plot_configs_.size()) {
        plot_cfg = metric_plot_configs_.at(idx);
      }
      active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
    }

    const auto &state = window_.global<Structure3DState>();
    state.set_structure_3d_dist_hud_visible(visible);

    const bool has_rdf = store && store->hasData(analysis::DistributionMetric::RDF);
    const bool has_pad = store && store->hasData(analysis::DistributionMetric::PAD);
    const bool has_sq = store && store->hasData(analysis::DistributionMetric::SQ);
    const bool has_xrd = store && store->hasData(analysis::DistributionMetric::XRD);
    state.set_structure_3d_dist_has_rdf(has_rdf);
    state.set_structure_3d_dist_has_pad(has_pad);
    state.set_structure_3d_dist_has_sq(has_sq);
    state.set_structure_3d_dist_has_xrd(has_xrd);

    if (!store || !visible || (!has_rdf && !has_pad && !has_sq && !has_xrd)) {
      state.set_structure_3d_dist_has_data(false);
      return;
    }

    if (!store->hasData(metric)) {
      if (has_rdf) {
        metric = analysis::DistributionMetric::RDF;
      } else if (has_pad) {
        metric = analysis::DistributionMetric::PAD;
      } else if (has_sq) {
        metric = analysis::DistributionMetric::SQ;
      } else {
        metric = analysis::DistributionMetric::XRD;
      }
      const std::scoped_lock lock(mutex_);
      active_dist_metric_ = metric;
    }

    store->ensureFrame(active_frame);
    const bool in_mean = store->isFrameInMean(active_frame);

    const auto &metric_data = store->getMetricData(metric);
    const auto buf =
        render3d::MiniPlotRenderer::render(metric_data, active_frame, plot_cfg, 292, 126);

    const slint::SharedPixelBuffer<slint::Rgba8Pixel> pixel_buffer(
        buf.width, buf.height, reinterpret_cast<const slint::Rgba8Pixel *>(buf.pixels.data()));
    const slint::Image chart_img(pixel_buffer);

    window_.global<Structure3DState>().set_structure_3d_dist_image(chart_img);
    window_.global<Structure3DState>().set_structure_3d_dist_metric(static_cast<int>(metric));
    window_.global<Structure3DState>().set_structure_3d_dist_in_mean(in_mean);
    window_.global<Structure3DState>().set_structure_3d_dist_frame_label(
        slint::SharedString(store->frameLabelOverride()));
    window_.global<Structure3DState>().set_structure_3d_dist_hud_visible(visible);
    window_.global<Structure3DState>().set_structure_3d_dist_has_data(true);

    const auto peak = render3d::MiniPlotRenderer::findPeak(
        store->getBins(metric), store->getFrameCurve(metric, active_frame));
    if (peak.valid) {
      window_.global<Structure3DState>().set_structure_3d_dist_peak_text(
          slint::SharedString(std::format("Peak: {:.2f} {}", peak.x, metric_data.x_unit)));
    } else {
      window_.global<Structure3DState>().set_structure_3d_dist_peak_text(slint::SharedString(""));
    }
  });
}

} // namespace correlation::app
