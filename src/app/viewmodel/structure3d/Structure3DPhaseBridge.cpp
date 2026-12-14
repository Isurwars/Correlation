/**
 * @file Structure3DPhaseBridge.cpp
 * @brief Phase search settings bridge, Steinhardt descriptor queries, and halo/heatmap UI sync.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/PhaseExportManager.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "plotters/ColormapService.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <vector>

namespace correlation::app {

void Structure3DController::setPhaseSearchEnabled(bool enabled) {
  if (phase_service_ != nullptr) {
    phase_service_->setEnabled(enabled);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

bool Structure3DController::isPhaseSearchEnabled() const noexcept {
  return phase_service_ ? phase_service_->isEnabled() : false;
}

void Structure3DController::setPhaseDescriptor(PhaseDescriptor descriptor) {
  if (phase_service_ != nullptr) {
    phase_service_->setDescriptor(descriptor);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

PhaseDescriptor Structure3DController::phaseDescriptor() const noexcept {
  return phase_service_ ? phase_service_->descriptor() : PhaseDescriptor::Q6Bar;
}

void Structure3DController::setCrystalPreset(CrystalPreset preset) {
  if (phase_service_ != nullptr) {
    phase_service_->setCrystalPreset(preset);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

CrystalPreset Structure3DController::crystalPreset() const noexcept {
  return phase_service_ ? phase_service_->crystalPreset() : CrystalPreset::Custom;
}

void Structure3DController::setPhaseThresholds(float min_threshold, float max_threshold) {
  if (phase_service_ != nullptr) {
    phase_service_->setThresholds(min_threshold, max_threshold);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

float Structure3DController::phaseMinThreshold() const noexcept {
  return phase_service_ ? phase_service_->minThreshold() : 0.0F;
}

float Structure3DController::phaseMaxThreshold() const noexcept {
  return phase_service_ ? phase_service_->maxThreshold() : 1.0F;
}

void Structure3DController::setPhaseColormap(plotters::ColormapType colormap) {
  if (phase_service_ != nullptr) {
    phase_service_->setColormap(colormap);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

plotters::ColormapType Structure3DController::phaseColormap() const noexcept {
  return phase_service_ ? phase_service_->colormap() : plotters::ColormapType::Viridis;
}

void Structure3DController::setPhaseHaloIntensity(float intensity) {
  if (phase_service_ != nullptr) {
    phase_service_->setHaloIntensity(intensity);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

float Structure3DController::phaseHaloIntensity() const noexcept {
  return phase_service_ ? phase_service_->haloIntensity() : 0.8F;
}

void Structure3DController::setPhaseHaloRadiusRatio(float ratio) {
  if (phase_service_ != nullptr) {
    phase_service_->setHaloRadiusRatio(ratio);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

float Structure3DController::phaseHaloRadiusRatio() const noexcept {
  return phase_service_ ? phase_service_->haloRadiusRatio() : 1.5F;
}

void Structure3DController::setPhaseDimNonMatching(bool dim) {
  if (phase_service_ != nullptr) {
    phase_service_->setDimNonMatching(dim);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

bool Structure3DController::isPhaseDimNonMatching() const noexcept {
  return phase_service_ ? phase_service_->isDimNonMatching() : true;
}

void Structure3DController::setPhaseHideNonMatching(bool hide) {
  if (phase_service_ != nullptr) {
    phase_service_->setHideNonMatching(hide);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

bool Structure3DController::isPhaseHideNonMatching() const noexcept {
  return phase_service_ ? phase_service_->isHideNonMatching() : false;
}

PhaseSearchSettings Structure3DController::phaseSearchSettings() const noexcept {
  return phase_service_ ? phase_service_->settings() : PhaseSearchSettings{};
}

PhaseHistogram Structure3DController::phaseHistogram() const {
  return phase_service_ ? phase_service_->latestHistogram() : PhaseHistogram{};
}

PhaseHeatmap2D Structure3DController::phaseHeatmap() const {
  return phase_service_ ? phase_service_->latestHeatmap() : PhaseHeatmap2D{};
}

void Structure3DController::setPhase2DMode(bool is_2d) {
  if (phase_service_ != nullptr) {
    phase_service_->set2DMode(is_2d);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

bool Structure3DController::isPhase2DMode() const noexcept {
  return phase_service_ ? phase_service_->is2DMode() : false;
}

void Structure3DController::setPhaseDescriptorY(PhaseDescriptor desc_y) {
  if (phase_service_ != nullptr) {
    phase_service_->setDescriptorY(desc_y);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

PhaseDescriptor Structure3DController::phaseDescriptorY() const noexcept {
  return phase_service_ ? phase_service_->descriptorY() : PhaseDescriptor::LocalEntropy;
}

void Structure3DController::setPhaseThresholds2D(float min_x, float max_x, float min_y,
                                                 float max_y) {
  if (phase_service_ != nullptr) {
    phase_service_->setThresholds2D(min_x, max_x, min_y, max_y);
    updateScenePhaseVisuals();
  }
  requestRender();
  syncPhaseSearchToWindow();
}

float Structure3DController::phaseMinThresholdY() const noexcept {
  return phase_service_ ? phase_service_->minThresholdY() : 0.0F;
}

float Structure3DController::phaseMaxThresholdY() const noexcept {
  return phase_service_ ? phase_service_->maxThresholdY() : 0.0F;
}

bool Structure3DController::exportHeatmapPng(const std::string &filepath) {
  if (phase_service_ == nullptr) {
    return false;
  }
  const auto heatmap = phase_service_->latestHeatmap();
  const auto settings = phase_service_->settings();
  return PhaseExportManager::exportHeatmapPng(filepath, heatmap, settings.colormap);
}

void Structure3DController::syncPhaseSearchToWindow() {
  PhaseSearchSettings settings_copy;
  PhaseHistogram hist_copy;
  PhaseHeatmap2D heatmap_copy;
  PhasePrebakeStatus prebake_copy;
  if (phase_service_ != nullptr) {
    settings_copy = phase_service_->settings();
    hist_copy = phase_service_->latestHistogram();
    heatmap_copy = phase_service_->latestHeatmap();
    prebake_copy = phase_service_->prebakeStatus();
  }

  const auto lut = plotters::ColormapService::getLut(settings_copy.colormap);
  std::array<slint::Rgba8Pixel, 256> pixels{};
  std::size_t pixel_idx = 0;
  for (const auto &lut_entry : lut) {
    if (pixel_idx < pixels.size()) {
      pixels.at(pixel_idx++) =
          slint::Rgba8Pixel{.r = lut_entry.r, .g = lut_entry.g, .b = lut_entry.b, .a = 255};
    }
  }
  const slint::SharedPixelBuffer<slint::Rgba8Pixel> pixel_buffer(256, 1, pixels.data());
  slint::Image colorbar_img(pixel_buffer);

  auto counts_model = std::make_shared<slint::VectorModel<float>>();
  if (!hist_copy.counts.empty()) {
    std::uint32_t max_count = 0;
    for (const auto c : hist_copy.counts) {
      max_count = std::max(max_count, c);
    }
    const float norm_factor = (max_count > 0) ? (1.0F / static_cast<float>(max_count)) : 0.0F;
    for (const auto c : hist_copy.counts) {
      counts_model->push_back(static_cast<float>(c) * norm_factor);
    }
  }

  slint::Image heatmap_img =
      PhaseExportManager::renderHeatmapImage(heatmap_copy, settings_copy.colormap);

  auto markers_model = std::make_shared<slint::VectorModel<CrystalMarker>>();
  const auto ref_markers =
      getCrystalReferenceMarkers(settings_copy.descriptor, settings_copy.descriptor_y);
  for (const auto &ref : ref_markers) {
    markers_model->push_back(CrystalMarker{
        .label = slint::SharedString(ref.label),
        .x_ratio = ref.x_ratio,
        .y_ratio = ref.y_ratio,
        .width_ratio = ref.width_ratio,
        .height_ratio = ref.height_ratio,
        .is_area = ref.is_area,
    });
  }

  auto apply_to_window = [this, settings = settings_copy, hist = hist_copy, heatmap = heatmap_copy,
                          prebake = prebake_copy, colorbar_img = std::move(colorbar_img),
                          counts_model = std::move(counts_model),
                          heatmap_img = std::move(heatmap_img),
                          markers_model = std::move(markers_model)] mutable {
    window_.global<Structure3DState>().set_structure_3d_phase_enabled(settings.enabled);
    window_.global<Structure3DState>().set_structure_3d_phase_computing(prebake.is_computing);
    window_.global<Structure3DState>().set_structure_3d_phase_prebake_progress(prebake.progress);
    window_.global<Structure3DState>().set_structure_3d_phase_cached_frames(
        static_cast<int>(prebake.cached_frames));
    window_.global<Structure3DState>().set_structure_3d_phase_preset(
        static_cast<int>(settings.preset));
    window_.global<Structure3DState>().set_structure_3d_phase_descriptor(
        static_cast<int>(settings.descriptor));
    window_.global<Structure3DState>().set_structure_3d_phase_colormap(
        static_cast<int>(settings.colormap));
    window_.global<Structure3DState>().set_structure_3d_phase_min_threshold(settings.min_threshold);
    window_.global<Structure3DState>().set_structure_3d_phase_max_threshold(settings.max_threshold);
    window_.global<Structure3DState>().set_structure_3d_phase_domain_min(hist.min_val);
    window_.global<Structure3DState>().set_structure_3d_phase_domain_max(hist.max_val);
    window_.global<Structure3DState>().set_structure_3d_phase_halo_intensity(
        settings.halo_intensity);
    window_.global<Structure3DState>().set_structure_3d_phase_halo_radius_ratio(
        settings.halo_radius_ratio);
    window_.global<Structure3DState>().set_structure_3d_atom_scale(settings.atom_scale);
    window_.global<Structure3DState>().set_structure_3d_phase_dim_non_matching(
        settings.dim_non_matching);
    window_.global<Structure3DState>().set_structure_3d_phase_hide_non_matching(
        settings.hide_non_matching);
    window_.global<Structure3DState>().set_structure_3d_phase_matching_atoms(static_cast<int>(
        settings.is_2d_mode ? heatmap.matching_atom_count : hist.matching_atom_count));
    window_.global<Structure3DState>().set_structure_3d_phase_total_atoms(
        static_cast<int>(settings.is_2d_mode ? heatmap.total_atom_count : hist.total_atom_count));
    window_.global<Structure3DState>().set_structure_3d_phase_descriptor_name(
        slint::SharedString(descriptorToString(settings.descriptor)));
    window_.global<Structure3DState>().set_structure_3d_phase_colorbar_image(colorbar_img);
    window_.global<Structure3DState>().set_structure_3d_phase_histogram_counts(counts_model);

    window_.global<Structure3DState>().set_structure_3d_phase_is_2d_mode(settings.is_2d_mode);
    window_.global<Structure3DState>().set_structure_3d_phase_descriptor_y(
        static_cast<int>(settings.descriptor_y));
    window_.global<Structure3DState>().set_structure_3d_phase_min_threshold_y(
        settings.min_threshold_y);
    window_.global<Structure3DState>().set_structure_3d_phase_max_threshold_y(
        settings.max_threshold_y);
    window_.global<Structure3DState>().set_structure_3d_phase_domain_min_y(heatmap.min_y);
    window_.global<Structure3DState>().set_structure_3d_phase_domain_max_y(heatmap.max_y);
    window_.global<Structure3DState>().set_structure_3d_phase_descriptor_name_y(
        slint::SharedString(descriptorToString(settings.descriptor_y)));
    window_.global<Structure3DState>().set_structure_3d_phase_heatmap_image(heatmap_img);
    window_.global<Structure3DState>().set_structure_3d_phase_crystal_markers(markers_model);
  };

  safeInvokeOnWindow(std::move(apply_to_window));
}

std::shared_ptr<const FramePhaseDescriptors>
Structure3DController::getOrComputeDescriptors(std::size_t frame_index) {
  return phase_service_ ? phase_service_->getOrComputeDescriptors(frame_index) : nullptr;
}

std::shared_ptr<const calculators::SteinhardtCalculator::SteinhardtParams>
Structure3DController::getOrComputeSteinhardt(std::size_t frame_index) {
  return phase_service_ ? phase_service_->getOrComputeSteinhardt(frame_index) : nullptr;
}

void Structure3DController::requestPhaseCalculation(std::size_t frame_index) {
  if (phase_service_ != nullptr) {
    phase_service_->requestCalculation(frame_index);
  }
}

void Structure3DController::updateScenePhaseVisuals() {
  const std::scoped_lock lock(mutex_);
  updateScenePhaseVisualsLocked();
}

void Structure3DController::updateScenePhaseVisualsLocked() {
  if (scene_ == nullptr) {
    return;
  }
  if (phase_service_ != nullptr) {
    const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
    phase_service_->applyVisualsToScene(*scene_, active_frame);
  }
  applyAtomInspectionHighlightLocked();
  applyMeasurementHighlightLocked();
  std::size_t matched_brush = 0;
  applyRadialBrushHighlightLocked(matched_brush);
  applyElementVisibilityLocked();
  applySlabClippingLocked();
  applyCoreAtomColoringLocked();
  applyPolyhedraLocked();
  applyMotionTrailsLocked();
  scene_dirty_ = true;
}

} // namespace correlation::app
