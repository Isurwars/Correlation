/**
 * @file PhaseSearchService.cpp
 * @brief PhaseSearchService lifecycle, configuration getters/setters, and prebake control.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PhaseSearchService.hpp"
#include "app/viewmodel/phase/PhaseInternalHelpers.hpp"

#include <algorithm>
#include <cstddef>
#include <memory>
#include <mutex>
#include <utility>

namespace correlation::app {

using phase_detail::hasRequiredDescriptors;

PhaseSearchService::PhaseSearchService(CellProvider cell_provider,
                                       ActiveFrameProvider active_frame_provider,
                                       TotalFramesProvider total_frames_provider,
                                       UpdateCallback on_phase_updated,
                                       std::shared_ptr<std::atomic<bool>> alive)
    : cell_provider_(std::move(cell_provider)),
      active_frame_provider_(std::move(active_frame_provider)),
      total_frames_provider_(std::move(total_frames_provider)),
      on_phase_updated_(std::move(on_phase_updated)), alive_(std::move(alive)) {
  phase_worker_ = std::jthread([this] { phaseWorkerLoop(); });
}

PhaseSearchService::~PhaseSearchService() {
  {
    const std::scoped_lock lock(phase_mutex_);
    stop_phase_worker_.store(true);
  }
  phase_cv_.notify_all();
  if (phase_worker_.joinable()) {
    phase_worker_.join();
  }
}

void PhaseSearchService::setEnabled(bool enabled) {
  {
    const std::scoped_lock lock(phase_mutex_);
    phase_settings_.enabled = enabled;
    if (enabled) {
      startPrebakeLocked();
    } else {
      cancelPrebakeLocked();
    }
  }
  phase_cv_.notify_one();
}

bool PhaseSearchService::isEnabled() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.enabled;
}

void PhaseSearchService::setDescriptor(PhaseDescriptor descriptor) {
  {
    const std::scoped_lock lock(phase_mutex_);
    phase_settings_.preset = CrystalPreset::Custom;
    phase_settings_.descriptor = descriptor;
    const auto [domain_min, domain_max] = getDescriptorDomain(descriptor);
    phase_settings_.min_threshold = domain_min;
    phase_settings_.max_threshold = domain_max;
    if (phase_settings_.enabled) {
      startPrebakeLocked();
    }
  }
  phase_cv_.notify_one();
}

PhaseDescriptor PhaseSearchService::descriptor() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.descriptor;
}

void PhaseSearchService::setCrystalPreset(CrystalPreset preset) {
  {
    const std::scoped_lock lock(phase_mutex_);
    phase_settings_.preset = preset;
    if (preset != CrystalPreset::Custom) {
      const auto config = getPresetConfig(preset);
      if (phase_settings_.is_2d_mode && config.is_2d) {
        phase_settings_.descriptor = config.descriptor_2d_x;
        phase_settings_.min_threshold = config.min_threshold_2d_x;
        phase_settings_.max_threshold = config.max_threshold_2d_x;
        phase_settings_.descriptor_y = config.descriptor_2d_y;
        phase_settings_.min_threshold_y = config.min_threshold_2d_y;
        phase_settings_.max_threshold_y = config.max_threshold_2d_y;
      } else {
        phase_settings_.descriptor = config.descriptor;
        phase_settings_.min_threshold = config.min_threshold;
        phase_settings_.max_threshold = config.max_threshold;
        if (config.is_2d) {
          phase_settings_.descriptor_y = config.descriptor_2d_y;
          phase_settings_.min_threshold_y = config.min_threshold_2d_y;
          phase_settings_.max_threshold_y = config.max_threshold_2d_y;
        }
      }
    }
    if (phase_settings_.enabled) {
      startPrebakeLocked();
    }
  }
  phase_cv_.notify_one();
}

CrystalPreset PhaseSearchService::crystalPreset() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.preset;
}

void PhaseSearchService::setThresholds(float min_threshold, float max_threshold) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.preset = CrystalPreset::Custom;
  phase_settings_.min_threshold = std::min(min_threshold, max_threshold);
  phase_settings_.max_threshold = std::max(min_threshold, max_threshold);
}

float PhaseSearchService::minThreshold() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.min_threshold;
}

float PhaseSearchService::maxThreshold() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.max_threshold;
}

void PhaseSearchService::setColormap(plotters::ColormapType colormap) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.colormap = colormap;
}

plotters::ColormapType PhaseSearchService::colormap() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.colormap;
}

void PhaseSearchService::setHaloIntensity(float intensity) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.halo_intensity = std::clamp(intensity, 0.1F, 1.0F);
}

float PhaseSearchService::haloIntensity() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.halo_intensity;
}

void PhaseSearchService::setHaloRadiusRatio(float ratio) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.halo_radius_ratio = std::clamp(ratio, 1.0F, 5.0F);
}

float PhaseSearchService::haloRadiusRatio() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.halo_radius_ratio;
}

void PhaseSearchService::setAtomScale(float scale) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.atom_scale = std::clamp(scale, 0.05F, 2.0F);
}

float PhaseSearchService::atomScale() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.atom_scale;
}

void PhaseSearchService::setDimNonMatching(bool dim) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.dim_non_matching = dim;
}

bool PhaseSearchService::isDimNonMatching() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.dim_non_matching;
}

void PhaseSearchService::setHideNonMatching(bool hide) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.hide_non_matching = hide;
}

bool PhaseSearchService::isHideNonMatching() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.hide_non_matching;
}

void PhaseSearchService::set2DMode(bool is_2d) {
  {
    const std::scoped_lock lock(phase_mutex_);
    phase_settings_.is_2d_mode = is_2d;
    if (phase_settings_.enabled) {
      startPrebakeLocked();
    }
  }
  phase_cv_.notify_one();
}

bool PhaseSearchService::is2DMode() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.is_2d_mode;
}

void PhaseSearchService::setDescriptorY(PhaseDescriptor desc_y) {
  {
    const std::scoped_lock lock(phase_mutex_);
    phase_settings_.preset = CrystalPreset::Custom;
    phase_settings_.descriptor_y = desc_y;
    const auto [dmin, dmax] = getDescriptorDomain(desc_y);
    phase_settings_.min_threshold_y = dmin;
    phase_settings_.max_threshold_y = dmax;
    if (phase_settings_.enabled) {
      startPrebakeLocked();
    }
  }
  phase_cv_.notify_one();
}

PhaseDescriptor PhaseSearchService::descriptorY() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.descriptor_y;
}

void PhaseSearchService::setThresholds2D(float min_x, float max_x, float min_y, float max_y) {
  const std::scoped_lock lock(phase_mutex_);
  phase_settings_.preset = CrystalPreset::Custom;
  phase_settings_.min_threshold = std::min(min_x, max_x);
  phase_settings_.max_threshold = std::max(min_x, max_x);
  phase_settings_.min_threshold_y = std::min(min_y, max_y);
  phase_settings_.max_threshold_y = std::max(min_y, max_y);
}

float PhaseSearchService::minThresholdY() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.min_threshold_y;
}

float PhaseSearchService::maxThresholdY() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_.max_threshold_y;
}

PhaseSearchSettings PhaseSearchService::settings() const noexcept {
  const std::scoped_lock lock(phase_mutex_);
  return phase_settings_;
}

PhaseHistogram PhaseSearchService::latestHistogram() const {
  const std::scoped_lock lock(phase_mutex_);
  return latest_histogram_;
}

PhaseHeatmap2D PhaseSearchService::latestHeatmap() const {
  const std::scoped_lock lock(phase_mutex_);
  return latest_heatmap_;
}

const PhaseDescriptorsLRUCache &PhaseSearchService::lruCache() const noexcept { return lru_cache_; }

PhaseDescriptorsLRUCache &PhaseSearchService::lruCache() noexcept { return lru_cache_; }

void PhaseSearchService::setGpuDescriptorEvaluator(GpuDescriptorEvaluator evaluator) {
  const std::scoped_lock lock(phase_mutex_);
  gpu_evaluator_ = std::move(evaluator);
}

void PhaseSearchService::clearCache() {
  cancelPrebake();
  {
    const std::scoped_lock lock(phase_mutex_);
    ref_frame0_analyzer_.reset();
  }
  lru_cache_.clear();
}

void PhaseSearchService::startPrebakeLocked() { prebake_active_.store(true); }

void PhaseSearchService::cancelPrebakeLocked() {
  prebake_active_.store(false);
  is_computing_.store(false);
}

void PhaseSearchService::startPrebake() {
  {
    const std::scoped_lock lock(phase_mutex_);
    if (!phase_settings_.enabled) {
      return;
    }
    startPrebakeLocked();
  }
  phase_cv_.notify_one();
}

void PhaseSearchService::cancelPrebake() {
  const std::scoped_lock lock(phase_mutex_);
  cancelPrebakeLocked();
}

bool PhaseSearchService::isFrameReady(std::size_t frame_index) const {
  PhaseSearchSettings active_settings;
  {
    const std::scoped_lock lock(phase_mutex_);
    active_settings = phase_settings_;
  }
  if (!active_settings.enabled) {
    return true;
  }
  const auto cached = lru_cache_.peek(frame_index);
  return cached != nullptr && hasRequiredDescriptors(*cached, active_settings);
}

PhasePrebakeStatus PhaseSearchService::prebakeStatus() const {
  PhaseSearchSettings active_settings;
  {
    const std::scoped_lock lock(phase_mutex_);
    active_settings = phase_settings_;
  }
  const std::size_t total = total_frames_provider_ ? total_frames_provider_() : 0UL;
  if (!active_settings.enabled || total == 0) {
    return PhasePrebakeStatus{};
  }
  const std::size_t target_total = std::min(total, lru_cache_.capacity());
  const std::size_t cached =
      lru_cache_.countMatching([&active_settings](const FramePhaseDescriptors &desc) {
        return hasRequiredDescriptors(desc, active_settings);
      });
  const float progress =
      (target_total > 0)
          ? std::clamp(static_cast<float>(cached) / static_cast<float>(target_total), 0.0F, 1.0F)
          : 1.0F;
  return PhasePrebakeStatus{
      .progress = progress,
      .cached_frames = cached,
      .total_frames = target_total,
      .is_computing = is_computing_.load() || (prebake_active_.load() && cached < target_total),
  };
}

void PhaseSearchService::requestCalculation(std::size_t frame_index) {
  {
    const std::scoped_lock lock(phase_mutex_);
    requested_phase_frame_.store(static_cast<int64_t>(frame_index));
  }
  phase_cv_.notify_one();
}

} // namespace correlation::app
