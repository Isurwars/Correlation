/**
 * @file PhaseWorkerLoop.cpp
 * @brief Asynchronous background descriptor worker thread and trajectory prebake loop.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PhaseSearchService.hpp"
#include "app/viewmodel/phase/PhaseInternalHelpers.hpp"
#include "core/Trajectory.hpp"

#include <cstddef>
#include <memory>
#include <mutex>
#include <optional>

namespace correlation::app {

using phase_detail::hasRequiredDescriptors;

int64_t
PhaseSearchService::findNextUncachedPrebakeFrame(const PhaseSearchSettings &settings) const {
  const std::size_t total = total_frames_provider_ ? total_frames_provider_() : 0UL;
  if (total == 0) {
    return -1;
  }
  const std::size_t cap = std::min(total, lru_cache_.capacity());
  const std::size_t start = active_frame_provider_ ? (active_frame_provider_() % total) : 0UL;
  for (std::size_t offset = 0; offset < cap; ++offset) {
    const std::size_t cand = (start + offset) % total;
    const auto cached = lru_cache_.peek(cand);
    if (!cached || !hasRequiredDescriptors(*cached, settings)) {
      return static_cast<int64_t>(cand);
    }
  }
  return -1;
}

int64_t PhaseSearchService::waitForNextPhaseFrame() {
  while (!stop_phase_worker_.load()) {
    PhaseSearchSettings active_settings;
    {
      std::unique_lock lock(phase_mutex_);
      phase_cv_.wait(lock, [this] {
        return stop_phase_worker_.load() || requested_phase_frame_.load() >= 0 ||
               prebake_active_.load();
      });
      if (stop_phase_worker_.load()) {
        return -1;
      }
      if (const int64_t req = requested_phase_frame_.exchange(-1); req >= 0) {
        return req;
      }
      active_settings = phase_settings_;
    }

    if (!prebake_active_.load() || !active_settings.enabled) {
      prebake_active_.store(false);
      is_computing_.store(false);
      continue;
    }

    const int64_t next_frame = findNextUncachedPrebakeFrame(active_settings);
    if (next_frame >= 0) {
      return next_frame;
    }

    prebake_active_.store(false);
    is_computing_.store(false);
    if (on_phase_updated_) {
      on_phase_updated_();
    }
  }
  return -1;
}

void PhaseSearchService::processTargetPhaseFrame(int64_t target_frame) {
  if (target_frame < 0) {
    return;
  }
  is_computing_.store(true);
  const auto frame_idx = static_cast<std::size_t>(target_frame);
  PhaseSearchSettings active_settings;
  {
    const std::scoped_lock lock(phase_mutex_);
    active_settings = phase_settings_;
  }
  auto descriptors = lru_cache_.get(frame_idx);
  if (!descriptors || !hasRequiredDescriptors(*descriptors, active_settings)) {
    descriptors = computeDescriptorsSync(frame_idx);
    if (descriptors) {
      lru_cache_.put(frame_idx, descriptors);
    }
  }

  const std::size_t active_frame = active_frame_provider_ ? active_frame_provider_() : 0UL;
  if (descriptors && frame_idx == active_frame) {
    const std::scoped_lock lock(phase_mutex_);
    if (phase_settings_.is_2d_mode) {
      latest_heatmap_ = computePhaseHeatmap(descriptors.get());
    } else {
      latest_histogram_ = computePhaseHistogram(descriptors.get());
    }
  }

  is_computing_.store(prebake_active_.load() || requested_phase_frame_.load() >= 0);
  if (on_phase_updated_) {
    on_phase_updated_();
  }
}

void PhaseSearchService::phaseWorkerLoop() {
  while (!stop_phase_worker_.load()) {
    const auto target_frame = waitForNextPhaseFrame();
    if (target_frame < 0 || stop_phase_worker_.load()) {
      break;
    }
    processTargetPhaseFrame(target_frame);
  }
}

} // namespace correlation::app
