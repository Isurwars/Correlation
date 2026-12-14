/**
 * @file CameraTimeline.cpp
 * @brief Catmull-Rom spline camera keyframe interpolation and orbit preset generator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/CameraTimeline.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace correlation::render3d {

namespace {

[[nodiscard]] double catmullRomScalar(double val0, double val1, double val2, double val3,
                                      double param_t) noexcept {
  const double t_sq = param_t * param_t;
  const double t_cu = t_sq * param_t;
  return 0.5 * ((2.0 * val1) + ((-val0 + val2) * param_t) +
                (((2.0 * val0) - (5.0 * val1) + (4.0 * val2) - val3) * t_sq) +
                ((-val0 + (3.0 * val1) - (3.0 * val2) + val3) * t_cu));
}

[[nodiscard]] Camera3D keyframeToCamera(const CameraKeyframe &key, float viewport_w,
                                        float viewport_h) noexcept {
  Camera3D cam;
  cam.setViewport(viewport_w, viewport_h);
  cam.setTarget({key.target[0], key.target[1], key.target[2]});
  cam.setDistance(key.distance);
  cam.setOrientation(key.azimuth_deg, key.elevation_deg);
  cam.setFov(key.fov_deg);
  cam.setProjectionMode(key.orthographic ? ProjectionMode::Orthographic
                                         : ProjectionMode::Perspective);
  return cam;
}

} // namespace

void CameraTimeline::addKeyframe(const CameraKeyframe &keyframe) {
  for (auto &existing : keyframes_) {
    if (std::abs(existing.time_sec - keyframe.time_sec) <= 1e-5) {
      existing = keyframe;
      return;
    }
  }
  keyframes_.push_back(keyframe);
  std::ranges::sort(keyframes_, [](const CameraKeyframe &lhs, const CameraKeyframe &rhs) {
    return lhs.time_sec < rhs.time_sec;
  });
}

bool CameraTimeline::removeKeyframe(std::size_t index) {
  if (index >= keyframes_.size()) {
    return false;
  }
  keyframes_.erase(keyframes_.begin() + static_cast<std::ptrdiff_t>(index));
  return true;
}

double CameraTimeline::durationSec() const noexcept {
  if (keyframes_.size() < 2U) {
    return 0.0;
  }
  return keyframes_.back().time_sec - keyframes_.front().time_sec;
}

Camera3D CameraTimeline::evaluate(double time_sec, float viewport_width,
                                  float viewport_height) const noexcept {
  if (keyframes_.empty()) {
    Camera3D cam;
    cam.setViewport(viewport_width, viewport_height);
    return cam;
  }
  if (keyframes_.size() == 1U || time_sec <= keyframes_.front().time_sec) {
    return keyframeToCamera(keyframes_.front(), viewport_width, viewport_height);
  }
  if (time_sec >= keyframes_.back().time_sec) {
    return keyframeToCamera(keyframes_.back(), viewport_width, viewport_height);
  }

  std::size_t seg = 0U;
  while (seg + 1U < keyframes_.size() && keyframes_[seg + 1U].time_sec < time_sec) {
    ++seg;
  }

  const std::size_t idx0 = (seg > 0U) ? (seg - 1U) : 0U;
  const std::size_t idx1 = seg;
  const std::size_t idx2 = std::min(seg + 1U, keyframes_.size() - 1U);
  const std::size_t idx3 = std::min(seg + 2U, keyframes_.size() - 1U);

  const auto &kf0 = keyframes_[idx0];
  const auto &kf1 = keyframes_[idx1];
  const auto &kf2 = keyframes_[idx2];
  const auto &kf3 = keyframes_[idx3];

  const double span = kf2.time_sec - kf1.time_sec;
  const double local_t =
      (span > 1e-9) ? std::clamp((time_sec - kf1.time_sec) / span, 0.0, 1.0) : 0.0;

  CameraKeyframe interp;
  interp.time_sec = time_sec;
  for (std::size_t axis = 0U; axis < 3U; ++axis) {
    interp.target.at(axis) =
        static_cast<float>(catmullRomScalar(kf0.target.at(axis), kf1.target.at(axis),
                                            kf2.target.at(axis), kf3.target.at(axis), local_t));
  }
  interp.distance =
      std::max(0.5F, static_cast<float>(catmullRomScalar(kf0.distance, kf1.distance, kf2.distance,
                                                         kf3.distance, local_t)));
  interp.azimuth_deg = static_cast<float>(catmullRomScalar(
      kf0.azimuth_deg, kf1.azimuth_deg, kf2.azimuth_deg, kf3.azimuth_deg, local_t));
  interp.elevation_deg = std::clamp(
      static_cast<float>(catmullRomScalar(kf0.elevation_deg, kf1.elevation_deg, kf2.elevation_deg,
                                          kf3.elevation_deg, local_t)),
      -89.0F, 89.0F);
  interp.fov_deg = std::clamp(static_cast<float>(catmullRomScalar(
                                  kf0.fov_deg, kf1.fov_deg, kf2.fov_deg, kf3.fov_deg, local_t)),
                              5.0F, 120.0F);
  interp.orthographic = (local_t < 0.5) ? kf1.orthographic : kf2.orthographic;
  return keyframeToCamera(interp, viewport_width, viewport_height);
}

CameraTimeline CameraTimeline::makeOrbit(const std::array<float, 3> &target, float distance,
                                         float elevation_deg, double duration_sec, float turns) {
  CameraTimeline timeline;
  constexpr std::size_t K_STEPS = 8U;
  const double total_dur = std::max(duration_sec, 0.1);
  for (std::size_t step = 0U; step <= K_STEPS; ++step) {
    const double frac = static_cast<double>(step) / static_cast<double>(K_STEPS);
    timeline.addKeyframe(CameraKeyframe{
        .time_sec = frac * total_dur,
        .target = target,
        .distance = distance,
        .azimuth_deg = static_cast<float>(frac * 360.0 * static_cast<double>(turns)),
        .elevation_deg = elevation_deg,
        .fov_deg = 45.0F,
        .orthographic = false,
    });
  }
  return timeline;
}

} // namespace correlation::render3d
