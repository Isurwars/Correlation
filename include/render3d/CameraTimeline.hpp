/**
 * @file CameraTimeline.hpp
 * @brief Keyframe camera animation timeline with smooth Catmull-Rom spline interpolation for
 * orbit and flythrough scientific movies.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "render3d/Camera3D.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace correlation::render3d {

/**
 * @struct CameraKeyframe
 * @brief Single timestamped camera pose along an animation timeline.
 */
struct CameraKeyframe {
  double time_sec{0.0};
  std::array<float, 3> target{0.0F, 0.0F, 0.0F};
  float distance{20.0F};
  float azimuth_deg{45.0F};
  float elevation_deg{25.0F};
  float fov_deg{45.0F};
  bool orthographic{false};
};

/**
 * @class CameraTimeline
 * @brief Stores ordered camera keyframes and evaluates smooth C^1 Catmull-Rom interpolated
 * Camera3D poses at arbitrary timestamps.
 */
class CameraTimeline {
public:
  /**
   * @brief Inserts a keyframe (sorted by time_sec; replaces existing keyframe within 1e-5 s).
   */
  void addKeyframe(const CameraKeyframe &keyframe);

  /**
   * @brief Removes keyframe at index if in bounds.
   */
  bool removeKeyframe(std::size_t index);

  /**
   * @brief Clears all keyframes.
   */
  void clear() noexcept { keyframes_.clear(); }

  [[nodiscard]] std::size_t keyframeCount() const noexcept { return keyframes_.size(); }
  [[nodiscard]] const std::vector<CameraKeyframe> &keyframes() const noexcept { return keyframes_; }

  /**
   * @brief Returns total timeline duration (last_time - first_time) in seconds.
   */
  [[nodiscard]] double durationSec() const noexcept;

  /**
   * @brief Evaluates the interpolated Camera3D pose at time_sec using Catmull-Rom splines.
   * @param[in] time_sec Evaluation timestamp in seconds (clamped to timeline bounds).
   * @param[in] viewport_width Active viewport width in pixels.
   * @param[in] viewport_height Active viewport height in pixels.
   * @return Interpolated Camera3D ready for rendering.
   */
  [[nodiscard]] Camera3D evaluate(double time_sec, float viewport_width = 800.0F,
                                  float viewport_height = 600.0F) const noexcept;

  /**
   * @brief Creates a smooth 360-degree turntable orbit timeline around target.
   */
  [[nodiscard]] static CameraTimeline makeOrbit(const std::array<float, 3> &target, float distance,
                                                float elevation_deg = 22.0F,
                                                double duration_sec = 4.0, float turns = 1.0F);

private:
  std::vector<CameraKeyframe> keyframes_;
};

} // namespace correlation::render3d
