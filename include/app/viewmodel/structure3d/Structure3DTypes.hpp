/**
 * @file Structure3DTypes.hpp
 * @brief Value types and configuration structs for 3D molecular visualization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "math/LinearAlgebra.hpp"

#include <chrono>
#include <string>

namespace correlation::app {

/**
 * @struct SlabClipConfig
 * @brief Normalized [0, 1] X/Y/Z bounding box clipping configuration for the 3D scene.
 */
struct SlabClipConfig {
  bool enabled{false};
  float x_min{0.0F};
  float x_max{1.0F};
  float y_min{0.0F};
  float y_max{1.0F};
  float z_min{0.0F};
  float z_max{1.0F};
};

/**
 * @struct SceneOverlaysConfig
 * @brief Interactive oblique slice plane, 3D mesh/arrow layer visibility, and annotation settings.
 */
struct SceneOverlaysConfig {
  bool slice_enabled{false};
  float slice_nx{0.0F};
  float slice_ny{0.0F};
  float slice_nz{1.0F};
  float slice_offset{0.0F};
  float slice_slab_width{0.0F};
  bool slice_invert{false};
  bool meshes_visible{true};
  bool meshes_wireframe{false};
  float meshes_opacity{0.65F};
  bool arrows_visible{true};
  bool show_scale_bar{true};
  bool show_colorbar{true};
  std::string caption_text;
};

/**
 * @struct CameraAnimState
 * @brief Interpolation state for smooth animated 3D camera transitions.
 */
struct CameraAnimState {
  bool active{false};
  std::chrono::steady_clock::time_point start_time;
  float duration_sec{0.22F};
  math::Vector3<float> start_target{0.0F, 0.0F, 0.0F};
  math::Vector3<float> end_target{0.0F, 0.0F, 0.0F};
  float start_distance{20.0F};
  float end_distance{20.0F};
  float start_azimuth{0.0F};
  float end_azimuth{0.0F};
  float start_elevation{20.0F};
  float end_elevation{20.0F};
};

/**
 * @struct CameraBookmark
 * @brief Saved camera viewpoint bookmark for rapid recall within a session.
 */
struct CameraBookmark {
  int id{0};
  std::string name;
  math::Vector3<float> target{0.0F, 0.0F, 0.0F};
  float distance{20.0F};
  float azimuth{0.0F};
  float elevation{20.0F};
  bool isometric{false};
};

} // namespace correlation::app
