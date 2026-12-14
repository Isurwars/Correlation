/**
 * @file Structure3DCamera.cpp
 * @brief Camera orbit, pan, zoom, smooth animations, presets, bookmarks, and HUD sync.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "render3d/RayPicker.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <format>
#include <memory>
#include <vector>

namespace correlation::app {

void Structure3DController::handleRotate(float delta_x, float delta_y) {
  constexpr float K_ORBIT_SENSITIVITY = 0.4F; // degrees per logical pixel
  {
    const std::scoped_lock lock(mutex_);
    cancelCameraAnimationLocked();
    camera_.orbit(delta_x * K_ORBIT_SENSITIVITY, delta_y * K_ORBIT_SENSITIVITY);
    is_interacting_ = true;
  }
  syncCameraHudToWindow();
  requestRender();
}

void Structure3DController::handlePan(float delta_x, float delta_y) {
  {
    const std::scoped_lock lock(mutex_);
    cancelCameraAnimationLocked();
    camera_.pan(delta_x, delta_y);
    is_interacting_ = true;
  }
  syncCameraHudToWindow();
  requestRender();
}

void Structure3DController::handleZoom(float delta) {
  constexpr float K_ZOOM_SENSITIVITY = 0.18F; // ~16.5% distance change per wheel notch
  const float clamped_delta = std::clamp(delta, -4.0F, 4.0F);
  {
    const std::scoped_lock lock(mutex_);
    cancelCameraAnimationLocked();
    camera_.zoom(clamped_delta * K_ZOOM_SENSITIVITY);
    is_interacting_ = true;
  }
  syncCameraHudToWindow();
  requestRender();
}

void Structure3DController::startCameraAnimationLocked(const math::Vector3<float> &target,
                                                       float distance, float azimuth_deg,
                                                       float elevation_deg) {
  if (!is_active_) {
    camera_anim_.active = false;
    camera_.setTarget(target);
    camera_.setDistance(distance);
    camera_.setOrientation(azimuth_deg, elevation_deg);
    return;
  }
  camera_anim_.active = true;
  camera_anim_.start_time = std::chrono::steady_clock::now();
  camera_anim_.duration_sec = 0.22F;
  camera_anim_.start_target = camera_.target();
  camera_anim_.end_target = target;
  camera_anim_.start_distance = camera_.distance();
  camera_anim_.end_distance = distance;
  camera_anim_.start_azimuth = camera_.azimuth();
  camera_anim_.end_azimuth = azimuth_deg;
  camera_anim_.start_elevation = camera_.elevation();
  camera_anim_.end_elevation = elevation_deg;
  safeInvokeOnWindow(
      [this] { window_.global<Structure3DState>().set_structure_3d_camera_animating(true); });
}

void Structure3DController::cancelCameraAnimationLocked() {
  if (!camera_anim_.active) {
    return;
  }
  camera_anim_.active = false;
  safeInvokeOnWindow(
      [this] { window_.global<Structure3DState>().set_structure_3d_camera_animating(false); });
}

void Structure3DController::tickCameraAnimation() {
  bool still_active = false;
  {
    const std::scoped_lock lock(mutex_);
    if (!camera_anim_.active) {
      return;
    }
    const float elapsed =
        std::chrono::duration<float>(std::chrono::steady_clock::now() - camera_anim_.start_time)
            .count();
    const float raw_t = std::clamp(elapsed / camera_anim_.duration_sec, 0.0F, 1.0F);
    const float inv_t = 1.0F - raw_t;
    const float ease_t = 1.0F - inv_t * inv_t * inv_t; // cubic ease-out

    const auto target =
        camera_anim_.start_target + (camera_anim_.end_target - camera_anim_.start_target) * ease_t;
    const float dist = camera_anim_.start_distance +
                       (camera_anim_.end_distance - camera_anim_.start_distance) * ease_t;

    // Shortest-path angular interpolation for azimuth
    const float delta_az =
        std::fmod(camera_anim_.end_azimuth - camera_anim_.start_azimuth + 540.0F, 360.0F) - 180.0F;
    const float az_deg = camera_anim_.start_azimuth + delta_az * ease_t;
    const float el_deg = camera_anim_.start_elevation +
                         (camera_anim_.end_elevation - camera_anim_.start_elevation) * ease_t;

    camera_.setTarget(target);
    camera_.setDistance(dist);
    camera_.setOrientation(az_deg, el_deg);

    if (raw_t >= 1.0F) {
      camera_anim_.active = false;
    }
    still_active = camera_anim_.active;
  }
  if (!still_active) {
    safeInvokeOnWindow(
        [this] { window_.global<Structure3DState>().set_structure_3d_camera_animating(false); });
  }
  syncCameraHudToWindow();
  requestRender();
}

void Structure3DController::handleResetView() {
  {
    const std::scoped_lock lock(mutex_);
    render3d::Camera3D target_cam = camera_;
    if (scene_ != nullptr) {
      target_cam.fitToBox(scene_->boundsMin(), scene_->boundsMax());
    } else {
      target_cam.fitToBox(math::Vector3<float>{-10.0F, -10.0F, -10.0F},
                          math::Vector3<float>{10.0F, 10.0F, 10.0F});
    }
    startCameraAnimationLocked(target_cam.target(), target_cam.distance(), 45.0F, 35.26F);
  }
  syncCameraHudToWindow();
  requestRender();
}

void Structure3DController::handleSetCameraPreset(int preset_idx) {
  {
    const std::scoped_lock lock(mutex_);
    const float cur_az = camera_anim_.active ? camera_anim_.end_azimuth : camera_.azimuth();
    const float cur_el = camera_anim_.active ? camera_anim_.end_elevation : camera_.elevation();
    const auto is_aligned = [cur_az, cur_el](float azimuth, float elevation) noexcept {
      const float daz = std::remainder(cur_az - azimuth, 360.0F);
      return std::abs(daz) < 2.0F && std::abs(cur_el - elevation) < 2.0F;
    };

    float target_az = 45.0F;
    float target_el = 35.26F;
    switch (preset_idx) {
    case 0: // Top (+Z) / Bottom (-Z)
      target_az = 0.0F;
      target_el = is_aligned(0.0F, 89.0F) ? -89.0F : 89.0F;
      break;
    case 1: // Front (+Y) / Back (-Y)
      target_az = is_aligned(0.0F, 0.0F) ? 180.0F : 0.0F;
      target_el = 0.0F;
      break;
    case 2: // Side (+X) / Opposite (-X)
      target_az = is_aligned(90.0F, 0.0F) ? -90.0F : 90.0F;
      target_el = 0.0F;
      break;
    case 3: // Isometric
    default:
      target_az = 45.0F;
      target_el = 35.26F;
      break;
    }
    startCameraAnimationLocked(camera_.target(), camera_.distance(), target_az, target_el);
  }
  syncCameraHudToWindow();
  requestRender();
}

void Structure3DController::handleFocusPickedAtom() {
  bool focused = false;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ != nullptr && picked_atom_index_.has_value() &&
        *picked_atom_index_ < scene_->atoms().size()) {
      const auto &atom = scene_->atoms()[*picked_atom_index_];
      const float focus_dist = std::max(8.0F, atom.covalent_radius * 9.0F);
      camera_.setClipPlanes(0.1F, std::max(200.0F, focus_dist * 25.0F));
      startCameraAnimationLocked(atom.position, focus_dist, camera_.azimuth(), camera_.elevation());
      focused = true;
    }
  }
  if (focused) {
    syncCameraHudToWindow();
    requestRender();
  }
}

void Structure3DController::syncCameraHudToWindow() {
  render3d::CameraHudMetrics metrics{};
  bool has_measurement = false;
  {
    const std::scoped_lock lock(mutex_);
    metrics = render3d::computeCameraHudMetrics(camera_, static_cast<float>(viewport_dims_.height));
    has_measurement = measured_atom_indices_.size() >= 2;
  }
  safeInvokeOnWindow([this, metrics] {
    CameraHudState hud{};
    hud.ax_x = metrics.axis_x[0];
    hud.ax_y = metrics.axis_x[1];
    hud.ay_x = metrics.axis_y[0];
    hud.ay_y = metrics.axis_y[1];
    hud.az_x = metrics.axis_z[0];
    hud.az_y = metrics.axis_z[1];
    hud.scale_bar_px = metrics.scale_bar_px;
    hud.scale_bar_label = slint::SharedString(metrics.scale_bar_label);
    window_.global<Structure3DState>().set_structure_3d_camera_hud(hud);
  });
  if (has_measurement) {
    syncMeasurementToWindow();
  }
}

void Structure3DController::handleSaveCameraBookmark() {
  constexpr std::size_t K_MAX_BOOKMARKS = 6;
  {
    const std::scoped_lock lock(mutex_);
    if (camera_bookmarks_.size() >= K_MAX_BOOKMARKS) {
      camera_bookmarks_.erase(camera_bookmarks_.begin());
    }
    const int bookmark_id = next_bookmark_id_++;
    camera_bookmarks_.push_back(CameraBookmark{
        .id = bookmark_id,
        .name = std::format("View {}", bookmark_id),
        .target = camera_.target(),
        .distance = camera_.distance(),
        .azimuth = camera_.azimuth(),
        .elevation = camera_.elevation(),
        .isometric = camera_.isOrthographic(),
    });
  }
  syncCameraBookmarksToWindow();
}

void Structure3DController::handleRecallCameraBookmark(int bookmark_id) {
  bool found = false;
  bool target_iso = false;
  {
    const std::scoped_lock lock(mutex_);
    for (const auto &bookmark : camera_bookmarks_) {
      if (bookmark.id == bookmark_id) {
        camera_.setProjectionMode(bookmark.isometric ? render3d::ProjectionMode::Orthographic
                                                     : render3d::ProjectionMode::Perspective);
        target_iso = bookmark.isometric;
        startCameraAnimationLocked(bookmark.target, bookmark.distance, bookmark.azimuth,
                                   bookmark.elevation);
        found = true;
        break;
      }
    }
  }
  if (found) {
    safeInvokeOnWindow([this, target_iso] {
      window_.global<Structure3DState>().set_structure_3d_isometric(target_iso);
    });
    syncCameraHudToWindow();
    requestRender(true);
  }
}

void Structure3DController::handleDeleteCameraBookmark(int bookmark_id) {
  bool removed = false;
  {
    const std::scoped_lock lock(mutex_);
    const auto old_size = camera_bookmarks_.size();
    std::erase_if(camera_bookmarks_, [bookmark_id](const CameraBookmark &bookmark) {
      return bookmark.id == bookmark_id;
    });
    removed = camera_bookmarks_.size() != old_size;
  }
  if (removed) {
    syncCameraBookmarksToWindow();
  }
}

void Structure3DController::syncCameraBookmarksToWindow() {
  auto model = std::make_shared<slint::VectorModel<CameraBookmarkItem>>();
  {
    const std::scoped_lock lock(mutex_);
    for (const auto &bookmark : camera_bookmarks_) {
      model->push_back(CameraBookmarkItem{
          .id = bookmark.id,
          .name = slint::SharedString(bookmark.name),
      });
    }
  }
  safeInvokeOnWindow([this, model = std::move(model)] {
    window_.global<Structure3DState>().set_structure_3d_camera_bookmarks(model);
  });
}

void Structure3DController::handleMiniHudClick(float norm_x) {
  if (norm_x < 0.0F) {
    setRadialBrushDistance(std::nullopt);
    return;
  }
  std::optional<double> target_r;
  {
    const std::scoped_lock lock(mutex_);
    if (active_dist_metric_ == analysis::DistributionMetric::RDF) {
      const auto &cfg = metric_plot_configs_.at(0);
      double lo_r = cfg.manual_x_min.has_value() ? static_cast<double>(*cfg.manual_x_min) : 0.0;
      double hi_r = cfg.manual_x_max.has_value() ? static_cast<double>(*cfg.manual_x_max) : 10.0;
      if (hi_r <= lo_r) {
        lo_r = 0.0;
        hi_r = 10.0;
      }
      target_r = lo_r + (std::clamp(static_cast<double>(norm_x), 0.0, 1.0) * (hi_r - lo_r));
    }
  }
  setRadialBrushDistance(target_r);
}

} // namespace correlation::app
