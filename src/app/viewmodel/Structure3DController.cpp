/**
 * @file Structure3DController.cpp
 * @brief Implementation of Structure3DController facade for interactive Slint 3D visualization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/Structure3DController.hpp"
#include "AppWindow.h"
#include "app/viewmodel/PhaseExportManager.hpp"
#include "app/viewmodel/TrajectoryExportManager.hpp"
#include "pipeline/PipelineState.hpp"
#include "plotters/ColormapService.hpp"
#include "render3d/PolyhedraBuilder.hpp"
#include "render3d/PublicationRayTracer.hpp"
#include "render3d/RayPicker.hpp"
#include "render3d/RenderEngineFactory.hpp"
#include "render3d/VideoExporter.hpp"
#include "writers/MeshExporter.hpp"
#ifdef CORRELATION_USE_VULKAN
#include "render3d/vulkan/VulkanDevice.hpp"
#include "render3d/vulkan/compute/VulkanComputeService.hpp"
#endif

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <format>
#include <fstream>
#include <iostream>
#include <map>
#include <miniz.h>
#include <utility>

namespace correlation::app {

namespace {

#ifdef CORRELATION_USE_VULKAN
[[nodiscard]] PhaseSearchService::GpuDescriptorEvaluator createVulkanGpuDescriptorEvaluator() {
  struct LazyGpuCompute {
    std::mutex mtx;
    bool attempted{false};
    std::unique_ptr<render3d::vulkan::VulkanDevice> device;
    std::unique_ptr<render3d::vulkan::VulkanComputeService> service;
  };
  const auto gpu_ctx = std::make_shared<LazyGpuCompute>();
  return [gpu_ctx](const core::Cell &cell, PhaseDescriptor desc, real_t cutoff,
                   std::vector<real_t> &out_values) -> bool {
    const std::scoped_lock lock(gpu_ctx->mtx);
    if (!gpu_ctx->attempted) {
      gpu_ctx->attempted = true;
      auto dev = std::make_unique<render3d::vulkan::VulkanDevice>();
      if (dev->initialize()) {
        auto svc = std::make_unique<render3d::vulkan::VulkanComputeService>();
        if (svc->initialize(dev->device(), dev->physicalDevice(), dev->graphicsQueue(),
                            dev->queueFamilyIndex())) {
          gpu_ctx->device = std::move(dev);
          gpu_ctx->service = std::move(svc);
        }
      }
    }
    if (gpu_ctx->service == nullptr || !gpu_ctx->service->isValid()) {
      return false;
    }
    const auto &atoms = cell.atoms();
    std::vector<std::array<float, 4>> pos_buf;
    pos_buf.reserve(atoms.size());
    std::array<float, 4> bmin{1e9F, 1e9F, 1e9F, 0.0F};
    std::array<float, 4> bmax{-1e9F, -1e9F, -1e9F, 0.0F};
    for (const auto &atom : atoms) {
      const float pos_x = atom.position().x();
      const float pos_y = atom.position().y();
      const float pos_z = atom.position().z();
      pos_buf.push_back({pos_x, pos_y, pos_z, 1.0F});
      bmin[0] = std::min(bmin[0], pos_x);
      bmin[1] = std::min(bmin[1], pos_y);
      bmin[2] = std::min(bmin[2], pos_z);
      bmax[0] = std::max(bmax[0], pos_x);
      bmax[1] = std::max(bmax[1], pos_y);
      bmax[2] = std::max(bmax[2], pos_z);
    }
    std::vector<float> gpu_vals;
    if (!gpu_ctx->service->computeDescriptorValues(pos_buf, bmin, bmax, static_cast<float>(cutoff),
                                                   desc, gpu_vals)) {
      return false;
    }
    out_values.resize(gpu_vals.size());
    for (std::size_t idx = 0; idx < gpu_vals.size(); ++idx) {
      out_values[idx] = static_cast<real_t>(gpu_vals[idx]);
    }
    return true;
  };
}
#endif

void applyExportSceneFilters(render3d::Scene3D &frame_scene, const core::Cell &cell,
                             const std::unordered_set<std::string> &hidden_elements,
                             const SlabClipConfig &clip_cfg) {
  if (!hidden_elements.empty()) {
    const auto &cell_atoms = cell.atoms();
    auto &scene_atoms = frame_scene.atoms();
    const std::size_t cnt = std::min(cell_atoms.size(), scene_atoms.size());
    for (std::size_t idx = 0; idx < cnt; ++idx) {
      if (hidden_elements.contains(cell_atoms[idx].element().symbol)) {
        scene_atoms[idx].dim_factor = 0.0F;
        scene_atoms[idx].halo_color.a = 0;
      }
    }
  }
  if (!clip_cfg.enabled) {
    return;
  }
  const auto &min_b = frame_scene.boundsMin();
  const auto &max_b = frame_scene.boundsMax();
  const float span_x = std::max(max_b.x() - min_b.x(), 1e-4F);
  const float span_y = std::max(max_b.y() - min_b.y(), 1e-4F);
  const float span_z = std::max(max_b.z() - min_b.z(), 1e-4F);
  for (auto &atom : frame_scene.atoms()) {
    const auto &pos = atom.position;
    if (pos.x() < min_b.x() + clip_cfg.x_min * span_x ||
        pos.x() > min_b.x() + clip_cfg.x_max * span_x ||
        pos.y() < min_b.y() + clip_cfg.y_min * span_y ||
        pos.y() > min_b.y() + clip_cfg.y_max * span_y ||
        pos.z() < min_b.z() + clip_cfg.z_min * span_z ||
        pos.z() > min_b.z() + clip_cfg.z_max * span_z) {
      atom.dim_factor = 0.0F;
      atom.halo_color.a = 0;
    }
  }
}

[[nodiscard]] std::string formatPerfBadge(double frame_ms, render3d::LodLevel lod, bool quad) {
  const double fps = (frame_ms > 0.1) ? std::min(999.0, 1000.0 / frame_ms) : 999.0;
  if (quad) {
    return std::format("2×2 • {:.0f} FPS", fps);
  }
  std::string_view lod_str = "Low";
  if (lod == render3d::LodLevel::High) {
    lod_str = "High";
  } else if (lod == render3d::LodLevel::Medium) {
    lod_str = "Med";
  }
  return std::format("{:.0f} FPS • {}", fps, lod_str);
}

} // namespace

Structure3DController::Structure3DController(::AppWindow &window, const ProgramOptions &options)
    : window_(window), options_(options), alive_(std::make_shared<std::atomic<bool>>(true)),
      render_pipeline_(std::make_unique<Structure3DRenderPipeline>(
          [this](const slint::Image &img) { window_.set_structure_3d_image(img); }, alive_)) {
  camera_.setViewport(static_cast<float>(viewport_dims_.width),
                      static_cast<float>(viewport_dims_.height));
  camera_.fitToBox(math::Vector3<float>{-10.0F, -10.0F, -10.0F},
                   math::Vector3<float>{10.0F, 10.0F, 10.0F});

  auto cell_provider = [this](std::size_t frame_index)
      -> std::optional<std::pair<core::Cell, analysis::BondCutoffMatrix>> {
    const std::scoped_lock lock(mutex_);
    if (current_trajectory_ && streamer_.totalFrames() > 0) {
      if (frame_index >= current_trajectory_->getFrameCount()) {
        return std::nullopt;
      }
      return std::make_pair(current_trajectory_->getFrame(frame_index),
                            current_trajectory_->getBondCutoffs());
    }
    if (frame_index != 0 || current_cell_.isEmpty()) {
      return std::nullopt;
    }
    return std::make_pair(current_cell_, analysis::BondCutoffMatrix{});
  };

  auto active_frame_provider = [this] -> std::size_t {
    const std::scoped_lock lock(mutex_);
    return streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
  };

  auto total_frames_provider = [this] -> std::size_t {
    const std::scoped_lock lock(mutex_);
    if (current_trajectory_) {
      return current_trajectory_->getFrameCount();
    }
    return current_cell_.isEmpty() ? 0UL : 1UL;
  };

  auto on_phase_updated = [this] {
    updateScenePhaseVisuals();
    requestRender();
    syncPhaseSearchToWindow();
  };

  phase_service_ = std::make_unique<PhaseSearchService>(
      std::move(cell_provider), std::move(active_frame_provider), std::move(total_frames_provider),
      std::move(on_phase_updated), alive_);

  syncPhaseSearchToWindow();
  syncDistributionHUDToWindow();
  safeInvokeOnWindow([this] {
    window_.set_structure_3d_in_cell(in_cell_mode_);
    window_.set_structure_3d_isometric(camera_.isOrthographic());
    window_.set_structure_3d_depth_cueing(depth_cueing_);
    window_.set_structure_3d_ssao_enabled(ssao_enabled_);
  });

  const bool is_gpu = render_pipeline_->isHardwareAccelerated();
  render_pipeline_->setTelemetryCallback(
      [this](double frame_ms, render3d::LodLevel lod, bool quad) {
        const std::string badge = formatPerfBadge(frame_ms, lod, quad);
        {
          const std::scoped_lock lock(mutex_);
          perf_badge_ = badge;
        }
        safeInvokeOnWindow([this, badge] {
          auto studio = window_.get_structure_3d_render_studio();
          studio.perf_badge = slint::SharedString(badge);
          window_.set_structure_3d_render_studio(studio);
        });
      });
  syncRenderStudioToWindow(false, "Ready");
  const std::string device_name = render_pipeline_->deviceName();
  const std::string backend_name = render_pipeline_->backendName();
  std::cerr << "[Render3D] Backend: " << backend_name << " | Device: " << device_name << " ("
            << (is_gpu ? "GPU" : "CPU") << ")\n";
  window_.set_structure_3d_gpu_accelerated(is_gpu);
  window_.set_structure_3d_backend_label(
      slint::SharedString(std::format("{}: {}", is_gpu ? "GPU" : "CPU", device_name)));

#ifdef CORRELATION_USE_VULKAN
  if (is_gpu && phase_service_ != nullptr) {
    phase_service_->setGpuDescriptorEvaluator(createVulkanGpuDescriptorEvaluator());
  }
#endif
}

Structure3DController::~Structure3DController() {
  if (alive_ != nullptr) {
    alive_->store(false);
  }
  if (studio_worker_.joinable()) {
    studio_worker_.join();
  }
  phase_service_.reset();
  render_pipeline_.reset();
}

void Structure3DController::requestRender(bool immediate) {
  if (render_pipeline_ == nullptr) {
    return;
  }
  const std::scoped_lock lock(mutex_);
  if (scene_ == nullptr) {
    published_scene_.reset();
    scene_dirty_ = false;
  } else if (scene_dirty_ || published_scene_ == nullptr) {
    if (supercell_dims_[0] > 1 || supercell_dims_[1] > 1 || supercell_dims_[2] > 1) {
      published_scene_ =
          scene_->buildVisualSupercell(supercell_dims_[0], supercell_dims_[1], supercell_dims_[2]);
    } else {
      published_scene_ = std::make_shared<render3d::Scene3D>(*scene_);
    }
    scene_dirty_ = false;
  }
  const auto resolve_viewport_bg = [](int mode) noexcept -> render3d::RgbaColor {
    if (mode == 1) {
      return {.r = 255, .g = 255, .b = 255, .a = 255};
    }
    if (mode == 2) {
      return {.r = 236, .g = 239, .b = 244, .a = 255};
    }
    return {.r = 25, .g = 25, .b = 31, .a = 255};
  };
  const bool gpu_halos = false;
  const RenderPipelineSnapshot snapshot{
      .camera = camera_,
      .scene = published_scene_,
      .is_active = is_active_,
      .render_bonds = render_bonds_,
      .render_wireframe = render_wireframe_,
      .depth_cueing = depth_cueing_,
      .ssao_enabled = ssao_enabled_,
      .is_interacting = std::exchange(is_interacting_, false),
      .quad_view_enabled = quad_view_enabled_,
      .background_color = resolve_viewport_bg(viewport_bg_mode_),
      .lighting_preset = static_cast<render3d::LightingPreset>(std::clamp(lighting_preset_, 0, 2)),
      .gpu_halos_enabled = gpu_halos,
      .phase_descriptor = phaseDescriptor(),
      .phase_min_threshold = phaseMinThreshold(),
      .phase_max_threshold = phaseMaxThreshold(),
      .phase_halo_ratio = phaseHaloRadiusRatio(),
      .phase_halo_intensity = phaseHaloIntensity(),
      .phase_halo_color = {1.0F, 0.84F, 0.0F, 1.0F},
      .phase_dim_non_matching = isPhaseDimNonMatching(),
      .phase_hide_non_matching = isPhaseHideNonMatching(),
  };
  render_pipeline_->updateSnapshot(snapshot, immediate);
}

void Structure3DController::handleViewportResized(float width, float height) {
  if (width < 10.0F || height < 10.0F) {
    return;
  }
  const auto new_width = static_cast<std::uint32_t>(std::round(width));
  const auto new_height = static_cast<std::uint32_t>(std::round(height));

  {
    const std::scoped_lock lock(mutex_);
    if (viewport_dims_.width == new_width && viewport_dims_.height == new_height) {
      return;
    }
    viewport_dims_ = {.width = new_width, .height = new_height};
    camera_.setViewport(static_cast<float>(new_width), static_cast<float>(new_height));
  }
  if (render_pipeline_ != nullptr) {
    render_pipeline_->resize(viewport_dims_);
  }
  syncCameraHudToWindow();
  requestRender();
}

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
  safeInvokeOnWindow([this] { window_.set_structure_3d_camera_animating(true); });
}

void Structure3DController::cancelCameraAnimationLocked() {
  if (!camera_anim_.active) {
    return;
  }
  camera_anim_.active = false;
  safeInvokeOnWindow([this] { window_.set_structure_3d_camera_animating(false); });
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
    safeInvokeOnWindow([this] { window_.set_structure_3d_camera_animating(false); });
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

void Structure3DController::handleToggleDepthCueing(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    depth_cueing_ = enabled;
  }
  safeInvokeOnWindow([this, enabled] { window_.set_structure_3d_depth_cueing(enabled); });
  requestRender();
}

void Structure3DController::handleToggleSsao(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    ssao_enabled_ = enabled;
  }
  safeInvokeOnWindow([this, enabled] { window_.set_structure_3d_ssao_enabled(enabled); });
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
    window_.set_structure_3d_supercell_x(clamped[0]);
    window_.set_structure_3d_supercell_y(clamped[1]);
    window_.set_structure_3d_supercell_z(clamped[2]);
  });
  requestRender();
}

void Structure3DController::handleResetVisualSupercell() { handleSetVisualSupercell(1, 1, 1); }

bool Structure3DController::exportTrajectoryAnimation(const std::string &filepath, bool as_gif,
                                                      int fps, int bg_mode,
                                                      std::size_t *out_frames) {
  if (filepath.empty()) {
    return false;
  }
  std::shared_ptr<const core::Trajectory> traj;
  render3d::Camera3D cam_copy;
  render3d::ViewportDimensions dims{};
  bool bonds = true;
  bool wire = true;
  bool in_cell = true;
  bool depth_cue = true;
  bool ssao = true;
  double cutoff_scale = 1.15;
  std::array<int, 3> super_dims{1, 1, 1};
  std::unordered_set<std::string> hidden_copy;
  SlabClipConfig clip_copy{};
  {
    const std::scoped_lock lock(mutex_);
    traj = current_trajectory_;
    cam_copy = camera_;
    dims = viewport_dims_;
    bonds = render_bonds_;
    wire = render_wireframe_;
    in_cell = in_cell_mode_;
    depth_cue = depth_cueing_;
    ssao = ssao_enabled_;
    cutoff_scale = bond_cutoff_scale_;
    super_dims = supercell_dims_;
    hidden_copy = hidden_elements_;
    clip_copy = slab_clip_;
  }
  if (!traj || traj->getFrameCount() == 0) {
    return false;
  }

  dims.width = std::clamp(dims.width, 320U, 1280U);
  dims.height = std::clamp(dims.height, 240U, 960U);
  cam_copy.setViewport(static_cast<float>(dims.width), static_cast<float>(dims.height));

  auto temp_engine =
      render3d::RenderEngineFactory::createEngine(render3d::BackendPreference::Auto, dims);
  if (temp_engine == nullptr) {
    return false;
  }

  render3d::RgbaColor bg_color{.r = 25, .g = 25, .b = 31, .a = 255};
  if (bg_mode == 1) {
    bg_color = render3d::RgbaColor{.r = 255, .g = 255, .b = 255, .a = 255};
  } else if (bg_mode == 2 && !as_gif) {
    bg_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
  }
  temp_engine->setFeatureVisibility(bonds, wire);
  temp_engine->setRenderStyle(render3d::RenderStyleConfig{
      .depth_cueing = depth_cue,
      .ssao_enabled = ssao,
      .background_color = bg_color,
  });
  temp_engine->setCamera(cam_copy);

  const std::size_t total = traj->getFrameCount();
  std::size_t start_frame = 0;
  std::size_t end_frame = total > 0 ? total - 1 : 0;
  {
    const std::scoped_lock lock(mutex_);
    if (loop_start_frame_ > 0 && std::cmp_less(loop_start_frame_, total)) {
      start_frame = static_cast<std::size_t>(loop_start_frame_);
    }
    if (loop_end_frame_ >= 0 && std::cmp_less(loop_end_frame_, total)) {
      end_frame = std::max(start_frame, static_cast<std::size_t>(loop_end_frame_));
    }
  }
  const std::size_t frame_span = (end_frame >= start_frame) ? (end_frame - start_frame + 1) : 0;
  std::vector<std::vector<std::uint8_t>> rendered_frames;
  rendered_frames.reserve(frame_span);

  const analysis::BondCutoffMatrix *bond_cutoffs = nullptr;
  float export_bond_radius = 0.12F;
  {
    const std::scoped_lock lock(mutex_);
    bond_cutoffs = activeBondCutoffsLocked();
    export_bond_radius = bond_radius_;
  }

  for (std::size_t frame_idx = start_frame; frame_idx <= end_frame; ++frame_idx) {
    const auto &cell = traj->getFrame(frame_idx);
    const auto frame_scene =
        render3d::Scene3D::fromCell(cell, cutoff_scale, bonds, in_cell, bond_cutoffs);
    frame_scene->setBondRadius(export_bond_radius);
    if (phase_service_ != nullptr && phase_service_->isEnabled()) {
      static_cast<void>(phase_service_->getOrComputeDescriptors(frame_idx));
      phase_service_->applyVisualsToScene(*frame_scene, frame_idx);
    }
    applyExportSceneFilters(*frame_scene, cell, hidden_copy, clip_copy);
    const auto render_scene =
        (super_dims[0] > 1 || super_dims[1] > 1 || super_dims[2] > 1)
            ? frame_scene->buildVisualSupercell(super_dims[0], super_dims[1], super_dims[2])
            : frame_scene;
    temp_engine->setScene(render_scene);
    const auto span = temp_engine->renderFrame();
    if (span.empty()) {
      return false;
    }
    rendered_frames.emplace_back(span.begin(), span.end());
  }

  const auto delay_cs = static_cast<std::uint16_t>(std::clamp(100 / std::max(fps, 1), 2, 100));
  const bool exported = as_gif ? TrajectoryExportManager::exportAnimatedGif(
                                     filepath, rendered_frames, dims.width, dims.height, delay_cs)
                               : TrajectoryExportManager::exportPngSequenceZip(
                                     filepath, rendered_frames, dims.width, dims.height);
  if (exported && out_frames != nullptr) {
    *out_frames = rendered_frames.size();
  }
  return exported;
}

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

bool Structure3DController::exportSnapshotPng(const std::string &filepath, int scale_idx,
                                              int bg_mode, std::uint32_t *out_width,
                                              std::uint32_t *out_height) {
  if (filepath.empty()) {
    return false;
  }
  constexpr std::array<std::uint32_t, 3> K_SCALES{1U, 2U, 4U};
  const std::uint32_t scale = K_SCALES.at(static_cast<std::size_t>(std::clamp(scale_idx, 0, 2)));
  render3d::ViewportDimensions snap_dims{};
  RenderPipelineSnapshot snapshot{};
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      return false;
    }
    if (scene_dirty_ || published_scene_ == nullptr) {
      if (supercell_dims_[0] > 1 || supercell_dims_[1] > 1 || supercell_dims_[2] > 1) {
        published_scene_ = scene_->buildVisualSupercell(supercell_dims_[0], supercell_dims_[1],
                                                        supercell_dims_[2]);
      } else {
        published_scene_ = std::make_shared<render3d::Scene3D>(*scene_);
      }
      scene_dirty_ = false;
    }
    constexpr std::uint32_t K_MAX_SNAP_DIM = 4096U;
    snap_dims.width = std::clamp(viewport_dims_.width * scale, 320U, K_MAX_SNAP_DIM);
    snap_dims.height = std::clamp(viewport_dims_.height * scale, 240U, K_MAX_SNAP_DIM);
    snapshot = RenderPipelineSnapshot{
        .camera = camera_,
        .scene = published_scene_,
        .is_active = true,
        .render_bonds = render_bonds_,
        .render_wireframe = render_wireframe_,
        .depth_cueing = depth_cueing_,
        .ssao_enabled = ssao_enabled_,
        .is_interacting = false,
    };
  }

  render3d::RgbaColor bg_color{.r = 25, .g = 25, .b = 31, .a = 255};
  if (bg_mode == 1) {
    bg_color = render3d::RgbaColor{.r = 255, .g = 255, .b = 255, .a = 255};
  } else if (bg_mode == 2) {
    bg_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
  }

  const auto rgba =
      Structure3DRenderPipeline::renderSnapshotOffscreen(snapshot, snap_dims, bg_color);
  if (rgba.empty()) {
    return false;
  }

  std::size_t png_len = 0;
  void *png_mem =
      tdefl_write_image_to_png_file_in_memory(rgba.data(), static_cast<int>(snap_dims.width),
                                              static_cast<int>(snap_dims.height), 4, &png_len);
  if (png_mem == nullptr || png_len == 0) {
    return false;
  }

  std::ofstream out(filepath, std::ios::binary);
  if (!out.is_open()) {
    mz_free(png_mem);
    return false;
  }
  out.write(reinterpret_cast<const char *>(png_mem), static_cast<std::streamsize>(png_len));
  mz_free(png_mem);
  if (!out.good()) {
    return false;
  }
  if (out_width != nullptr) {
    *out_width = snap_dims.width;
  }
  if (out_height != nullptr) {
    *out_height = snap_dims.height;
  }
  return true;
}

void Structure3DController::handleToggleBonds(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    render_bonds_ = enabled;
    if (render_bonds_ && scene_ != nullptr) {
      scene_->recomputeBonds(bond_cutoff_scale_, in_cell_mode_, activeBondCutoffsLocked());
      scene_dirty_ = true;
    }
  }
  safeInvokeOnWindow([this, enabled] { window_.set_structure_3d_bonds_enabled(enabled); });
  requestRender();
}

void Structure3DController::handleToggleWireframe(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    render_wireframe_ = enabled;
  }
  safeInvokeOnWindow([this, enabled] { window_.set_structure_3d_wireframe_enabled(enabled); });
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
  safeInvokeOnWindow([this, enabled] { window_.set_structure_3d_in_cell(enabled); });
  requestRender();
}

void Structure3DController::handleToggleProjection(bool isometric) {
  {
    const std::scoped_lock lock(mutex_);
    camera_.setProjectionMode(isometric ? render3d::ProjectionMode::Orthographic
                                        : render3d::ProjectionMode::Perspective);
  }
  safeInvokeOnWindow([this, isometric] { window_.set_structure_3d_isometric(isometric); });
  requestRender();
}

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
  safeInvokeOnWindow(
      [this, actual_frame] { window_.set_structure_3d_current_frame(actual_frame); });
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
  const bool is_playing =
      (std::this_thread::get_id() == main_thread_id_) && window_.get_structure_3d_is_playing();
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
  safeInvokeOnWindow([this, current_idx] { window_.set_structure_3d_current_frame(current_idx); });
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
    window_.set_structure_3d_current_frame(0);
    window_.set_structure_3d_total_frames(1);
    window_.set_structure_3d_radial_brush_text("");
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
    window_.set_structure_3d_current_frame(0);
    window_.set_structure_3d_total_frames(static_cast<int>(total_frames));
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
    window_.set_structure_3d_overlays(SceneOverlaysState{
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

void Structure3DController::syncRenderStudioToWindow(bool busy, const std::string &status_text) {
  bool quad = false;
  std::size_t kf_count = 0U;
  std::string badge;
  {
    const std::scoped_lock lock(mutex_);
    quad = quad_view_enabled_;
    kf_count = camera_timeline_.keyframeCount();
    badge = perf_badge_;
  }
  const bool has_ffmpeg = render3d::VideoExporter::isFfmpegAvailable();
  safeInvokeOnWindow([this, busy, status_text, quad, kf_count, badge, has_ffmpeg] {
    auto studio = window_.get_structure_3d_render_studio();
    studio.busy = busy;
    studio.status_text = slint::SharedString(status_text);
    studio.perf_badge = slint::SharedString(badge);
    studio.quad_view_enabled = quad;
    studio.keyframe_count = static_cast<int>(kf_count);
    studio.ffmpeg_available = has_ffmpeg;
    window_.set_structure_3d_render_studio(studio);
  });
}

void Structure3DController::handleToggleQuadView(bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    quad_view_enabled_ = enabled;
  }
  syncRenderStudioToWindow(studio_busy_.load(), enabled ? "Quad 2×2 active" : "Single view");
  requestRender();
}

void Structure3DController::handleRayTracePreview(int spp, int ao_samples, float ao_strength,
                                                  float roughness, float dof_aperture) {
  if (studio_busy_.exchange(true)) {
    return;
  }
  std::shared_ptr<render3d::Scene3D> scene_snap;
  render3d::Camera3D cam_snap;
  render3d::ViewportDimensions dims{};
  bool bonds = true;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      studio_busy_.store(false);
      return;
    }
    scene_snap = std::make_shared<render3d::Scene3D>(*scene_);
    cam_snap = camera_;
    dims = viewport_dims_;
    bonds = render_bonds_;
  }
  syncRenderStudioToWindow(true, "Ray tracing preview...");
  if (studio_worker_.joinable()) {
    studio_worker_.join();
  }
  studio_worker_ = std::jthread([this, scene_snap = std::move(scene_snap), cam_snap, dims, bonds,
                                 spp, ao_samples, ao_strength, roughness, dof_aperture] {
    render3d::PublicationRenderParams params{};
    params.samples_per_pixel = static_cast<std::uint32_t>(std::clamp(spp, 1, 32));
    params.ao_samples = static_cast<std::uint32_t>(std::clamp(ao_samples, 1, 32));
    params.ao_strength = std::clamp(ao_strength, 0.0F, 1.0F);
    params.roughness = std::clamp(roughness, 0.05F, 1.0F);
    params.dof_aperture = std::clamp(dof_aperture, 0.0F, 2.0F);
    params.render_bonds = bonds;
    const auto result = render3d::PublicationRayTracer::render(*scene_snap, cam_snap, dims.width,
                                                               dims.height, params);
    if (!result.rgba_pixels.empty()) {
      const auto *rgba_ptr =
          reinterpret_cast<const slint::Rgba8Pixel *>(result.rgba_pixels.data());
      const slint::SharedPixelBuffer<slint::Rgba8Pixel> buf(result.width, result.height, rgba_ptr);
      slint::Image img(buf);
      safeInvokeOnWindow(
          [this, img = std::move(img)] mutable { window_.set_structure_3d_image(img); });
    }
    studio_busy_.store(false);
    syncRenderStudioToWindow(false, "Ray-trace preview ready");
  });
}

void Structure3DController::handleRayTraceExportPng(const std::string &filepath, int scale,
                                                    int spp, int ao_samples, float ao_strength,
                                                    float roughness, float dof_aperture) {
  if (filepath.empty() || studio_busy_.exchange(true)) {
    return;
  }
  std::shared_ptr<render3d::Scene3D> scene_snap;
  render3d::Camera3D cam_snap;
  render3d::ViewportDimensions dims{};
  bool bonds = true;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      studio_busy_.store(false);
      return;
    }
    scene_snap = std::make_shared<render3d::Scene3D>(*scene_);
    cam_snap = camera_;
    const auto clamped_scale = static_cast<std::uint32_t>(std::clamp(scale, 1, 4));
    dims.width = std::clamp(viewport_dims_.width * clamped_scale, 320U, 4096U);
    dims.height = std::clamp(viewport_dims_.height * clamped_scale, 240U, 4096U);
    cam_snap.setViewport(static_cast<float>(dims.width), static_cast<float>(dims.height));
    bonds = render_bonds_;
  }
  syncRenderStudioToWindow(true, "Rendering publication PNG...");
  if (studio_worker_.joinable()) {
    studio_worker_.join();
  }
  studio_worker_ = std::jthread([this, filepath, scene_snap = std::move(scene_snap), cam_snap, dims,
                                 bonds, spp, ao_samples, ao_strength, roughness, dof_aperture] {
    render3d::PublicationRenderParams params{};
    params.samples_per_pixel = static_cast<std::uint32_t>(std::clamp(spp, 1, 64));
    params.ao_samples = static_cast<std::uint32_t>(std::clamp(ao_samples, 1, 64));
    params.ao_strength = std::clamp(ao_strength, 0.0F, 1.0F);
    params.roughness = std::clamp(roughness, 0.05F, 1.0F);
    params.dof_aperture = std::clamp(dof_aperture, 0.0F, 2.0F);
    params.render_bonds = bonds;
    const auto result = render3d::PublicationRayTracer::render(*scene_snap, cam_snap, dims.width,
                                                               dims.height, params);
    bool wrote_ok = false;
    if (!result.rgba_pixels.empty()) {
      std::size_t png_len = 0U;
      void *png_mem = tdefl_write_image_to_png_file_in_memory(
          result.rgba_pixels.data(), static_cast<int>(result.width),
          static_cast<int>(result.height), 4, &png_len);
      if (png_mem != nullptr && png_len > 0U) {
        std::ofstream out(filepath, std::ios::binary);
        if (out.is_open()) {
          out.write(reinterpret_cast<const char *>(png_mem), static_cast<std::streamsize>(png_len));
          wrote_ok = out.good();
        }
        mz_free(png_mem);
      }
    }
    studio_busy_.store(false);
    syncRenderStudioToWindow(false, wrote_ok ? "Saved publication PNG" : "PNG export failed");
  });
}

void Structure3DController::handleAddCameraKeyframe() {
  {
    const std::scoped_lock lock(mutex_);
    const double next_t =
        (camera_timeline_.keyframeCount() == 0U) ? 0.0 : (camera_timeline_.durationSec() + 1.5);
    const auto tgt = camera_.target();
    camera_timeline_.addKeyframe(render3d::CameraKeyframe{
        .time_sec = next_t,
        .target = {tgt.x(), tgt.y(), tgt.z()},
        .distance = camera_.distance(),
        .azimuth_deg = camera_.azimuth(),
        .elevation_deg = camera_.elevation(),
        .fov_deg = camera_.fov(),
        .orthographic = camera_.isOrthographic(),
    });
  }
  syncRenderStudioToWindow(studio_busy_.load(), "Keyframe added");
}

void Structure3DController::handleMakeOrbitTimeline(float duration_sec) {
  {
    const std::scoped_lock lock(mutex_);
    const auto tgt = camera_.target();
    camera_timeline_ = render3d::CameraTimeline::makeOrbit(
        {tgt.x(), tgt.y(), tgt.z()}, camera_.distance(), camera_.elevation(),
        std::clamp(static_cast<double>(duration_sec), 1.0, 30.0), 1.0F);
  }
  syncRenderStudioToWindow(studio_busy_.load(), "360° orbit timeline created");
}

void Structure3DController::handleClearCameraTimeline() {
  {
    const std::scoped_lock lock(mutex_);
    camera_timeline_.clear();
  }
  syncRenderStudioToWindow(studio_busy_.load(), "Timeline cleared");
}

void Structure3DController::handleExportVideo(const std::string &filepath, int codec, int fps,
                                              float duration_sec) {
  if (filepath.empty() || studio_busy_.exchange(true)) {
    return;
  }
  std::shared_ptr<render3d::Scene3D> scene_snap;
  render3d::CameraTimeline timeline_snap;
  render3d::ViewportDimensions dims{};
  RenderPipelineSnapshot base_snap{};
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      studio_busy_.store(false);
      return;
    }
    scene_snap = std::make_shared<render3d::Scene3D>(*scene_);
    dims = viewport_dims_;
    if (camera_timeline_.keyframeCount() >= 2U) {
      timeline_snap = camera_timeline_;
    } else {
      const auto tgt = camera_.target();
      timeline_snap = render3d::CameraTimeline::makeOrbit(
          {tgt.x(), tgt.y(), tgt.z()}, camera_.distance(), camera_.elevation(),
          std::clamp(static_cast<double>(duration_sec), 1.0, 30.0), 1.0F);
    }
    base_snap.scene = std::move(scene_snap);
    base_snap.is_active = true;
    base_snap.render_bonds = render_bonds_;
    base_snap.render_wireframe = render_wireframe_;
    base_snap.depth_cueing = depth_cueing_;
    base_snap.ssao_enabled = ssao_enabled_;
    base_snap.lighting_preset = static_cast<render3d::LightingPreset>(std::clamp(lighting_preset_, 0, 2));
  }
  syncRenderStudioToWindow(true, "Exporting video...");
  if (studio_worker_.joinable()) {
    studio_worker_.join();
  }
  studio_worker_ = std::jthread(
      [this, filepath, codec, fps, timeline_snap, dims, base_snap = std::move(base_snap)] mutable {
        const auto safe_fps = static_cast<std::uint32_t>(std::clamp(fps, 10, 60));
        const double dur = std::max(timeline_snap.durationSec(), 1.0);
        const auto total_frames =
            std::max<std::size_t>(2U, static_cast<std::size_t>(std::round(dur * safe_fps)));
        render3d::VideoExportOptions opts{};
        opts.width = dims.width;
        opts.height = dims.height;
        opts.fps = safe_fps;
        opts.codec = static_cast<render3d::VideoCodec>(std::clamp(codec, 0, 2));

        std::vector<std::uint8_t> frame_buf;
        const auto res = render3d::VideoExporter::exportAnimation(
            filepath, total_frames,
            [&](std::size_t frame_idx) -> std::span<const std::uint8_t> {
              const double t_sec =
                  dur * static_cast<double>(frame_idx) / static_cast<double>(total_frames - 1U);
              base_snap.camera = timeline_snap.evaluate(t_sec, static_cast<float>(dims.width),
                                                        static_cast<float>(dims.height));
              frame_buf = Structure3DRenderPipeline::renderSnapshotOffscreen(
                  base_snap, dims, render3d::RgbaColor{.r = 25, .g = 25, .b = 31, .a = 255});
              return frame_buf;
            },
            opts);
        studio_busy_.store(false);
        syncRenderStudioToWindow(
            false, res.has_value()
                       ? std::format("Exported {} frames", res->frames_written)
                       : ("Video failed: " + res.error()));
      });
}

bool Structure3DController::exportMesh3D(const std::string &filepath, int format) {
  if (filepath.empty()) {
    return false;
  }
  std::vector<render3d::MeshInstance> meshes_copy;
  std::vector<render3d::ArrowInstance> arrows_copy;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      return false;
    }
    meshes_copy = scene_->meshes();
    arrows_copy = scene_->arrows();
  }
  std::expected<void, std::string> res;
  if (!meshes_copy.empty()) {
    const auto &mesh = meshes_copy.front();
    if (format == 1) {
      res = writers::MeshExporter::writeObjMesh(filepath, mesh);
    } else if (format == 2) {
      res = writers::MeshExporter::writeGltfMesh(filepath, mesh);
    } else {
      res = writers::MeshExporter::writeVtkMesh(filepath, mesh);
    }
  } else if (format == 0 && !arrows_copy.empty()) {
    res = writers::MeshExporter::writeVtkLines(filepath, arrows_copy);
  } else {
    safeInvokeOnWindow([this] {
      window_.set_analysis_status_text("No 3D surface mesh or DXA lines to export.");
    });
    return false;
  }
  const std::string msg =
      res.has_value() ? ("Exported 3D geometry to " + filepath) : ("Mesh export failed: " + res.error());
  safeInvokeOnWindow(
      [this, msg] { window_.set_analysis_status_text(slint::SharedString(msg)); });
  return res.has_value();
}

void Structure3DController::set3DModeActive(bool active) {
  {
    const std::scoped_lock lock(mutex_);
    if (is_active_ == active) {
      return;
    }
    is_active_ = active;
  }
  if (render_pipeline_ != nullptr) {
    render_pipeline_->setActive(active);
  }
  requestRender();
}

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
  safeInvokeOnWindow([this, clamped] { window_.set_structure_3d_bond_radius(clamped); });
  requestRender(true);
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

float Structure3DController::atomScale() const noexcept {
  return phase_service_ ? phase_service_->atomScale() : 0.35F;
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
    window_.set_structure_3d_phase_enabled(settings.enabled);
    window_.set_structure_3d_phase_computing(prebake.is_computing);
    window_.set_structure_3d_phase_prebake_progress(prebake.progress);
    window_.set_structure_3d_phase_cached_frames(static_cast<int>(prebake.cached_frames));
    window_.set_structure_3d_phase_preset(static_cast<int>(settings.preset));
    window_.set_structure_3d_phase_descriptor(static_cast<int>(settings.descriptor));
    window_.set_structure_3d_phase_colormap(static_cast<int>(settings.colormap));
    window_.set_structure_3d_phase_min_threshold(settings.min_threshold);
    window_.set_structure_3d_phase_max_threshold(settings.max_threshold);
    window_.set_structure_3d_phase_domain_min(hist.min_val);
    window_.set_structure_3d_phase_domain_max(hist.max_val);
    window_.set_structure_3d_phase_halo_intensity(settings.halo_intensity);
    window_.set_structure_3d_phase_halo_radius_ratio(settings.halo_radius_ratio);
    window_.set_structure_3d_atom_scale(settings.atom_scale);
    window_.set_structure_3d_phase_dim_non_matching(settings.dim_non_matching);
    window_.set_structure_3d_phase_hide_non_matching(settings.hide_non_matching);
    window_.set_structure_3d_phase_matching_atoms(static_cast<int>(
        settings.is_2d_mode ? heatmap.matching_atom_count : hist.matching_atom_count));
    window_.set_structure_3d_phase_total_atoms(
        static_cast<int>(settings.is_2d_mode ? heatmap.total_atom_count : hist.total_atom_count));
    window_.set_structure_3d_phase_descriptor_name(
        slint::SharedString(descriptorToString(settings.descriptor)));
    window_.set_structure_3d_phase_colorbar_image(colorbar_img);
    window_.set_structure_3d_phase_histogram_counts(counts_model);

    window_.set_structure_3d_phase_is_2d_mode(settings.is_2d_mode);
    window_.set_structure_3d_phase_descriptor_y(static_cast<int>(settings.descriptor_y));
    window_.set_structure_3d_phase_min_threshold_y(settings.min_threshold_y);
    window_.set_structure_3d_phase_max_threshold_y(settings.max_threshold_y);
    window_.set_structure_3d_phase_domain_min_y(heatmap.min_y);
    window_.set_structure_3d_phase_domain_max_y(heatmap.max_y);
    window_.set_structure_3d_phase_descriptor_name_y(
        slint::SharedString(descriptorToString(settings.descriptor_y)));
    window_.set_structure_3d_phase_heatmap_image(heatmap_img);
    window_.set_structure_3d_phase_crystal_markers(markers_model);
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
    window_.set_structure_3d_camera_hud(hud);
  });
  if (has_measurement) {
    syncMeasurementToWindow();
  }
}

void Structure3DController::handlePickAtom(float norm_x, float norm_y) {
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      picked_atom_index_.reset();
    } else {
      picked_atom_index_ = render3d::pickAtom(camera_, *scene_, norm_x, norm_y);
    }
    updateScenePhaseVisualsLocked();
  }
  syncInspectedAtomToWindow();
  requestRender(true);
}

void Structure3DController::clearPickedAtom() {
  {
    const std::scoped_lock lock(mutex_);
    if (!picked_atom_index_.has_value()) {
      return;
    }
    picked_atom_index_.reset();
    isolate_shell_mode_ = 0;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow([this] { window_.set_structure_3d_isolate_shell_mode(0); });
  syncInspectedAtomToWindow();
  requestRender(true);
}

void Structure3DController::handleSetIsolateShellMode(int mode) {
  const int clamped = std::clamp(mode, 0, 2);
  {
    const std::scoped_lock lock(mutex_);
    if (isolate_shell_mode_ == clamped) {
      return;
    }
    isolate_shell_mode_ = clamped;
    updateScenePhaseVisualsLocked();
  }
  safeInvokeOnWindow([this, clamped] { window_.set_structure_3d_isolate_shell_mode(clamped); });
  requestRender(true);
}

void Structure3DController::handleHoverAtom(float norm_x, float norm_y) {
  HoveredAtomInfo hover{};
  hover.valid = false;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ != nullptr) {
      const auto hit = render3d::pickAtom(camera_, *scene_, norm_x, norm_y);
      if (hit.has_value() && *hit < scene_->atoms().size()) {
        const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
        const core::Cell &active_cell =
            (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
                ? current_trajectory_->getFrame(active_frame)
                : current_cell_;
        const std::string sym =
            (*hit < active_cell.atoms().size()) ? active_cell.atoms()[*hit].element().symbol : "X";
        hover.valid = true;
        hover.label = slint::SharedString(std::format("{} #{}", sym, scene_->atoms()[*hit].id + 1));
        hover.norm_x = std::clamp(norm_x, 0.0F, 1.0F);
        hover.norm_y = std::clamp(norm_y, 0.0F, 1.0F);
      }
    }
  }
  safeInvokeOnWindow([this, hover] { window_.set_structure_3d_hovered_atom(hover); });
}

void Structure3DController::clearHoverAtom() {
  HoveredAtomInfo empty{};
  empty.valid = false;
  safeInvokeOnWindow([this, empty] { window_.set_structure_3d_hovered_atom(empty); });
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
    safeInvokeOnWindow([this, target_iso] { window_.set_structure_3d_isometric(target_iso); });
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
  safeInvokeOnWindow(
      [this, model = std::move(model)] { window_.set_structure_3d_camera_bookmarks(model); });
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
    window_.set_structure_3d_loop_start(sanitized_start);
    window_.set_structure_3d_loop_end(sanitized_end);
  });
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
    window_.set_structure_3d_rep_preset(clamped);
    window_.set_structure_3d_atom_scale(next_scale);
    window_.set_structure_3d_bond_radius(next_bond_radius);
    window_.set_structure_3d_bonds_enabled(next_bonds);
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
  safeInvokeOnWindow([this, clamped] { window_.set_structure_3d_color_mode(clamped); });
  requestRender(true);
}

void Structure3DController::handleSetViewportBackground(int bg_mode) {
  const int clamped = std::clamp(bg_mode, 0, 2);
  {
    const std::scoped_lock lock(mutex_);
    viewport_bg_mode_ = clamped;
  }
  safeInvokeOnWindow([this, clamped] { window_.set_structure_3d_viewport_bg(clamped); });
  requestRender(true);
}

void Structure3DController::handleSetLightingPreset(int preset_idx) {
  const int clamped = std::clamp(preset_idx, 0, 2);
  {
    const std::scoped_lock lock(mutex_);
    lighting_preset_ = clamped;
  }
  safeInvokeOnWindow([this, clamped] { window_.set_structure_3d_lighting_preset(clamped); });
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
  safeInvokeOnWindow([this, enabled] { window_.set_structure_3d_motion_trails(enabled); });
  requestRender(true);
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

void Structure3DController::handleMeasureAtom(float norm_x, float norm_y) {
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      return;
    }
    const auto picked = render3d::pickAtom(camera_, *scene_, norm_x, norm_y);
    if (!picked.has_value()) {
      return;
    }
    if (measured_atom_indices_.size() >= 4) {
      measured_atom_indices_.clear();
    }
    if (measured_atom_indices_.empty() || measured_atom_indices_.back() != *picked) {
      measured_atom_indices_.push_back(*picked);
    }
    updateScenePhaseVisualsLocked();
  }
  syncMeasurementToWindow();
  requestRender(true);
}

void Structure3DController::clearMeasurement() {
  {
    const std::scoped_lock lock(mutex_);
    if (measured_atom_indices_.empty()) {
      return;
    }
    measured_atom_indices_.clear();
    updateScenePhaseVisualsLocked();
  }
  syncMeasurementToWindow();
  requestRender(true);
}

namespace {

[[nodiscard]] float computeDihedralDeg(const math::Vector3<float> &pos0,
                                       const math::Vector3<float> &pos1,
                                       const math::Vector3<float> &pos2,
                                       const math::Vector3<float> &pos3) noexcept {
  const auto bond1 = pos1 - pos0;
  const auto bond2 = pos2 - pos1;
  const auto bond3 = pos3 - pos2;
  const float b2_len = math::norm(bond2);
  if (b2_len < 1e-6F) {
    return 0.0F;
  }
  const auto b2_unit = bond2 * (1.0F / b2_len);
  const auto norm1 = math::cross(bond1, bond2);
  const auto norm2 = math::cross(bond2, bond3);
  const auto ortho = math::cross(norm1, b2_unit);
  const float x_comp = math::dot(norm1, norm2);
  const float y_comp = math::dot(ortho, norm2);
  return std::atan2(y_comp, x_comp) * (180.0F / 3.14159265F);
}

[[nodiscard]] std::optional<std::pair<float, float>>
projectWorldToNorm(const render3d::Camera3D &camera, const math::Vector3<float> &world_pos) {
  const auto clip = camera.viewProjectionMatrix() * render3d::Vector4<float>(world_pos, 1.0F);
  if (clip.w() <= 1e-5F) {
    return std::nullopt;
  }
  const float ndc_x = clip.x() / clip.w();
  const float ndc_y = clip.y() / clip.w();
  if (ndc_x < -1.05F || ndc_x > 1.05F || ndc_y < -1.05F || ndc_y > 1.05F) {
    return std::nullopt;
  }
  return std::pair<float, float>{(ndc_x + 1.0F) * 0.5F, (1.0F - ndc_y) * 0.5F};
}

void appendProjectedLabel(const render3d::Camera3D &camera, const math::Vector3<float> &anchor,
                          const std::string &text, std::vector<MeasurementLabelItem> &out_labels) {
  if (const auto projected = projectWorldToNorm(camera, anchor); projected.has_value()) {
    out_labels.push_back(MeasurementLabelItem{
        .text = slint::SharedString(text),
        .norm_x = std::clamp(projected->first, 0.04F, 0.96F),
        .norm_y = std::clamp(projected->second, 0.06F, 0.94F),
    });
  }
}

} // namespace

void Structure3DController::applyMeasurementHighlightLocked() {
  if (scene_ == nullptr) {
    return;
  }
  if (measured_atom_indices_.empty()) {
    scene_->setGuideLines({});
    return;
  }
  auto &atoms = scene_->atoms();
  constexpr std::array<render3d::RgbaColor, 4> K_RULER_COLORS{{
      {.r = 0, .g = 229, .b = 255, .a = 235},
      {.r = 255, .g = 196, .b = 0, .a = 235},
      {.r = 255, .g = 64, .b = 129, .a = 235},
      {.r = 118, .g = 255, .b = 3, .a = 235},
  }};
  for (std::size_t slot = 0; slot < measured_atom_indices_.size() && slot < K_RULER_COLORS.size();
       ++slot) {
    const std::size_t idx = measured_atom_indices_[slot];
    if (idx < atoms.size()) {
      atoms[idx].halo_color = K_RULER_COLORS.at(slot);
      atoms[idx].halo_radius_ratio = 2.4F;
      atoms[idx].dim_factor = 1.0F;
    }
  }
  std::vector<render3d::LineSegment> guides;
  constexpr render3d::RgbaColor K_GUIDE_COLOR{.r = 0, .g = 229, .b = 255, .a = 255};
  for (std::size_t seg = 0; seg + 1 < measured_atom_indices_.size(); ++seg) {
    const std::size_t idx_a = measured_atom_indices_[seg];
    const std::size_t idx_b = measured_atom_indices_[seg + 1];
    if (idx_a < atoms.size() && idx_b < atoms.size()) {
      guides.push_back(render3d::LineSegment{
          .start = atoms[idx_a].position,
          .end = atoms[idx_b].position,
          .color = K_GUIDE_COLOR,
      });
    }
  }
  scene_->setGuideLines(std::move(guides));
}

void Structure3DController::syncMeasurementToWindow() {
  std::string label;
  std::vector<MeasurementLabelItem> projected_labels;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ != nullptr && !measured_atom_indices_.empty()) {
      const auto &atoms = scene_->atoms();
      const auto valid = [&atoms](std::size_t slot, const std::vector<std::size_t> &indices) {
        return slot < indices.size() && indices[slot] < atoms.size();
      };
      if (measured_atom_indices_.size() == 1 && valid(0, measured_atom_indices_)) {
        label = std::format("Ruler: Atom #{} — Click 2nd atom",
                            atoms[measured_atom_indices_[0]].id + 1);
      } else if (measured_atom_indices_.size() == 2 && valid(0, measured_atom_indices_) &&
                 valid(1, measured_atom_indices_)) {
        const auto &pos0 = atoms[measured_atom_indices_[0]].position;
        const auto &pos1 = atoms[measured_atom_indices_[1]].position;
        const float dist = math::norm(pos1 - pos0);
        label = std::format("d(1–2) = {:.3f} Å  •  Click 3rd for angle", dist);
        appendProjectedLabel(camera_, (pos0 + pos1) * 0.5F, std::format("{:.2f} Å", dist),
                             projected_labels);
      } else if (measured_atom_indices_.size() == 3 && valid(0, measured_atom_indices_) &&
                 valid(1, measured_atom_indices_) && valid(2, measured_atom_indices_)) {
        const auto &pos0 = atoms[measured_atom_indices_[0]].position;
        const auto &pos1 = atoms[measured_atom_indices_[1]].position;
        const auto &pos2 = atoms[measured_atom_indices_[2]].position;
        const float d12 = math::norm(pos0 - pos1);
        const float d23 = math::norm(pos2 - pos1);
        const float cos_theta = std::clamp(
            math::dot(pos0 - pos1, pos2 - pos1) / std::max(d12 * d23, 1e-6F), -1.0F, 1.0F);
        const float angle_deg = std::acos(cos_theta) * (180.0F / 3.14159265F);
        label = std::format("θ(1–2–3) = {:.2f}°  •  d₁₂ = {:.2f} Å  •  Click 4th for dihedral",
                            angle_deg, d12);
        appendProjectedLabel(camera_, (pos0 + pos1) * 0.5F, std::format("{:.2f} Å", d12),
                             projected_labels);
        appendProjectedLabel(camera_, (pos1 + pos2) * 0.5F, std::format("{:.2f} Å", d23),
                             projected_labels);
        appendProjectedLabel(camera_, pos1, std::format("{:.1f}°", angle_deg), projected_labels);
      } else if (measured_atom_indices_.size() >= 4 && valid(0, measured_atom_indices_) &&
                 valid(1, measured_atom_indices_) && valid(2, measured_atom_indices_) &&
                 valid(3, measured_atom_indices_)) {
        const auto &pos0 = atoms[measured_atom_indices_[0]].position;
        const auto &pos1 = atoms[measured_atom_indices_[1]].position;
        const auto &pos2 = atoms[measured_atom_indices_[2]].position;
        const auto &pos3 = atoms[measured_atom_indices_[3]].position;
        const float dihedral_deg = computeDihedralDeg(pos0, pos1, pos2, pos3);
        const float d23 = math::norm(pos2 - pos1);
        label = std::format("φ(1–2–3–4) = {:.2f}°  •  d₂₃ = {:.2f} Å", dihedral_deg, d23);
        appendProjectedLabel(camera_, (pos1 + pos2) * 0.5F, std::format("φ {:.1f}°", dihedral_deg),
                             projected_labels);
      }
    }
  }
  auto labels_model = std::make_shared<slint::VectorModel<MeasurementLabelItem>>(projected_labels);
  safeInvokeOnWindow([this, label = std::move(label), labels_model = std::move(labels_model)] {
    window_.set_structure_3d_measurement_text(slint::SharedString(label));
    window_.set_structure_3d_measurement_labels(labels_model);
  });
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
    window_.set_structure_3d_slab_clip(ui_state);
  });
  requestRender(true);
}

void Structure3DController::resetSlabClip() { setSlabClipConfig(SlabClipConfig{}); }

void Structure3DController::setRadialBrushDistance(std::optional<double> r_angstrom) {
  std::string brush_label;
  bool changed = false;
  {
    const std::scoped_lock lock(mutex_);
    if (radial_brush_r_.has_value() != r_angstrom.has_value() ||
        (r_angstrom.has_value() && std::abs(*radial_brush_r_ - *r_angstrom) > 0.02)) {
      radial_brush_r_ = r_angstrom;
      changed = true;
      if (scene_ != nullptr) {
        if (phase_service_ != nullptr) {
          const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
          phase_service_->applyVisualsToScene(*scene_, active_frame);
        }
        applyAtomInspectionHighlightLocked();
        std::size_t matched_atoms = 0;
        applyRadialBrushHighlightLocked(matched_atoms);
        applySlabClippingLocked();
        scene_dirty_ = true;
        if (radial_brush_r_.has_value()) {
          brush_label =
              std::format("Shell r = {:.2f} ± 0.15 Å ({} atoms)", *radial_brush_r_, matched_atoms);
        }
      }
    }
  }
  if (!changed) {
    return;
  }
  safeInvokeOnWindow([this, brush_label] {
    window_.set_structure_3d_radial_brush_text(slint::SharedString(brush_label));
  });
  requestRender(false);
}

namespace {

void markBondedShell(const std::vector<render3d::AtomInstance> &atoms, std::size_t source_idx,
                     float scale, std::vector<std::uint8_t> &shell_rank, std::uint8_t target_rank) {
  const auto &src = atoms[source_idx];
  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (shell_rank[idx] != 0) {
      continue;
    }
    const float cutoff = (src.covalent_radius + atoms[idx].covalent_radius) * scale;
    const float dist = math::norm(atoms[idx].position - src.position);
    if (dist > 0.01F && dist <= cutoff) {
      shell_rank[idx] = target_rank;
    }
  }
}

} // namespace

void Structure3DController::applyAtomInspectionHighlightLocked() {
  if (scene_ == nullptr || !picked_atom_index_.has_value()) {
    return;
  }
  auto &atoms = scene_->atoms();
  const std::size_t sel_idx = *picked_atom_index_;
  if (sel_idx >= atoms.size()) {
    return;
  }
  const auto scale = static_cast<float>(bond_cutoff_scale_);
  std::vector<std::uint8_t> shell_rank(atoms.size(), 0);
  shell_rank[sel_idx] = 1; // 1 = center, 2 = 1st shell, 3 = 2nd shell
  markBondedShell(atoms, sel_idx, scale, shell_rank, 2);

  if (isolate_shell_mode_ >= 2) {
    for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
      if (shell_rank[idx] == 2) {
        markBondedShell(atoms, idx, scale, shell_rank, 3);
      }
    }
  }

  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (shell_rank[idx] == 1) {
      atoms[idx].halo_color = {.r = 64, .g = 215, .b = 215, .a = 230};
      atoms[idx].halo_radius_ratio = 2.4F;
      atoms[idx].dim_factor = 1.0F;
    } else if (shell_rank[idx] == 2) {
      atoms[idx].halo_color = {.r = 255, .g = 196, .b = 0, .a = 200};
      atoms[idx].halo_radius_ratio = 2.0F;
      atoms[idx].dim_factor = 1.0F;
    } else if (shell_rank[idx] == 3) {
      atoms[idx].halo_color = {.r = 97, .g = 175, .b = 239, .a = 150};
      atoms[idx].halo_radius_ratio = 1.7F;
      atoms[idx].dim_factor = 1.0F;
    } else if (isolate_shell_mode_ > 0) {
      atoms[idx].dim_factor = 0.0F;
      atoms[idx].halo_color.a = 0;
    } else {
      atoms[idx].dim_factor = std::min(atoms[idx].dim_factor, 0.35F);
    }
  }
}

namespace {

void markShellAroundAtom(const std::vector<render3d::AtomInstance> &atoms, std::size_t ref_idx,
                         float r_lo_sq, float r_hi_sq, std::vector<bool> &in_shell) {
  in_shell[ref_idx] = true;
  const auto &ref_pos = atoms[ref_idx].position;
  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (idx == ref_idx) {
      continue;
    }
    const auto diff = atoms[idx].position - ref_pos;
    const float dist_sq = math::dot(diff, diff);
    if (dist_sq >= r_lo_sq && dist_sq <= r_hi_sq) {
      in_shell[idx] = true;
    }
  }
}

void markAllShellPairs(const std::vector<render3d::AtomInstance> &atoms, float r_lo_sq,
                       float r_hi_sq, std::vector<bool> &in_shell) {
  const std::size_t limit = std::min<std::size_t>(atoms.size(), 2500);
  for (std::size_t outer = 0; outer < limit; ++outer) {
    for (std::size_t inner = outer + 1; inner < limit; ++inner) {
      const auto diff = atoms[inner].position - atoms[outer].position;
      const float dist_sq = math::dot(diff, diff);
      if (dist_sq >= r_lo_sq && dist_sq <= r_hi_sq) {
        in_shell[outer] = true;
        in_shell[inner] = true;
      }
    }
  }
}

struct NeighborStats {
  int count{0};
  float sum_distance{0.0F};
};

[[nodiscard]] NeighborStats computeFirstShellStats(const std::vector<render3d::AtomInstance> &atoms,
                                                   std::size_t center_idx, float cutoff_scale) {
  NeighborStats stats{};
  const auto &center = atoms[center_idx];
  for (std::size_t other = 0; other < atoms.size(); ++other) {
    if (other == center_idx) {
      continue;
    }
    const float cutoff = (center.covalent_radius + atoms[other].covalent_radius) * cutoff_scale;
    const float dist = math::norm(atoms[other].position - center.position);
    if (dist > 0.01F && dist <= cutoff) {
      ++stats.count;
      stats.sum_distance += dist;
    }
  }
  return stats;
}

} // namespace

void Structure3DController::applyRadialBrushHighlightLocked(std::size_t &matched_atoms) {
  matched_atoms = 0;
  if (scene_ == nullptr || !radial_brush_r_.has_value()) {
    return;
  }
  auto &atoms = scene_->atoms();
  if (atoms.empty()) {
    return;
  }
  constexpr float SHELL_HALF_WIDTH = 0.15F;
  const auto target_r = static_cast<float>(*radial_brush_r_);
  const float r_lo = std::max(0.0F, target_r - SHELL_HALF_WIDTH);
  const float r_hi = target_r + SHELL_HALF_WIDTH;
  const float r_lo_sq = r_lo * r_lo;
  const float r_hi_sq = r_hi * r_hi;

  std::vector<bool> in_shell(atoms.size(), false);
  if (picked_atom_index_.has_value() && *picked_atom_index_ < atoms.size()) {
    markShellAroundAtom(atoms, *picked_atom_index_, r_lo_sq, r_hi_sq, in_shell);
  } else {
    markAllShellPairs(atoms, r_lo_sq, r_hi_sq, in_shell);
  }

  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (in_shell[idx]) {
      ++matched_atoms;
      atoms[idx].halo_color = {.r = 86, .g = 180, .b = 233, .a = 215};
      atoms[idx].halo_radius_ratio = 2.2F;
      atoms[idx].dim_factor = 1.0F;
    } else {
      atoms[idx].dim_factor = std::min(atoms[idx].dim_factor, 0.25F);
    }
  }
}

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
    window_.set_structure_3d_element_legend(model);
    window_.set_structure_3d_has_hidden_elements(has_hidden);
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

void Structure3DController::syncInspectedAtomToWindow() {
  InspectedAtomInfo info{};
  info.valid = false;
  std::size_t idx = 0;
  std::size_t active_frame = 0;
  bool should_query_phase = false;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr || !picked_atom_index_.has_value() ||
        *picked_atom_index_ >= scene_->atoms().size()) {
      safeInvokeOnWindow([this, info] { window_.set_structure_3d_inspected_atom(info); });
      return;
    }

    idx = *picked_atom_index_;
    const auto &atoms = scene_->atoms();
    const auto &atom = atoms[idx];
    active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
    const core::Cell &active_cell =
        (current_trajectory_ && active_frame < current_trajectory_->getFrameCount())
            ? current_trajectory_->getFrame(active_frame)
            : current_cell_;
    info.valid = true;
    info.atom_id = static_cast<int>(atom.id + 1);
    info.element = slint::SharedString(
        idx < active_cell.atoms().size() ? active_cell.atoms()[idx].element().symbol : "X");
    info.coords_text = slint::SharedString(std::format("{:.2f}, {:.2f}, {:.2f}", atom.position.x(),
                                                       atom.position.y(), atom.position.z()));

    const auto stats = computeFirstShellStats(atoms, idx, static_cast<float>(bond_cutoff_scale_));
    info.cn_text = slint::SharedString(std::to_string(stats.count));
    if (stats.count > 0) {
      info.avg_bond_text = slint::SharedString(
          std::format("{:.3f} Å", stats.sum_distance / static_cast<float>(stats.count)));
    }
    should_query_phase = (phase_service_ != nullptr);
  }

  // Query PhaseSearchService outside mutex_ to prevent self-deadlock with cell_provider_
  // and avoid blocking the Slint UI thread on synchronous Steinhardt calculation.
  if (should_query_phase) {
    const auto desc = phase_service_->lruCache().peek(active_frame);
    if (desc != nullptr && desc->steinhardt != nullptr) {
      if (idx < desc->steinhardt->Q6_bar.size()) {
        info.q6_text = slint::SharedString(std::format("{:.3f}", desc->steinhardt->Q6_bar[idx]));
      }
      if (idx < desc->steinhardt->Q4_bar.size()) {
        info.q4_text = slint::SharedString(std::format("{:.3f}", desc->steinhardt->Q4_bar[idx]));
      }
    } else {
      const bool playing =
          (std::this_thread::get_id() == main_thread_id_) && window_.get_structure_3d_is_playing();
      if (!playing) {
        phase_service_->requestCalculation(active_frame);
      }
    }
  }
  safeInvokeOnWindow([this, info] { window_.set_structure_3d_inspected_atom(info); });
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
  {
    const std::scoped_lock lock(mutex_);
    active_dist_metric_ = static_cast<analysis::DistributionMetric>(metric_index);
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

    window_.set_structure_3d_dist_hud_visible(visible);

    if (!store || !visible || !store->hasData(metric)) {
      window_.set_structure_3d_dist_has_data(false);
      return;
    }

    store->ensureFrame(active_frame);
    const bool in_mean = store->isFrameInMean(active_frame);

    const auto &metric_data = store->getMetricData(metric);
    const auto buf =
        render3d::MiniPlotRenderer::render(metric_data, active_frame, plot_cfg, 292, 126);

    const slint::SharedPixelBuffer<slint::Rgba8Pixel> pixel_buffer(
        buf.width, buf.height, reinterpret_cast<const slint::Rgba8Pixel *>(buf.pixels.data()));
    const slint::Image chart_img(pixel_buffer);

    window_.set_structure_3d_dist_image(chart_img);
    window_.set_structure_3d_dist_metric(static_cast<int>(metric));
    window_.set_structure_3d_dist_in_mean(in_mean);
    window_.set_structure_3d_dist_hud_visible(visible);
    window_.set_structure_3d_dist_has_data(true);

    const auto peak = render3d::MiniPlotRenderer::findPeak(
        store->getBins(metric), store->getFrameCurve(metric, active_frame));
    if (peak.valid) {
      window_.set_structure_3d_dist_peak_text(
          slint::SharedString(std::format("Peak: {:.2f} {}", peak.x, metric_data.x_unit)));
    } else {
      window_.set_structure_3d_dist_peak_text(slint::SharedString(""));
    }
  });
}

} // namespace correlation::app
