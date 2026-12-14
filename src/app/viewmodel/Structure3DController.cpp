/**
 * @file Structure3DController.cpp
 * @brief Core lifecycle, render pipeline dispatch, and viewport management for
 * Structure3DController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/Structure3DController.hpp"
#include "AppWindow.h"
#ifdef CORRELATION_USE_VULKAN
#include "render3d/vulkan/VulkanDevice.hpp"
#include "render3d/vulkan/compute/VulkanComputeService.hpp"
#endif

#include <algorithm>
#include <array>
#include <format>
#include <memory>
#include <mutex>
#include <string>
#include <string_view>
#include <vector>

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
          [this](const slint::Image &img) {
            window_.global<Structure3DState>().set_structure_3d_image(img);
          },
          alive_)) {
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
    window_.global<Structure3DState>().set_structure_3d_in_cell(in_cell_mode_);
    window_.global<Structure3DState>().set_structure_3d_isometric(camera_.isOrthographic());
    window_.global<Structure3DState>().set_structure_3d_depth_cueing(depth_cueing_);
    window_.global<Structure3DState>().set_structure_3d_ssao_enabled(ssao_enabled_);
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
          auto studio = window_.global<Structure3DState>().get_structure_3d_render_studio();
          studio.perf_badge = slint::SharedString(badge);
          window_.global<Structure3DState>().set_structure_3d_render_studio(studio);
        });
      });
  syncRenderStudioToWindow(false, "Ready");
  const std::string device_name = render_pipeline_->deviceName();
  const std::string backend_name = render_pipeline_->backendName();
  std::cerr << "[Render3D] Backend: " << backend_name << " | Device: " << device_name << " ("
            << (is_gpu ? "GPU" : "CPU") << ")\n";
  window_.global<Structure3DState>().set_structure_3d_gpu_accelerated(is_gpu);
  window_.global<Structure3DState>().set_structure_3d_backend_label(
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

} // namespace correlation::app
