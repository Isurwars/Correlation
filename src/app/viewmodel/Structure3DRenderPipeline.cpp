/**
 * @file Structure3DRenderPipeline.cpp
 * @brief Implementation of Structure3DRenderPipeline for background 3D offscreen rendering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/Structure3DRenderPipeline.hpp"
#include "render3d/MultiViewportRenderer.hpp"
#include "render3d/RenderEngineFactory.hpp"

#include <chrono>
#include <utility>

namespace correlation::app {

Structure3DRenderPipeline::Structure3DRenderPipeline(
    FrameDispatchedCallback callback, std::shared_ptr<std::atomic<bool>> alive,
    std::unique_ptr<render3d::IRenderEngine> engine)
    : callback_(std::move(callback)), alive_(std::move(alive)),
      engine_(
          engine
              ? [&engine, this] {
                  static_cast<void>(engine->initialize(viewport_dims_));
                  return std::move(engine);
                }()
              : render3d::RenderEngineFactory::createEngine(render3d::BackendPreference::Auto, viewport_dims_)) {
  render_worker_ = std::jthread([this] { renderLoop(); });
}

Structure3DRenderPipeline::~Structure3DRenderPipeline() {
  {
    const std::scoped_lock lock(mutex_);
    stop_worker_.store(true, std::memory_order_release);
  }
  cv_.notify_all();
  if (render_worker_.joinable()) {
    render_worker_.join();
  }
}

void Structure3DRenderPipeline::setTelemetryCallback(TelemetryCallback callback) {
  const std::scoped_lock lock(mutex_);
  telemetry_callback_ = std::move(callback);
}

void Structure3DRenderPipeline::initialize(const render3d::ViewportDimensions &dimensions) {
  {
    const std::scoped_lock lock(mutex_);
    viewport_dims_ = dimensions;
    reinit_pending_ = true;
    render_pending_ = true;
  }
  cv_.notify_one();
}

void Structure3DRenderPipeline::resize(const render3d::ViewportDimensions &dimensions) {
  {
    const std::scoped_lock lock(mutex_);
    viewport_dims_ = dimensions;
    render_pending_ = true;
  }
  cv_.notify_one();
}

void Structure3DRenderPipeline::updateSnapshot(const RenderPipelineSnapshot &snapshot,
                                               bool /*immediate*/) {
  {
    const std::scoped_lock lock(mutex_);
    current_snapshot_ = snapshot;
    if (snapshot.is_interacting) {
      last_interaction_time_ = std::chrono::steady_clock::now();
    }
    render_pending_ = true;
  }
  cv_.notify_one();
}

void Structure3DRenderPipeline::requestRender(bool /*immediate*/) {
  {
    const std::scoped_lock lock(mutex_);
    render_pending_ = true;
  }
  cv_.notify_one();
}

render3d::ViewportDimensions Structure3DRenderPipeline::dimensions() const noexcept {
  const std::scoped_lock lock(mutex_);
  return viewport_dims_;
}

bool Structure3DRenderPipeline::isActive() const noexcept {
  const std::scoped_lock lock(mutex_);
  return current_snapshot_.is_active;
}

void Structure3DRenderPipeline::setActive(bool active) noexcept {
  {
    const std::scoped_lock lock(mutex_);
    current_snapshot_.is_active = active;
    if (active) {
      render_pending_ = true;
    }
  }
  if (active) {
    cv_.notify_one();
  }
}

std::string Structure3DRenderPipeline::backendName() const {
  return engine_ != nullptr ? std::string(engine_->backendName()) : "None";
}

std::string Structure3DRenderPipeline::deviceName() const {
  return engine_ != nullptr ? engine_->deviceName() : "None";
}

bool Structure3DRenderPipeline::isHardwareAccelerated() const noexcept {
  return engine_ != nullptr && engine_->isHardwareAccelerated();
}

std::vector<std::uint8_t>
Structure3DRenderPipeline::renderSnapshotOffscreen(const RenderPipelineSnapshot &snapshot,
                                                   const render3d::ViewportDimensions &dims,
                                                   const render3d::RgbaColor &bg_color) {
  if (snapshot.scene == nullptr || dims.width == 0 || dims.height == 0) {
    return {};
  }
  auto temp_engine =
      render3d::RenderEngineFactory::createEngine(render3d::BackendPreference::Auto, dims);
  if (temp_engine == nullptr) {
    return {};
  }

  render3d::Camera3D snap_cam = snapshot.camera;
  snap_cam.setViewport(static_cast<float>(dims.width), static_cast<float>(dims.height));

  temp_engine->setFeatureVisibility(snapshot.render_bonds, snapshot.render_wireframe);
  temp_engine->setRenderStyle(render3d::RenderStyleConfig{
      .depth_cueing = snapshot.depth_cueing,
      .ssao_enabled = snapshot.ssao_enabled,
      .background_color = bg_color,
      .lighting_preset = snapshot.lighting_preset,
  });
  temp_engine->setCamera(snap_cam);
  temp_engine->setScene(snapshot.scene);

  const auto span = temp_engine->renderFrame();
  return {span.begin(), span.end()};
}

void Structure3DRenderPipeline::dispatchFrame(const std::uint8_t *pixel_data, std::uint32_t width,
                                              std::uint32_t height) {
  if (pixel_data == nullptr || width == 0 || height == 0 || !callback_) {
    return;
  }

  const auto *rgba_pixels = reinterpret_cast<const slint::Rgba8Pixel *>(pixel_data);
  const slint::SharedPixelBuffer<slint::Rgba8Pixel> buffer(width, height, rgba_pixels);
  slint::Image img(buffer);

  slint::invoke_from_event_loop(
      [alive = alive_, callback = callback_, img = std::move(img)] mutable {
        if (alive != nullptr && !alive->load()) {
          return;
        }
        callback(img);
      });
}

bool Structure3DRenderPipeline::waitForNextSnapshot(RenderPipelineSnapshot &out_snapshot,
                                                    render3d::ViewportDimensions &out_dims,
                                                    bool &out_need_reinit) {
  constexpr auto K_INTERACTION_SETTLE_DELAY = std::chrono::milliseconds(160);

  std::unique_lock lock(mutex_);
  cv_.wait_for(lock, std::chrono::milliseconds(40), [this] {
    return stop_worker_.load(std::memory_order_relaxed) ||
           (render_pending_ && current_snapshot_.is_active);
  });

  if (stop_worker_.load(std::memory_order_relaxed)) {
    return false;
  }

  if (!render_pending_) {
    const bool should_settle =
        current_snapshot_.is_interacting && current_snapshot_.is_active &&
        (std::chrono::steady_clock::now() - last_interaction_time_ >= K_INTERACTION_SETTLE_DELAY);
    if (!should_settle) {
      return false;
    }
    current_snapshot_.is_interacting = false;
  }

  render_pending_ = false;
  out_need_reinit = std::exchange(reinit_pending_, false);
  out_dims = viewport_dims_;
  out_snapshot = current_snapshot_;
  return true;
}

void Structure3DRenderPipeline::renderSingleFrame(const RenderPipelineSnapshot &snapshot,
                                                  const render3d::ViewportDimensions &target_dims) {
  constexpr std::size_t K_INTERACTIVE_BOND_BUDGET = 12000;
  const auto frame_start = std::chrono::steady_clock::now();
  const auto lod_policy =
      lod_controller_.evaluatePolicy(snapshot.scene->atoms().size(), snapshot.is_interacting);
  const bool hide_heavy_bonds =
      snapshot.is_interacting && snapshot.scene->bonds().size() > K_INTERACTIVE_BOND_BUDGET;
  const bool show_bonds = snapshot.render_bonds && lod_policy.render_bonds && !hide_heavy_bonds;

  if (snapshot.quad_view_enabled) {
    render3d::MultiViewportOptions mv_opts{};
    mv_opts.layout = render3d::ViewportLayout::Quad2x2;
    mv_opts.raster_options.render_bonds = show_bonds;
    mv_opts.raster_options.render_wireframe = snapshot.render_wireframe;
    mv_opts.raster_options.depth_cueing = snapshot.depth_cueing;
    mv_opts.raster_options.background_color = snapshot.background_color;
    const auto quad_img = render3d::MultiViewportRenderer::render(
        *snapshot.scene, snapshot.camera, target_dims.width, target_dims.height, mv_opts);
    if (!quad_img.rgba_pixels.empty()) {
      dispatchFrame(quad_img.rgba_pixels.data(), quad_img.width, quad_img.height);
    }
  } else {
    engine_->setFeatureVisibility(show_bonds, snapshot.render_wireframe);
    engine_->setRenderStyle(render3d::RenderStyleConfig{
        .depth_cueing = snapshot.depth_cueing,
        .ssao_enabled = snapshot.ssao_enabled && !snapshot.is_interacting,
        .background_color = snapshot.background_color,
        .lighting_preset = snapshot.lighting_preset,
    });
    engine_->setGpuHaloConfig(render3d::GpuHaloConfig{
        .enabled = snapshot.gpu_halos_enabled,
        .descriptor = snapshot.phase_descriptor,
        .min_threshold = snapshot.phase_min_threshold,
        .max_threshold = snapshot.phase_max_threshold,
        .halo_radius_ratio = snapshot.phase_halo_ratio,
        .halo_intensity = snapshot.phase_halo_intensity,
        .halo_color = snapshot.phase_halo_color,
        .dim_non_matching = snapshot.phase_dim_non_matching,
        .hide_non_matching = snapshot.phase_hide_non_matching,
    });
    engine_->setCamera(snapshot.camera);
    engine_->setScene(snapshot.scene);

    const auto pixel_span = engine_->renderFrame();
    if (!pixel_span.empty()) {
      const auto dims = engine_->dimensions();
      dispatchFrame(pixel_span.data(), dims.width, dims.height);
    }
  }

  const auto now = std::chrono::steady_clock::now();
  const double frame_ms = std::chrono::duration<double, std::milli>(now - frame_start).count();
  TelemetryCallback tel_cb;
  {
    const std::scoped_lock lock(mutex_);
    if (telemetry_callback_ && (now - last_telemetry_time_ >= std::chrono::milliseconds(250))) {
      last_telemetry_time_ = now;
      tel_cb = telemetry_callback_;
    }
  }
  if (tel_cb) {
    tel_cb(frame_ms, lod_policy.level, snapshot.quad_view_enabled);
  }
}

void Structure3DRenderPipeline::renderLoop() {
  while (!stop_worker_.load(std::memory_order_relaxed)) {
    RenderPipelineSnapshot snapshot;
    render3d::ViewportDimensions target_dims{};
    bool need_reinit = false;

    if (!waitForNextSnapshot(snapshot, target_dims, need_reinit)) {
      continue;
    }

    if (!snapshot.is_active || snapshot.scene == nullptr || engine_ == nullptr) {
      continue;
    }

    if (need_reinit) {
      static_cast<void>(engine_->initialize(target_dims));
    } else {
      const auto current_dims = engine_->dimensions();
      if (current_dims.width != target_dims.width || current_dims.height != target_dims.height) {
        engine_->resize(target_dims);
      }
    }

    renderSingleFrame(snapshot, target_dims);
  }
}

} // namespace correlation::app
