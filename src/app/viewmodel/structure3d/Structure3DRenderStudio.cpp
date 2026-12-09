/**
 * @file Structure3DRenderStudio.cpp
 * @brief Publication ray tracing, quad-view toggle, camera timeline keyframes, and video export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "render3d/PublicationRayTracer.hpp"
#include "render3d/RenderEngineFactory.hpp"
#include "render3d/VideoExporter.hpp"

#include <algorithm>
#include <cstdint>
#include <format>
#include <fstream>
#include <memory>
#include <miniz.h>
#include <string>
#include <vector>

namespace correlation::app {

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
    auto studio = window_.global<Structure3DState>().get_structure_3d_render_studio();
    studio.busy = busy;
    studio.status_text = slint::SharedString(status_text);
    studio.perf_badge = slint::SharedString(badge);
    studio.quad_view_enabled = quad;
    studio.keyframe_count = static_cast<int>(kf_count);
    studio.ffmpeg_available = has_ffmpeg;
    window_.global<Structure3DState>().set_structure_3d_render_studio(studio);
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
      const auto *rgba_ptr = reinterpret_cast<const slint::Rgba8Pixel *>(result.rgba_pixels.data());
      const slint::SharedPixelBuffer<slint::Rgba8Pixel> buf(result.width, result.height, rgba_ptr);
      slint::Image img(buf);
      safeInvokeOnWindow(
          [this, img = std::move(img)] mutable { window_.global<Structure3DState>().set_structure_3d_image(img); });
    }
    studio_busy_.store(false);
    syncRenderStudioToWindow(false, "Ray-trace preview ready");
  });
}

void Structure3DController::handleRayTraceExportPng(const std::string &filepath, int scale, int spp,
                                                    int ao_samples, float ao_strength,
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
    base_snap.lighting_preset =
        static_cast<render3d::LightingPreset>(std::clamp(lighting_preset_, 0, 2));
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
        syncRenderStudioToWindow(false, res.has_value()
                                            ? std::format("Exported {} frames", res->frames_written)
                                            : ("Video failed: " + res.error()));
      });
}

} // namespace correlation::app
