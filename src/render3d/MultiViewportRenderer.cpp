/**
 * @file MultiViewportRenderer.cpp
 * @brief Multi-viewport 2x2 quad / split / single compositor for synced Perspective + XY/XZ/YZ
 * orthographic engineering views.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/MultiViewportRenderer.hpp"
#include "render3d/cpu/SoftwareFramebuffer.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::render3d {

namespace {

struct PaneRect {
  std::uint32_t offset_x{0U};
  std::uint32_t offset_y{0U};
  std::uint32_t width{0U};
  std::uint32_t height{0U};
  Camera3D camera;
};

void blitPane(const std::vector<std::uint8_t> &src_rgba, const PaneRect &pane,
              std::uint32_t dst_width, std::vector<std::uint8_t> &dst_rgba) noexcept {
  for (std::uint32_t row = 0U; row < pane.height; ++row) {
    const std::size_t src_off = static_cast<std::size_t>(row) * pane.width * 4U;
    const std::size_t dst_off =
        ((static_cast<std::size_t>(pane.offset_y + row) * dst_width) + pane.offset_x) * 4U;
    std::copy_n(src_rgba.data() + src_off, static_cast<std::size_t>(pane.width) * 4U,
                dst_rgba.data() + dst_off);
  }
}

[[nodiscard]] std::vector<std::uint8_t> renderPaneRgba(const Scene3D &scene, const PaneRect &pane,
                                                       const MultiViewportOptions &options) {
  if (options.use_publication_raytracer) {
    return PublicationRayTracer::render(scene, pane.camera, pane.width, pane.height,
                                        options.publication_params)
        .rgba_pixels;
  }
  SoftwareFramebuffer framebuffer(pane.width, pane.height);
  const SoftwareRasterizer rasterizer(options.raster_options);
  rasterizer.render(scene, pane.camera, framebuffer);
  return {framebuffer.colorBuffer().begin(), framebuffer.colorBuffer().end()};
}

[[nodiscard]] std::vector<PaneRect> buildPaneLayout(const Camera3D &primary_camera,
                                                    std::uint32_t width, std::uint32_t height,
                                                    ViewportLayout layout,
                                                    std::uint32_t divider_px) noexcept {
  std::vector<PaneRect> panes;
  const std::uint32_t div = std::min(divider_px, std::min(width, height) / 4U);

  if (layout == ViewportLayout::Single) {
    Camera3D cam = primary_camera;
    cam.setViewport(static_cast<float>(width), static_cast<float>(height));
    panes.push_back({.offset_x = 0U, .offset_y = 0U, .width = width, .height = height, .camera = cam});
    return panes;
  }

  if (layout == ViewportLayout::SplitHorizontal) {
    const std::uint32_t left_w = (width - div) / 2U;
    const std::uint32_t right_w = width - div - left_w;
    Camera3D left_cam = primary_camera;
    left_cam.setViewport(static_cast<float>(left_w), static_cast<float>(height));
    panes.push_back(
        {.offset_x = 0U, .offset_y = 0U, .width = left_w, .height = height, .camera = left_cam});
    panes.push_back({.offset_x = left_w + div,
                     .offset_y = 0U,
                     .width = right_w,
                     .height = height,
                     .camera = MultiViewportRenderer::makeSyncedOrthoCamera(primary_camera, 0.0F,
                                                                            89.0F, right_w, height)});
    return panes;
  }

  if (layout == ViewportLayout::SplitVertical) {
    const std::uint32_t top_h = (height - div) / 2U;
    const std::uint32_t bot_h = height - div - top_h;
    Camera3D top_cam = primary_camera;
    top_cam.setViewport(static_cast<float>(width), static_cast<float>(top_h));
    panes.push_back(
        {.offset_x = 0U, .offset_y = 0U, .width = width, .height = top_h, .camera = top_cam});
    panes.push_back({.offset_x = 0U,
                     .offset_y = top_h + div,
                     .width = width,
                     .height = bot_h,
                     .camera = MultiViewportRenderer::makeSyncedOrthoCamera(primary_camera, 0.0F,
                                                                            0.0F, width, bot_h)});
    return panes;
  }

  // Quad2x2: TL Perspective, TR XY Top, BL XZ Front, BR YZ Side
  const std::uint32_t left_w = (width - div) / 2U;
  const std::uint32_t right_w = width - div - left_w;
  const std::uint32_t top_h = (height - div) / 2U;
  const std::uint32_t bot_h = height - div - top_h;

  Camera3D persp = primary_camera;
  persp.setViewport(static_cast<float>(left_w), static_cast<float>(top_h));

  panes.push_back(
      {.offset_x = 0U, .offset_y = 0U, .width = left_w, .height = top_h, .camera = persp});
  panes.push_back({.offset_x = left_w + div,
                   .offset_y = 0U,
                   .width = right_w,
                   .height = top_h,
                   .camera = MultiViewportRenderer::makeSyncedOrthoCamera(primary_camera, 0.0F,
                                                                          89.0F, right_w, top_h)});
  panes.push_back({.offset_x = 0U,
                   .offset_y = top_h + div,
                   .width = left_w,
                   .height = bot_h,
                   .camera = MultiViewportRenderer::makeSyncedOrthoCamera(primary_camera, 0.0F,
                                                                          0.0F, left_w, bot_h)});
  panes.push_back({.offset_x = left_w + div,
                   .offset_y = top_h + div,
                   .width = right_w,
                   .height = bot_h,
                   .camera = MultiViewportRenderer::makeSyncedOrthoCamera(primary_camera, 90.0F,
                                                                          0.0F, right_w, bot_h)});
  return panes;
}

} // namespace

Camera3D MultiViewportRenderer::makeSyncedOrthoCamera(const Camera3D &primary_camera,
                                                      float azimuth_deg, float elevation_deg,
                                                      std::uint32_t pane_width,
                                                      std::uint32_t pane_height) noexcept {
  Camera3D ortho;
  ortho.setTarget(primary_camera.target());
  ortho.setDistance(primary_camera.distance());
  ortho.setFov(primary_camera.fov());
  ortho.setOrientation(azimuth_deg, elevation_deg);
  ortho.setProjectionMode(ProjectionMode::Orthographic);
  ortho.setViewport(static_cast<float>(std::max(pane_width, 1U)),
                    static_cast<float>(std::max(pane_height, 1U)));
  return ortho;
}

MultiViewportImage MultiViewportRenderer::render(const Scene3D &scene,
                                                 const Camera3D &primary_camera,
                                                 std::uint32_t width, std::uint32_t height,
                                                 const MultiViewportOptions &options) {
  MultiViewportImage image;
  image.width = width;
  image.height = height;
  if (width < 4U || height < 4U) {
    return image;
  }

  const std::size_t pixel_count = static_cast<std::size_t>(width) * static_cast<std::size_t>(height);
  image.rgba_pixels.resize(pixel_count * 4U);
  for (std::size_t idx = 0U; idx < pixel_count; ++idx) {
    image.rgba_pixels[(idx * 4U) + 0U] = options.divider_color.r;
    image.rgba_pixels[(idx * 4U) + 1U] = options.divider_color.g;
    image.rgba_pixels[(idx * 4U) + 2U] = options.divider_color.b;
    image.rgba_pixels[(idx * 4U) + 3U] = options.divider_color.a;
  }

  const auto panes =
      buildPaneLayout(primary_camera, width, height, options.layout, options.divider_px);
  image.pane_count = static_cast<std::uint32_t>(panes.size());

  for (const auto &pane : panes) {
    if (pane.width == 0U || pane.height == 0U) {
      continue;
    }
    const auto pane_rgba = renderPaneRgba(scene, pane, options);
    blitPane(pane_rgba, pane, width, image.rgba_pixels);
  }
  return image;
}

} // namespace correlation::render3d
