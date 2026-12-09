/**
 * @file MultiViewportRenderer.hpp
 * @brief Multi-viewport compositor supporting Single, Split, and 2x2 Quad (Perspective + XY/XZ/YZ
 * synced orthographic) layouts across CPU SoftwareRasterizer and PublicationRayTracer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "render3d/Camera3D.hpp"
#include "render3d/PublicationRayTracer.hpp"
#include "render3d/Scene3D.hpp"
#include "render3d/cpu/SoftwareRasterizer.hpp"

#include <cstdint>
#include <vector>

namespace correlation::render3d {

/**
 * @enum ViewportLayout
 * @brief Multi-pane viewport arrangement modes.
 */
enum class ViewportLayout : std::uint8_t {
  Single = 0,          ///< Full-canvas single perspective/orthographic viewport.
  SplitHorizontal = 1, ///< Left (Perspective) + Right (XY Top Orthographic).
  SplitVertical = 2,   ///< Top (Perspective) + Bottom (XZ Front Orthographic).
  Quad2x2 = 3,         ///< 2x2 quad: TL Perspective, TR XY Top, BL XZ Front, BR YZ Side.
};

/**
 * @struct MultiViewportOptions
 * @brief Compositor layout, divider styling, and backend options.
 */
struct MultiViewportOptions {
  ViewportLayout layout{ViewportLayout::Quad2x2};
  std::uint32_t divider_px{2U};
  RgbaColor divider_color{.r = 70, .g = 76, .b = 88, .a = 255};
  RasterizerOptions raster_options{};
  PublicationRenderParams publication_params{};
  bool use_publication_raytracer{false};
};

/**
 * @struct MultiViewportImage
 * @brief Composited RGBA8 multi-viewport output image.
 */
struct MultiViewportImage {
  std::uint32_t width{0U};
  std::uint32_t height{0U};
  std::vector<std::uint8_t> rgba_pixels;
  std::uint32_t pane_count{0U};
};

/**
 * @class MultiViewportRenderer
 * @brief Renders synchronized multi-pane engineering and publication views into a single RGBA8
 * framebuffer.
 */
class MultiViewportRenderer {
public:
  /**
   * @brief Derives a synced orthographic camera (XY Top, XZ Front, or YZ Side) from primary_camera.
   * @param[in] primary_camera Reference perspective camera providing target and zoom distance.
   * @param[in] azimuth_deg Orthographic view azimuth in degrees.
   * @param[in] elevation_deg Orthographic view elevation in degrees.
   * @param[in] pane_width Pane width in pixels.
   * @param[in] pane_height Pane height in pixels.
   */
  [[nodiscard]] static Camera3D makeSyncedOrthoCamera(const Camera3D &primary_camera,
                                                      float azimuth_deg, float elevation_deg,
                                                      std::uint32_t pane_width,
                                                      std::uint32_t pane_height) noexcept;

  /**
   * @brief Renders all active panes for layout and composites them with crisp divider lines.
   */
  [[nodiscard]] static MultiViewportImage render(const Scene3D &scene,
                                                 const Camera3D &primary_camera,
                                                 std::uint32_t width, std::uint32_t height,
                                                 const MultiViewportOptions &options = {});
};

} // namespace correlation::render3d
