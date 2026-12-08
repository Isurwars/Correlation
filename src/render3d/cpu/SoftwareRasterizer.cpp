/**
 * @file SoftwareRasterizer.cpp
 * @brief Implementation of CPU software rasterizer for 3D molecular visualization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/cpu/SoftwareRasterizer.hpp"
#include <algorithm>
#include <cmath>
#include <numbers>

namespace correlation::render3d {

namespace {

constexpr float K_DEG_TO_RAD = std::numbers::pi_v<float> / 180.0F;

[[nodiscard]] math::Vector3<float> safeNormalize(const math::Vector3<float> &vec) noexcept {
  const float len = math::norm(vec);
  if (len < 1e-6F) {
    return {0.0F, 0.0F, 1.0F};
  }
  return vec / len;
}

[[nodiscard]] RgbaColor shadeColor(RgbaColor base_color, float normal_x, float normal_y,
                                   float normal_z, float fog_factor,
                                   const RasterizerOptions &options) noexcept {
  const math::Vector3<float> norm_vec(normal_x, normal_y, normal_z);
  const math::Vector3<float> light_dir = safeNormalize(options.light_dir);
  const math::Vector3<float> view_dir(0.0F, 0.0F, 1.0F);
  const math::Vector3<float> halfway = safeNormalize(light_dir + view_dir);

  const float n_dot_l = std::max(0.0F, math::dot(norm_vec, light_dir));
  const float n_dot_h = std::max(0.0F, math::dot(norm_vec, halfway));
  const float hemi = 0.5F + 0.5F * normal_y;
  const float hemi_ambient = options.ambient * (0.75F + 0.55F * hemi);
  const float rim_base = 1.0F - std::max(0.0F, normal_z);
  const float rim = rim_base * rim_base * rim_base * 0.16F;

  const float diffuse_term = options.diffuse * n_dot_l;
  const float specular_term = options.specular * std::pow(n_dot_h, options.shininess);
  const float intensity = hemi_ambient + diffuse_term;

  float red = static_cast<float>(base_color.r) * intensity + 255.0F * (specular_term + rim);
  float green = static_cast<float>(base_color.g) * intensity + 255.0F * (specular_term + rim);
  float blue = static_cast<float>(base_color.b) * intensity + 255.0F * (specular_term + rim);

  if (fog_factor > 0.0F) {
    const float inv_fog = 1.0F - fog_factor;
    red = red * inv_fog + static_cast<float>(options.background_color.r) * fog_factor;
    green = green * inv_fog + static_cast<float>(options.background_color.g) * fog_factor;
    blue = blue * inv_fog + static_cast<float>(options.background_color.b) * fog_factor;
  }

  return RgbaColor{
      .r = static_cast<uint8_t>(std::clamp(static_cast<int>(red), 0, 255)),
      .g = static_cast<uint8_t>(std::clamp(static_cast<int>(green), 0, 255)),
      .b = static_cast<uint8_t>(std::clamp(static_cast<int>(blue), 0, 255)),
      .a = base_color.a,
  };
}

[[nodiscard]] bool projectPoint(const math::Vector3<float> &world_pt,
                                const Matrix4<float> &view_proj, uint32_t width, uint32_t height,
                                math::Vector3<float> &out_screen) noexcept {
  const Vector4<float> clip = view_proj * Vector4<float>(world_pt, 1.0F);
  if (clip.w() <= 1e-4F) {
    return false;
  }

  const float inv_w = 1.0F / clip.w();
  const float ndc_x = clip.x() * inv_w;
  const float ndc_y = clip.y() * inv_w;
  const float ndc_z = clip.z() * inv_w;

  const float screen_x = (ndc_x * 0.5F + 0.5F) * static_cast<float>(width);
  const float screen_y = (1.0F - (ndc_y * 0.5F + 0.5F)) * static_cast<float>(height);

  out_screen = math::Vector3<float>(screen_x, screen_y, ndc_z);
  return true;
}

void drawLineSegment(math::Vector3<float> start_pt, math::Vector3<float> end_pt, RgbaColor color,
                     SoftwareFramebuffer &framebuffer) noexcept {
  const auto x0_coord = static_cast<int>(std::round(start_pt.x()));
  const auto y0_coord = static_cast<int>(std::round(start_pt.y()));
  const auto x1_coord = static_cast<int>(std::round(end_pt.x()));
  const auto y1_coord = static_cast<int>(std::round(end_pt.y()));

  const int delta_x = std::abs(x1_coord - x0_coord);
  const int delta_y = std::abs(y1_coord - y0_coord);
  const int steps = std::max(delta_x, delta_y);

  if (steps == 0) {
    if (x0_coord >= 0 && y0_coord >= 0) {
      framebuffer.testAndSetPixel(static_cast<uint32_t>(x0_coord), static_cast<uint32_t>(y0_coord),
                                  start_pt.z(), color);
    }
    return;
  }

  const float x_inc = static_cast<float>(x1_coord - x0_coord) / static_cast<float>(steps);
  const float y_inc = static_cast<float>(y1_coord - y0_coord) / static_cast<float>(steps);
  const float z_inc = (end_pt.z() - start_pt.z()) / static_cast<float>(steps);

  auto current_x = static_cast<float>(x0_coord);
  auto current_y = static_cast<float>(y0_coord);
  float current_z = start_pt.z();

  for (int step = 0; step <= steps; ++step) {
    const auto px_coord = static_cast<int>(std::round(current_x));
    const auto py_coord = static_cast<int>(std::round(current_y));
    if (px_coord >= 0 && py_coord >= 0) {
      framebuffer.testAndSetPixel(static_cast<uint32_t>(px_coord), static_cast<uint32_t>(py_coord),
                                  current_z, color);
    }
    current_x += x_inc;
    current_y += y_inc;
    current_z += z_inc;
  }
}

struct CoreSphereParams {
  math::Vector3<float> screen_center;
  float inv_r{0.0F};
  float z_offset_factor{0.0F};
  float fog_factor{0.0F};
  RgbaColor base_color;
};

struct HaloParams {
  math::Vector3<float> screen_center;
  float r_squared{0.0F};
  float inv_halo_ring_sq{0.0F};
  RgbaColor halo_color;
};

void rasterizeCoreSpherePixel(uint32_t pixel_x, uint32_t pixel_y, float diff_x, float diff_y,
                              const CoreSphereParams &params, const RasterizerOptions &options,
                              SoftwareFramebuffer &framebuffer) noexcept {
  const float norm_x = diff_x * params.inv_r;
  const float norm_y = -diff_y * params.inv_r;
  const float norm_z = std::sqrt(std::max(0.0F, 1.0F - norm_x * norm_x - norm_y * norm_y));

  const float z_offset = norm_z * params.z_offset_factor;
  const float depth = params.screen_center.z() - z_offset;

  const RgbaColor lit_color =
      shadeColor(params.base_color, norm_x, norm_y, norm_z, params.fog_factor, options);
  framebuffer.testAndSetPixel(pixel_x, pixel_y, depth, lit_color);
}

void rasterizeHaloPixel(uint32_t pixel_x, uint32_t pixel_y, float dist_sq, const HaloParams &params,
                        SoftwareFramebuffer &framebuffer) noexcept {
  // Fast sqrt-free radial falloff using squared distance ratio across [r_squared, halo_r_squared]
  const float falloff =
      std::max(0.0F, 1.0F - (dist_sq - params.r_squared) * params.inv_halo_ring_sq);
  const float alpha = static_cast<float>(params.halo_color.a) * (falloff * falloff);
  const auto alpha_u8 = static_cast<uint8_t>(std::clamp(alpha, 0.0F, 255.0F));

  if (alpha_u8 > 0) {
    const RgbaColor halo_pixel{
        .r = params.halo_color.r,
        .g = params.halo_color.g,
        .b = params.halo_color.b,
        .a = alpha_u8,
    };
    framebuffer.blendAdditivePixel(pixel_x, pixel_y, params.screen_center.z(), halo_pixel);
  }
}

void rasterizeSphere(const AtomInstance &atom, const Matrix4<float> &view,
                     const Matrix4<float> &view_proj, float fov_rad, bool is_ortho,
                     float camera_dist, const RasterizerOptions &options,
                     SoftwareFramebuffer &framebuffer) noexcept {
  const math::Vector3<float> p_view = view.transformPoint(atom.position);
  const float view_dist = -p_view.z();
  if (!is_ortho && view_dist <= 0.1F) {
    return;
  }

  math::Vector3<float> screen_center;
  if (!projectPoint(atom.position, view_proj, framebuffer.width(), framebuffer.height(),
                    screen_center)) {
    return;
  }

  const float tan_half_fov = std::tan(fov_rad * 0.5F);
  const float effective_dist = is_ortho ? camera_dist : view_dist;
  const float screen_r = (atom.radius * static_cast<float>(framebuffer.height())) /
                         (2.0F * tan_half_fov * effective_dist);
  if (screen_r < 0.5F) {
    return;
  }

  const bool has_halo = atom.halo_color.a > 0 && atom.halo_radius_ratio > 1.0F;
  if (atom.dim_factor <= 0.0F && !has_halo) {
    return;
  }
  const float halo_r = has_halo ? screen_r * atom.halo_radius_ratio : screen_r;
  const float max_screen_r = halo_r;

  const auto width_bound = static_cast<int>(framebuffer.width());
  const auto height_bound = static_cast<int>(framebuffer.height());

  const auto min_x = std::clamp(static_cast<int>(std::floor(screen_center.x() - max_screen_r)), 0,
                                width_bound - 1);
  const auto max_x =
      std::clamp(static_cast<int>(std::ceil(screen_center.x() + max_screen_r)), 0, width_bound - 1);
  const auto min_y = std::clamp(static_cast<int>(std::floor(screen_center.y() - max_screen_r)), 0,
                                height_bound - 1);
  const auto max_y = std::clamp(static_cast<int>(std::ceil(screen_center.y() + max_screen_r)), 0,
                                height_bound - 1);

  const float r_squared = screen_r * screen_r;
  const float halo_r_squared = halo_r * halo_r;
  const float inv_r = 1.0F / screen_r;
  const float halo_ring_sq = halo_r_squared - r_squared;
  const float inv_halo_ring_sq = (halo_ring_sq > 1e-6F) ? (1.0F / halo_ring_sq) : 0.0F;
  const float z_offset_factor = (atom.radius / effective_dist) * 0.5F;

  // Apply dim_factor to core atom color
  const float dim = std::clamp(atom.dim_factor, 0.0F, 1.0F);
  const RgbaColor base_color{
      .r = static_cast<uint8_t>(std::clamp(static_cast<float>(atom.color.r) * dim, 0.0F, 255.0F)),
      .g = static_cast<uint8_t>(std::clamp(static_cast<float>(atom.color.g) * dim, 0.0F, 255.0F)),
      .b = static_cast<uint8_t>(std::clamp(static_cast<float>(atom.color.b) * dim, 0.0F, 255.0F)),
      .a = atom.color.a,
  };

  float fog_factor = 0.0F;
  if (options.depth_cueing && options.background_color.a > 0) {
    const float fog_start = camera_dist * 0.65F;
    const float fog_end = camera_dist * 1.95F;
    const float fog_span = std::max(fog_end - fog_start, 1e-3F);
    fog_factor = std::clamp((view_dist - fog_start) / fog_span, 0.0F, 1.0F) * 0.52F;
  }

  const CoreSphereParams sphere_params{
      .screen_center = screen_center,
      .inv_r = inv_r,
      .z_offset_factor = z_offset_factor,
      .fog_factor = fog_factor,
      .base_color = base_color,
  };

  const HaloParams halo_params{
      .screen_center = screen_center,
      .r_squared = r_squared,
      .inv_halo_ring_sq = inv_halo_ring_sq,
      .halo_color = atom.halo_color,
  };

  for (int pixel_y = min_y; pixel_y <= max_y; ++pixel_y) {
    const float diff_y = static_cast<float>(pixel_y) - screen_center.y();
    const float diff_y_sq = diff_y * diff_y;

    for (int pixel_x = min_x; pixel_x <= max_x; ++pixel_x) {
      const float diff_x = static_cast<float>(pixel_x) - screen_center.x();
      const float dist_sq = diff_x * diff_x + diff_y_sq;

      if (dist_sq <= r_squared) {
        rasterizeCoreSpherePixel(static_cast<uint32_t>(pixel_x), static_cast<uint32_t>(pixel_y),
                                 diff_x, diff_y, sphere_params, options, framebuffer);
      } else if (has_halo && dist_sq <= halo_r_squared) {
        rasterizeHaloPixel(static_cast<uint32_t>(pixel_x), static_cast<uint32_t>(pixel_y), dist_sq,
                           halo_params, framebuffer);
      }
    }
  }
}

} // namespace

namespace {

struct CylinderRasterParams {
  math::Vector3<float> p0;
  math::Vector3<float> p1;
  float axis_dx{0.0F};
  float axis_dy{0.0F};
  float inv_axis_len_sq{0.0F};
  float perp_x{0.0F};
  float perp_y{0.0F};
  float r0{1.0F};
  float r1{1.0F};
  float z_offset_factor{0.0F};
  float fog_factor{0.0F};
  float split_ratio{0.5F};
  RgbaColor color_start;
  RgbaColor color_end;
};

void rasterizeCylinderPixel(uint32_t pixel_x, uint32_t pixel_y, const CylinderRasterParams &params,
                            const RasterizerOptions &options,
                            SoftwareFramebuffer &framebuffer) noexcept {
  const float rel_x = static_cast<float>(pixel_x) - params.p0.x();
  const float rel_y = static_cast<float>(pixel_y) - params.p0.y();
  const float t_param = (rel_x * params.axis_dx + rel_y * params.axis_dy) * params.inv_axis_len_sq;
  if (t_param < 0.0F || t_param > 1.0F) {
    return;
  }

  const float d_perp = rel_x * params.perp_x + rel_y * params.perp_y;
  const float r_t = params.r0 + (params.r1 - params.r0) * t_param;
  if (std::abs(d_perp) > r_t || r_t <= 1e-4F) {
    return;
  }

  const float u_cyl = d_perp / r_t;
  const float w_cyl = std::sqrt(std::max(0.0F, 1.0F - u_cyl * u_cyl));
  const float norm_x = u_cyl * params.perp_x;
  const float norm_y = -u_cyl * params.perp_y;
  const float norm_z = w_cyl;

  const float depth =
      (params.p0.z() + (params.p1.z() - params.p0.z()) * t_param) - w_cyl * params.z_offset_factor;
  const RgbaColor base_color =
      (t_param <= params.split_ratio) ? params.color_start : params.color_end;
  const RgbaColor lit_color =
      shadeColor(base_color, norm_x, norm_y, norm_z, params.fog_factor, options);
  framebuffer.testAndSetPixel(pixel_x, pixel_y, depth, lit_color);
}

void drawSplitLineFallback(const math::Vector3<float> &start_pt, const math::Vector3<float> &end_pt,
                           float split_ratio, RgbaColor color_start, RgbaColor color_end,
                           SoftwareFramebuffer &framebuffer) noexcept {
  const float split = std::clamp(split_ratio, 0.0F, 1.0F);
  const math::Vector3<float> mid = start_pt + (end_pt - start_pt) * split;
  drawLineSegment(start_pt, mid, color_start, framebuffer);
  if (split < 1.0F) {
    drawLineSegment(mid, end_pt, color_end, framebuffer);
  }
}

void rasterizeCylinder(const BondInstance &bond, const Matrix4<float> &view,
                       const Matrix4<float> &view_proj, float fov_rad, bool is_ortho,
                       float camera_dist, const RasterizerOptions &options,
                       SoftwareFramebuffer &framebuffer) noexcept {
  const math::Vector3<float> view_start = view.transformPoint(bond.start);
  const math::Vector3<float> view_end = view.transformPoint(bond.end);
  const float dist_start = -view_start.z();
  const float dist_end = -view_end.z();
  if (!is_ortho && (dist_start <= 0.1F || dist_end <= 0.1F)) {
    return;
  }

  math::Vector3<float> screen_start;
  math::Vector3<float> screen_end;
  if (!projectPoint(bond.start, view_proj, framebuffer.width(), framebuffer.height(),
                    screen_start) ||
      !projectPoint(bond.end, view_proj, framebuffer.width(), framebuffer.height(), screen_end)) {
    return;
  }

  const RgbaColor color_start = bond.color;
  const RgbaColor color_end = (bond.color_end.a > 0) ? bond.color_end : bond.color;
  const float tan_half_fov = std::tan(fov_rad * 0.5F);
  const float eff_d0 = is_ortho ? camera_dist : dist_start;
  const float eff_d1 = is_ortho ? camera_dist : dist_end;
  const float rad_start =
      (bond.radius * static_cast<float>(framebuffer.height())) / (2.0F * tan_half_fov * eff_d0);
  const float rad_end =
      (bond.radius * static_cast<float>(framebuffer.height())) / (2.0F * tan_half_fov * eff_d1);
  const float max_r = std::max(rad_start, rad_end);

  const float axis_dx = screen_end.x() - screen_start.x();
  const float axis_dy = screen_end.y() - screen_start.y();
  const float axis_len_sq = axis_dx * axis_dx + axis_dy * axis_dy;
  if (max_r < 0.75F || axis_len_sq < 1e-3F) {
    drawSplitLineFallback(screen_start, screen_end, bond.split_ratio, color_start, color_end,
                          framebuffer);
    return;
  }

  const float inv_axis_len = 1.0F / std::sqrt(axis_len_sq);
  const float avg_dist = 0.5F * (eff_d0 + eff_d1);
  float fog_factor = 0.0F;
  if (options.depth_cueing && options.background_color.a > 0) {
    const float fog_start = camera_dist * 0.65F;
    const float fog_end = camera_dist * 1.95F;
    const float fog_span = std::max(fog_end - fog_start, 1e-3F);
    fog_factor = std::clamp((avg_dist - fog_start) / fog_span, 0.0F, 1.0F) * 0.52F;
  }

  const CylinderRasterParams params{
      .p0 = screen_start,
      .p1 = screen_end,
      .axis_dx = axis_dx,
      .axis_dy = axis_dy,
      .inv_axis_len_sq = 1.0F / axis_len_sq,
      .perp_x = -axis_dy * inv_axis_len,
      .perp_y = axis_dx * inv_axis_len,
      .r0 = rad_start,
      .r1 = rad_end,
      .z_offset_factor = (bond.radius / std::max(avg_dist, 1e-3F)) * 0.5F,
      .fog_factor = fog_factor,
      .split_ratio = bond.split_ratio,
      .color_start = color_start,
      .color_end = color_end,
  };

  const auto width_bound = static_cast<int>(framebuffer.width());
  const auto height_bound = static_cast<int>(framebuffer.height());
  const float pad = max_r + 1.0F;
  const int min_x =
      std::clamp(static_cast<int>(std::floor(std::min(screen_start.x(), screen_end.x()) - pad)), 0,
                 width_bound - 1);
  const int max_x =
      std::clamp(static_cast<int>(std::ceil(std::max(screen_start.x(), screen_end.x()) + pad)), 0,
                 width_bound - 1);
  const int min_y =
      std::clamp(static_cast<int>(std::floor(std::min(screen_start.y(), screen_end.y()) - pad)), 0,
                 height_bound - 1);
  const int max_y =
      std::clamp(static_cast<int>(std::ceil(std::max(screen_start.y(), screen_end.y()) + pad)), 0,
                 height_bound - 1);

  for (int pixel_y = min_y; pixel_y <= max_y; ++pixel_y) {
    for (int pixel_x = min_x; pixel_x <= max_x; ++pixel_x) {
      rasterizeCylinderPixel(static_cast<uint32_t>(pixel_x), static_cast<uint32_t>(pixel_y), params,
                             options, framebuffer);
    }
  }
}

void rasterizePolyhedraWireframe(const std::vector<PolyhedronFace> &faces,
                                 const Matrix4<float> &view_proj,
                                 SoftwareFramebuffer &framebuffer) noexcept {
  for (const auto &face : faces) {
    const RgbaColor edge_color{.r = face.color.r, .g = face.color.g, .b = face.color.b, .a = 210};
    for (std::size_t edge = 0; edge < 3; ++edge) {
      math::Vector3<float> p0_screen;
      math::Vector3<float> p1_screen;
      const auto &vert_a = face.vertices.at(edge);
      const auto &vert_b = face.vertices.at((edge + 1) % 3);
      if (projectPoint(vert_a, view_proj, framebuffer.width(), framebuffer.height(), p0_screen) &&
          projectPoint(vert_b, view_proj, framebuffer.width(), framebuffer.height(), p1_screen)) {
        drawLineSegment(p0_screen, p1_screen, edge_color, framebuffer);
      }
    }
  }
}

} // namespace

SoftwareRasterizer::SoftwareRasterizer(RasterizerOptions options) noexcept : options_(options) {}

void SoftwareRasterizer::render(const Scene3D &scene, const Camera3D &camera,
                                SoftwareFramebuffer &framebuffer) const {
  if (framebuffer.width() == 0 || framebuffer.height() == 0) {
    return;
  }

  framebuffer.clear(options_.background_color);

  const Matrix4<float> view = camera.viewMatrix();
  const Matrix4<float> view_proj = camera.viewProjectionMatrix();
  const float fov_rad = camera.fov() * K_DEG_TO_RAD;

  // 1. Render unit cell wireframe lines
  if (options_.render_wireframe) {
    for (const auto &line : scene.unitCellLines()) {
      math::Vector3<float> p0_screen;
      math::Vector3<float> p1_screen;
      if (projectPoint(line.start, view_proj, framebuffer.width(), framebuffer.height(),
                       p0_screen) &&
          projectPoint(line.end, view_proj, framebuffer.width(), framebuffer.height(), p1_screen)) {
        drawLineSegment(p0_screen, p1_screen, line.color, framebuffer);
      }
    }
  }

  // 1b. Render 3D overlay guide lines (distance/angle ruler, slab slice, motion trails)
  for (const auto &line : scene.guideLines()) {
    math::Vector3<float> p0_screen;
    math::Vector3<float> p1_screen;
    if (projectPoint(line.start, view_proj, framebuffer.width(), framebuffer.height(), p0_screen) &&
        projectPoint(line.end, view_proj, framebuffer.width(), framebuffer.height(), p1_screen)) {
      drawLineSegment(p0_screen, p1_screen, line.color, framebuffer);
    }
  }

  // 1c. CPU Hybrid Fallback: Render coordination polyhedra as crisp wireframe edges
  rasterizePolyhedraWireframe(scene.polyhedra(), view_proj, framebuffer);

  // 2. Render covalent bonds as shaded bi-colored 3D cylinders
  const bool is_ortho = camera.isOrthographic();
  const float cam_dist = camera.distance();
  if (options_.render_bonds) {
    for (const auto &bond : scene.bonds()) {
      rasterizeCylinder(bond, view, view_proj, fov_rad, is_ortho, cam_dist, options_, framebuffer);
    }
  }

  // 3. Render spherical atoms
  if (options_.render_atoms) {
    for (const auto &atom : scene.atoms()) {
      rasterizeSphere(atom, view, view_proj, fov_rad, is_ortho, cam_dist, options_, framebuffer);
    }
  }
}

} // namespace correlation::render3d
