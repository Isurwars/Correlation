/**
 * @file PublicationRayTracer.cpp
 * @brief Iterative BVH ray tracer with cosine-weighted hemisphere AO, soft shadows, PBR shading,
 * and thin-lens Depth of Field (zero recursion, TBB-parallel).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/PublicationRayTracer.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace correlation::render3d {

namespace {

using Vec3f = math::Vector3<float>;

struct Ray {
  Vec3f origin{0.0F, 0.0F, 0.0F};
  Vec3f dir{0.0F, 0.0F, -1.0F};
  Vec3f inv_dir{0.0F, 0.0F, -1.0F};
};

[[nodiscard]] Ray makeRay(const Vec3f &origin, const Vec3f &dir) noexcept {
  const float len = math::norm(dir);
  const Vec3f unit_dir = (len > 1e-8F) ? (dir * (1.0F / len)) : Vec3f{0.0F, 0.0F, -1.0F};
  const auto safe_inv = [](float comp) {
    if (std::abs(comp) > 1e-8F) {
      return 1.0F / comp;
    }
    return (comp >= 0.0F) ? 1e8F : -1e8F;
  };
  return Ray{
      .origin = origin,
      .dir = unit_dir,
      .inv_dir = {safe_inv(unit_dir.x()), safe_inv(unit_dir.y()), safe_inv(unit_dir.z())},
  };
}

struct Aabb {
  Vec3f bmin{std::numeric_limits<float>::max(), std::numeric_limits<float>::max(),
             std::numeric_limits<float>::max()};
  Vec3f bmax{std::numeric_limits<float>::lowest(), std::numeric_limits<float>::lowest(),
             std::numeric_limits<float>::lowest()};

  void expand(const Vec3f &point) noexcept {
    bmin = {std::min(bmin.x(), point.x()), std::min(bmin.y(), point.y()),
            std::min(bmin.z(), point.z())};
    bmax = {std::max(bmax.x(), point.x()), std::max(bmax.y(), point.y()),
            std::max(bmax.z(), point.z())};
  }

  void expand(const Aabb &other) noexcept {
    expand(other.bmin);
    expand(other.bmax);
  }

  [[nodiscard]] Vec3f centroid() const noexcept { return (bmin + bmax) * 0.5F; }
};

[[nodiscard]] bool intersectAabb(const Aabb &box, const Ray &ray, float t_max) noexcept {
  const float tx1 = (box.bmin.x() - ray.origin.x()) * ray.inv_dir.x();
  const float tx2 = (box.bmax.x() - ray.origin.x()) * ray.inv_dir.x();
  float tmin = std::min(tx1, tx2);
  float tmax = std::max(tx1, tx2);

  const float ty1 = (box.bmin.y() - ray.origin.y()) * ray.inv_dir.y();
  const float ty2 = (box.bmax.y() - ray.origin.y()) * ray.inv_dir.y();
  tmin = std::max(tmin, std::min(ty1, ty2));
  tmax = std::min(tmax, std::max(ty1, ty2));

  const float tz1 = (box.bmin.z() - ray.origin.z()) * ray.inv_dir.z();
  const float tz2 = (box.bmax.z() - ray.origin.z()) * ray.inv_dir.z();
  tmin = std::max(tmin, std::min(tz1, tz2));
  tmax = std::min(tmax, std::max(tz1, tz2));

  return tmax >= std::max(tmin, 1e-4F) && tmin <= t_max;
}

enum class PrimKind : std::uint8_t { Sphere = 0, Cylinder, Triangle };

struct PrimRef {
  PrimKind kind{PrimKind::Sphere};
  std::uint32_t index{0U};
  Aabb bounds;
};

struct RtTriangle {
  Vec3f v0;
  Vec3f v1;
  Vec3f v2;
  Vec3f n0;
  Vec3f n1;
  Vec3f n2;
  Vec3f color{0.7F, 0.8F, 0.9F};
};

struct RtSphere {
  Vec3f center;
  float radius{0.5F};
  Vec3f color{0.7F, 0.7F, 0.7F};
};

struct RtCylinder {
  Vec3f start;
  Vec3f axis;
  float length{1.0F};
  float radius{0.12F};
  float split_ratio{0.5F};
  Vec3f color_start{0.7F, 0.7F, 0.7F};
  Vec3f color_end{0.7F, 0.7F, 0.7F};
};

struct BvhNode {
  Aabb bounds;
  std::uint32_t left_or_first{0U};
  std::uint32_t count{0U}; // > 0 => leaf; == 0 => internal (left = left_or_first, right = +1)
};

struct HitRecord {
  float dist{std::numeric_limits<float>::max()};
  Vec3f point{0.0F, 0.0F, 0.0F};
  Vec3f normal{0.0F, 1.0F, 0.0F};
  Vec3f albedo{0.7F, 0.7F, 0.7F};
  bool hit{false};
};

[[nodiscard]] Vec3f rgbaToLinear(const RgbaColor &col) noexcept {
  constexpr float K_INV = 1.0F / 255.0F;
  return {std::pow(static_cast<float>(col.r) * K_INV, 2.2F),
          std::pow(static_cast<float>(col.g) * K_INV, 2.2F),
          std::pow(static_cast<float>(col.b) * K_INV, 2.2F)};
}

struct RtScene {
  std::vector<RtSphere> spheres;
  std::vector<RtCylinder> cylinders;
  std::vector<RtTriangle> triangles;
  std::vector<PrimRef> prims;
  std::vector<BvhNode> nodes;
};

void appendIndexedTriangles(const std::vector<MeshVertex> &verts,
                            const std::vector<std::uint32_t> &indices,
                            const SlicePlaneConfig &slice, RtScene &rt_scene) {
  for (std::size_t idx = 0U; idx + 2U < indices.size(); idx += 3U) {
    const auto &vert0 = verts[indices[idx]];
    const auto &vert1 = verts[indices[idx + 1U]];
    const auto &vert2 = verts[indices[idx + 2U]];
    if (!slice.isPointVisible((vert0.position + vert1.position + vert2.position) * (1.0F / 3.0F))) {
      continue;
    }
    const auto tri_idx = static_cast<std::uint32_t>(rt_scene.triangles.size());
    rt_scene.triangles.push_back(RtTriangle{
        .v0 = vert0.position,
        .v1 = vert1.position,
        .v2 = vert2.position,
        .n0 = vert0.normal,
        .n1 = vert1.normal,
        .n2 = vert2.normal,
        .color = rgbaToLinear(vert0.color),
    });
    Aabb box;
    box.expand(vert0.position);
    box.expand(vert1.position);
    box.expand(vert2.position);
    rt_scene.prims.push_back({.kind = PrimKind::Triangle, .index = tri_idx, .bounds = box});
  }
}

void appendBondCylinders(const std::vector<BondInstance> &bonds, const SlicePlaneConfig &slice,
                         RtScene &rt_scene) {
  for (const auto &bond : bonds) {
    if (!slice.isPointVisible((bond.start + bond.end) * 0.5F)) {
      continue;
    }
    const Vec3f delta = bond.end - bond.start;
    const float len = math::norm(delta);
    if (len <= 1e-5F) {
      continue;
    }
    const RgbaColor end_col = (bond.color_end.a > 0U) ? bond.color_end : bond.color;
    const auto idx = static_cast<std::uint32_t>(rt_scene.cylinders.size());
    rt_scene.cylinders.push_back(RtCylinder{
        .start = bond.start,
        .axis = delta * (1.0F / len),
        .length = len,
        .radius = bond.radius,
        .split_ratio = bond.split_ratio,
        .color_start = rgbaToLinear(bond.color),
        .color_end = rgbaToLinear(end_col),
    });
    const Vec3f rad_v{bond.radius, bond.radius, bond.radius};
    Aabb box;
    box.expand(bond.start - rad_v);
    box.expand(bond.start + rad_v);
    box.expand(bond.end - rad_v);
    box.expand(bond.end + rad_v);
    rt_scene.prims.push_back({.kind = PrimKind::Cylinder, .index = idx, .bounds = box});
  }
}

void buildScenePrimitives(const Scene3D &scene, const PublicationRenderParams &params,
                          RtScene &rt_scene) {
  const auto &slice = scene.slicePlane();
  for (const auto &atom : scene.atoms()) {
    if (atom.color.a == 0U || !slice.isPointVisible(atom.position)) {
      continue;
    }
    const auto idx = static_cast<std::uint32_t>(rt_scene.spheres.size());
    rt_scene.spheres.push_back(RtSphere{
        .center = atom.position,
        .radius = atom.radius,
        .color = rgbaToLinear(atom.color),
    });
    const Vec3f rad_v{atom.radius, atom.radius, atom.radius};
    Aabb box;
    box.expand(atom.position - rad_v);
    box.expand(atom.position + rad_v);
    rt_scene.prims.push_back({.kind = PrimKind::Sphere, .index = idx, .bounds = box});
  }

  if (params.render_bonds) {
    appendBondCylinders(scene.bonds(), slice, rt_scene);
  }

  if (params.render_meshes) {
    for (const auto &mesh : scene.meshes()) {
      if (mesh.visible) {
        appendIndexedTriangles(mesh.vertices, mesh.indices, slice, rt_scene);
      }
    }
  }
  if (params.render_arrows && !scene.arrows().empty()) {
    std::vector<MeshVertex> arrow_verts;
    std::vector<std::uint32_t> arrow_indices;
    for (const auto &arrow : scene.arrows()) {
      tessellateArrowGlyph(arrow, arrow_verts, arrow_indices, 10U);
    }
    appendIndexedTriangles(arrow_verts, arrow_indices, slice, rt_scene);
  }
}

void buildIterativeBvh(RtScene &rt_scene) {
  if (rt_scene.prims.empty()) {
    return;
  }
  rt_scene.nodes.reserve(rt_scene.prims.size() * 2U);
  rt_scene.nodes.push_back(
      BvhNode{.bounds = {}, .left_or_first = 0U, .count = static_cast<std::uint32_t>(rt_scene.prims.size())});

  struct BuildTask {
    std::uint32_t node_idx{0U};
    std::uint32_t start{0U};
    std::uint32_t count{0U};
  };
  std::vector<BuildTask> stack;
  stack.push_back({.node_idx = 0U,
                   .start = 0U,
                   .count = static_cast<std::uint32_t>(rt_scene.prims.size())});

  while (!stack.empty()) {
    const BuildTask task = stack.back();
    stack.pop_back();

    Aabb node_box;
    Aabb centroid_box;
    for (std::uint32_t idx = 0U; idx < task.count; ++idx) {
      const auto &prim = rt_scene.prims[task.start + idx];
      node_box.expand(prim.bounds);
      centroid_box.expand(prim.bounds.centroid());
    }
    rt_scene.nodes[task.node_idx].bounds = node_box;

    if (task.count <= 4U) {
      rt_scene.nodes[task.node_idx].left_or_first = task.start;
      rt_scene.nodes[task.node_idx].count = task.count;
      continue;
    }

    const Vec3f extent = centroid_box.bmax - centroid_box.bmin;
    int split_axis = 0;
    if (extent.y() > extent.x() && extent.y() >= extent.z()) {
      split_axis = 1;
    } else if (extent.z() > extent.x() && extent.z() > extent.y()) {
      split_axis = 2;
    }
    const auto axis_val = [split_axis](const Vec3f &vec) {
      if (split_axis == 0) {
        return vec.x();
      }
      if (split_axis == 1) {
        return vec.y();
      }
      return vec.z();
    };
    const float split_pos = 0.5F * (axis_val(centroid_box.bmin) + axis_val(centroid_box.bmax));
    const auto begin_it = rt_scene.prims.begin() + static_cast<std::ptrdiff_t>(task.start);
    const auto end_it = begin_it + static_cast<std::ptrdiff_t>(task.count);
    const auto mid_it = std::partition(begin_it, end_it, [&](const PrimRef &prim) {
      return axis_val(prim.bounds.centroid()) < split_pos;
    });
    auto left_count = static_cast<std::uint32_t>(mid_it - begin_it);
    if (left_count == 0U || left_count == task.count) {
      left_count = task.count / 2U;
    }

    const auto left_idx = static_cast<std::uint32_t>(rt_scene.nodes.size());
    rt_scene.nodes.emplace_back();
    rt_scene.nodes.emplace_back();
    rt_scene.nodes[task.node_idx].left_or_first = left_idx;
    rt_scene.nodes[task.node_idx].count = 0U;

    stack.push_back({.node_idx = left_idx + 1U,
                     .start = task.start + left_count,
                     .count = task.count - left_count});
    stack.push_back({.node_idx = left_idx, .start = task.start, .count = left_count});
  }
}

void intersectSphere(const RtSphere &sph, const Ray &ray, HitRecord &rec) noexcept {
  const Vec3f oc_vec = ray.origin - sph.center;
  const float half_b = math::dot(oc_vec, ray.dir);
  const float c_val = math::dot(oc_vec, oc_vec) - (sph.radius * sph.radius);
  const float disc = (half_b * half_b) - c_val;
  if (disc < 0.0F) {
    return;
  }
  const float t_hit = -half_b - std::sqrt(disc);
  if (t_hit <= 1e-4F || t_hit >= rec.dist) {
    return;
  }
  rec.dist = t_hit;
  rec.point = ray.origin + (ray.dir * t_hit);
  rec.normal = (rec.point - sph.center) * (1.0F / sph.radius);
  rec.albedo = sph.color;
  rec.hit = true;
}

void intersectCylinder(const RtCylinder &cyl, const Ray &ray, HitRecord &rec) noexcept {
  const Vec3f oc_vec = ray.origin - cyl.start;
  const float d_dot_a = math::dot(ray.dir, cyl.axis);
  const float oc_dot_a = math::dot(oc_vec, cyl.axis);
  const Vec3f d_perp = ray.dir - (cyl.axis * d_dot_a);
  const Vec3f oc_perp = oc_vec - (cyl.axis * oc_dot_a);

  const float quad_a = math::dot(d_perp, d_perp);
  if (quad_a <= 1e-8F) {
    return;
  }
  const float half_b = math::dot(d_perp, oc_perp);
  const float quad_c = math::dot(oc_perp, oc_perp) - (cyl.radius * cyl.radius);
  const float disc = (half_b * half_b) - (quad_a * quad_c);
  if (disc < 0.0F) {
    return;
  }
  const float t_hit = (-half_b - std::sqrt(disc)) / quad_a;
  if (t_hit <= 1e-4F || t_hit >= rec.dist) {
    return;
  }
  const float proj = oc_dot_a + (t_hit * d_dot_a);
  if (proj < 0.0F || proj > cyl.length) {
    return;
  }
  rec.dist = t_hit;
  rec.point = ray.origin + (ray.dir * t_hit);
  const Vec3f axis_pt = cyl.start + (cyl.axis * proj);
  rec.normal = (rec.point - axis_pt) * (1.0F / cyl.radius);
  rec.albedo = (proj <= cyl.length * cyl.split_ratio) ? cyl.color_start : cyl.color_end;
  rec.hit = true;
}

void intersectTriangle(const RtTriangle &tri, const Ray &ray, HitRecord &rec) noexcept {
  const Vec3f edge1 = tri.v1 - tri.v0;
  const Vec3f edge2 = tri.v2 - tri.v0;
  const Vec3f p_vec = math::cross(ray.dir, edge2);
  const float det = math::dot(edge1, p_vec);
  if (std::abs(det) <= 1e-7F) {
    return;
  }
  const float inv_det = 1.0F / det;
  const Vec3f t_vec = ray.origin - tri.v0;
  const float bary_u = math::dot(t_vec, p_vec) * inv_det;
  if (bary_u < 0.0F || bary_u > 1.0F) {
    return;
  }
  const Vec3f q_vec = math::cross(t_vec, edge1);
  const float bary_v = math::dot(ray.dir, q_vec) * inv_det;
  if (bary_v < 0.0F || bary_u + bary_v > 1.0F) {
    return;
  }
  const float t_hit = math::dot(edge2, q_vec) * inv_det;
  if (t_hit <= 1e-4F || t_hit >= rec.dist) {
    return;
  }
  rec.dist = t_hit;
  rec.point = ray.origin + (ray.dir * t_hit);
  const float bary_w = 1.0F - bary_u - bary_v;
  Vec3f norm = (tri.n0 * bary_w) + (tri.n1 * bary_u) + (tri.n2 * bary_v);
  const float n_len = math::norm(norm);
  if (n_len > 1e-6F) {
    norm = norm * (1.0F / n_len);
  }
  if (math::dot(norm, ray.dir) > 0.0F) {
    norm = norm * -1.0F;
  }
  rec.normal = norm;
  rec.albedo = tri.color;
  rec.hit = true;
}

[[nodiscard]] HitRecord traceClosestHit(const RtScene &rt_scene, const Ray &ray,
                                        float max_dist = std::numeric_limits<float>::max()) noexcept {
  HitRecord rec;
  rec.dist = max_dist;
  if (rt_scene.nodes.empty()) {
    return rec;
  }

  std::array<std::uint32_t, 64> stack{};
  std::size_t top = 0U;
  stack.at(top++) = 0U;

  while (top > 0U) {
    const auto &node = rt_scene.nodes[stack.at(--top)];
    if (!intersectAabb(node.bounds, ray, rec.dist)) {
      continue;
    }
    if (node.count > 0U) {
      for (std::uint32_t idx = 0U; idx < node.count; ++idx) {
        const auto &prim = rt_scene.prims[node.left_or_first + idx];
        if (prim.kind == PrimKind::Sphere) {
          intersectSphere(rt_scene.spheres[prim.index], ray, rec);
        } else if (prim.kind == PrimKind::Cylinder) {
          intersectCylinder(rt_scene.cylinders[prim.index], ray, rec);
        } else {
          intersectTriangle(rt_scene.triangles[prim.index], ray, rec);
        }
      }
    } else if (top + 2U <= stack.size()) {
      stack.at(top++) = node.left_or_first;
      stack.at(top++) = node.left_or_first + 1U;
    }
  }
  return rec;
}

[[nodiscard]] bool traceAnyHit(const RtScene &rt_scene, const Ray &ray, float max_dist) noexcept {
  return traceClosestHit(rt_scene, ray, max_dist).hit;
}

[[nodiscard]] std::uint32_t hashU32(std::uint32_t state) noexcept {
  state ^= state >> 16U;
  state *= 0x7feb352dU;
  state ^= state >> 15U;
  state *= 0x846ca68bU;
  state ^= state >> 16U;
  return state;
}

[[nodiscard]] float nextRand01(std::uint32_t &rng) noexcept {
  rng = hashU32(rng + 0x9e3779b9U);
  return static_cast<float>(rng & 0x00FFFFFFU) * (1.0F / 16777216.0F);
}

[[nodiscard]] Vec3f sampleCosineHemisphere(const Vec3f &normal, std::uint32_t &rng) {
  const float rand1 = nextRand01(rng);
  const float rand2 = nextRand01(rng);
  const float rad = std::sqrt(rand1);
  const float phi = 2.0F * std::numbers::pi_v<float> * rand2;
  const float loc_x = rad * std::cos(phi);
  const float loc_y = rad * std::sin(phi);
  const float loc_z = std::sqrt(std::max(0.0F, 1.0F - rand1));

  const Vec3f ref = (std::abs(normal.x()) < 0.8F) ? Vec3f{1.0F, 0.0F, 0.0F} : Vec3f{0.0F, 1.0F, 0.0F};
  const Vec3f tan_u = math::normalize(math::cross(normal, ref));
  const Vec3f tan_v = math::cross(normal, tan_u);
  return math::normalize((tan_u * loc_x) + (tan_v * loc_y) + (normal * loc_z));
}

[[nodiscard]] Vec3f shadePrimaryHit(const RtScene &rt_scene, const HitRecord &hit,
                                    const Vec3f &view_dir, const Vec3f &key_dir,
                                    const PublicationRenderParams &params, std::uint32_t &rng) {
  const Vec3f bias_origin = hit.point + (hit.normal * 1e-3F);

  // 1. Ray-traced cosine-weighted hemisphere Ambient Occlusion
  float ao_vis = 1.0F;
  if (params.ao_samples > 0U && params.ao_strength > 1e-4F) {
    std::uint32_t unoccluded = 0U;
    for (std::uint32_t sample = 0U; sample < params.ao_samples; ++sample) {
      const Vec3f ao_dir = sampleCosineHemisphere(hit.normal, rng);
      if (!traceAnyHit(rt_scene, makeRay(bias_origin, ao_dir), params.ao_radius)) {
        ++unoccluded;
      }
    }
    const float raw_vis = static_cast<float>(unoccluded) / static_cast<float>(params.ao_samples);
    ao_vis = (1.0F - params.ao_strength) + (params.ao_strength * raw_vis);
  }

  // 2. Soft area-light shadow ray toward key light
  const float cone_rad = std::tan(params.soft_shadow_angle_deg * (std::numbers::pi_v<float> / 180.0F));
  const Vec3f jitter = sampleCosineHemisphere(key_dir, rng) * cone_rad;
  const Vec3f shadow_dir = math::normalize(key_dir + jitter);
  const float ndotl = std::max(0.0F, math::dot(hit.normal, shadow_dir));
  const bool in_shadow = (ndotl > 1e-4F) &&
                         traceAnyHit(rt_scene, makeRay(bias_origin, shadow_dir), 1e4F);

  // 3. Direct PBR (Lambertian diffuse + GGX-like Blinn specular) + sky ambient
  const Vec3f half_v = math::normalize(shadow_dir + view_dir);
  const float ndoth = std::max(0.0F, math::dot(hit.normal, half_v));
  const float spec_exp = std::max(4.0F, 2.0F / std::max(params.roughness * params.roughness, 0.01F));
  const float spec_val = std::pow(ndoth, spec_exp) * (0.25F + (0.75F * params.metallic));
  const float direct_vis = in_shadow ? 0.0F : 1.0F;

  const Vec3f diffuse = hit.albedo * ((params.ambient_intensity * ao_vis) +
                                      (params.key_light_intensity * ndotl * direct_vis *
                                       (1.0F - (0.5F * params.metallic))));
  const Vec3f spec_tint = (hit.albedo * params.metallic) +
                          (Vec3f{1.0F, 1.0F, 1.0F} * (1.0F - params.metallic));
  const Vec3f specular = spec_tint * (spec_val * params.key_light_intensity * direct_vis);
  return diffuse + specular;
}

struct CameraBasis {
  Vec3f eye;
  Vec3f right;
  Vec3f up_vec;
  Vec3f forward;
  float half_h{1.0F};
  float half_w{1.0F};
  float focus_dist{10.0F};
  bool is_ortho{false};
};

[[nodiscard]] CameraBasis buildCameraBasis(const Camera3D &camera, std::uint32_t width,
                                           std::uint32_t height,
                                           const PublicationRenderParams &params) noexcept {
  const Vec3f eye = camera.eyePosition();
  const auto view_d = camera.viewMatrix().data();
  const Vec3f right{view_d[0], view_d[4], view_d[8]};
  const Vec3f up_vec{view_d[1], view_d[5], view_d[9]};
  const Vec3f forward{-view_d[2], -view_d[6], -view_d[10]};
  const float aspect = static_cast<float>(width) / static_cast<float>(std::max(height, 1U));
  const float fov_rad = camera.fov() * (std::numbers::pi_v<float> / 180.0F);
  const float focus_dist =
      (params.dof_focus_distance > 1e-4F) ? params.dof_focus_distance : camera.distance();
  const float half_h =
      camera.isOrthographic() ? (camera.distance() * std::tan(0.5F * fov_rad))
                              : (focus_dist * std::tan(0.5F * fov_rad));
  return CameraBasis{
      .eye = eye,
      .right = right,
      .up_vec = up_vec,
      .forward = forward,
      .half_h = half_h,
      .half_w = half_h * aspect,
      .focus_dist = focus_dist,
      .is_ortho = camera.isOrthographic(),
  };
}

[[nodiscard]] Ray generateCameraRay(const CameraBasis &cam, float ndc_x, float ndc_y,
                                    float dof_aperture, std::uint32_t &rng) noexcept {
  if (cam.is_ortho) {
    const Vec3f orig =
        cam.eye + (cam.right * (ndc_x * cam.half_w)) + (cam.up_vec * (ndc_y * cam.half_h));
    return makeRay(orig, cam.forward);
  }
  const Vec3f focus_pt = cam.eye + (cam.forward * cam.focus_dist) +
                         (cam.right * (ndc_x * cam.half_w)) + (cam.up_vec * (ndc_y * cam.half_h));
  Vec3f orig = cam.eye;
  if (dof_aperture > 1e-5F) {
    const float rad = dof_aperture * std::sqrt(nextRand01(rng));
    const float ang = 2.0F * std::numbers::pi_v<float> * nextRand01(rng);
    orig = orig + (cam.right * (rad * std::cos(ang))) + (cam.up_vec * (rad * std::sin(ang)));
  }
  return makeRay(orig, focus_pt - orig);
}

[[nodiscard]] std::uint8_t linearToSrgbByte(float lin) noexcept {
  const float mapped = std::pow(std::clamp(lin, 0.0F, 1.0F), 1.0F / 2.2F);
  return static_cast<std::uint8_t>(std::clamp(std::lround(mapped * 255.0F), 0L, 255L));
}

struct RenderKernelContext {
  const RtScene *rt_scene{nullptr};
  CameraBasis cam{};
  Vec3f key_dir{0.0F, 0.0F, 1.0F};
  Vec3f bg_lin{1.0F, 1.0F, 1.0F};
  PublicationRenderParams params{};
  std::uint32_t width{1U};
  std::uint32_t height{1U};
  std::uint32_t spp{1U};
  float inv_w{1.0F};
  float inv_h{1.0F};
  float inv_spp{1.0F};
};

[[nodiscard]] bool renderSinglePixel(const RenderKernelContext &ctx, std::uint32_t px_i,
                                     std::uint32_t py_i, std::vector<std::uint8_t> &rgba) {
  std::uint32_t rng = hashU32((py_i * 73856093U) ^ (px_i * 19349663U) ^ 0xA511E9B3U);
  Vec3f accum{0.0F, 0.0F, 0.0F};
  bool any_hit = false;

  for (std::uint32_t sample = 0U; sample < ctx.spp; ++sample) {
    const float jx_f = (ctx.spp > 1U) ? nextRand01(rng) : 0.5F;
    const float jy_f = (ctx.spp > 1U) ? nextRand01(rng) : 0.5F;
    const float ndc_x = (2.0F * ((static_cast<float>(px_i) + jx_f) * ctx.inv_w)) - 1.0F;
    const float ndc_y = 1.0F - (2.0F * ((static_cast<float>(py_i) + jy_f) * ctx.inv_h));
    const Ray ray = generateCameraRay(ctx.cam, ndc_x, ndc_y, ctx.params.dof_aperture, rng);
    const HitRecord hit = traceClosestHit(*ctx.rt_scene, ray);

    if (!hit.hit) {
      accum = accum + ctx.bg_lin;
      continue;
    }
    any_hit = true;
    Vec3f rad = shadePrimaryHit(*ctx.rt_scene, hit, ray.dir * -1.0F, ctx.key_dir, ctx.params, rng);
    if (ctx.params.max_bounces > 0U && ctx.params.metallic > 0.05F) {
      const Vec3f refl = ray.dir - (hit.normal * (2.0F * math::dot(ray.dir, hit.normal)));
      const HitRecord bounce =
          traceClosestHit(*ctx.rt_scene, makeRay(hit.point + (hit.normal * 1e-3F), refl));
      if (bounce.hit) {
        rad = rad + (bounce.albedo * (0.25F * ctx.params.metallic));
      }
    }
    accum = accum + rad;
  }

  const std::size_t off =
      ((static_cast<std::size_t>(py_i) * static_cast<std::size_t>(ctx.width)) + px_i) * 4U;
  rgba[off + 0U] = linearToSrgbByte(accum.x() * ctx.inv_spp);
  rgba[off + 1U] = linearToSrgbByte(accum.y() * ctx.inv_spp);
  rgba[off + 2U] = linearToSrgbByte(accum.z() * ctx.inv_spp);
  rgba[off + 3U] = any_hit ? 255U : ctx.params.background_color.a;
  return any_hit;
}

} // namespace

PublicationRenderResult PublicationRayTracer::render(const Scene3D &scene, const Camera3D &camera,
                                                     std::uint32_t width, std::uint32_t height,
                                                     PublicationRenderParams params) {
  PublicationRenderResult result;
  result.width = width;
  result.height = height;
  if (width == 0U || height == 0U) {
    return result;
  }

  const std::uint32_t spp = std::max(params.samples_per_pixel, 1U);
  result.samples_accumulated = spp;
  result.rgba_pixels.assign(static_cast<std::size_t>(width) * static_cast<std::size_t>(height) * 4U,
                            255U);

  RtScene rt_scene;
  buildScenePrimitives(scene, params, rt_scene);
  buildIterativeBvh(rt_scene);

  const RenderKernelContext ctx{
      .rt_scene = &rt_scene,
      .cam = buildCameraBasis(camera, width, height, params),
      .key_dir = math::normalize(
          Vec3f{params.key_light_dir[0], params.key_light_dir[1], params.key_light_dir[2]}),
      .bg_lin = rgbaToLinear(params.background_color),
      .params = params,
      .width = width,
      .height = height,
      .spp = spp,
      .inv_w = 1.0F / static_cast<float>(width),
      .inv_h = 1.0F / static_cast<float>(height),
      .inv_spp = 1.0F / static_cast<float>(spp),
  };

  std::atomic<std::size_t> hit_pixels{0U};
  tbb::parallel_for(tbb::blocked_range<std::uint32_t>(0U, height, 4U),
                    [&](const tbb::blocked_range<std::uint32_t> &rows) {
                      std::size_t local_hits = 0U;
                      for (std::uint32_t py_i = rows.begin(); py_i < rows.end(); ++py_i) {
                        for (std::uint32_t px_i = 0U; px_i < width; ++px_i) {
                          if (renderSinglePixel(ctx, px_i, py_i, result.rgba_pixels)) {
                            ++local_hits;
                          }
                        }
                      }
                      hit_pixels.fetch_add(local_hits, std::memory_order_relaxed);
                    });

  const auto total_pixels = static_cast<double>(width) * static_cast<double>(height);
  result.hit_fraction = static_cast<double>(hit_pixels.load()) / total_pixels;
  return result;
}

} // namespace correlation::render3d
