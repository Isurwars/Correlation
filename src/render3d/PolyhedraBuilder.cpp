/**
 * @file PolyhedraBuilder.cpp
 * @brief Implementation of convex hull coordination polyhedra builder.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/PolyhedraBuilder.hpp"
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace correlation::render3d {

namespace {

constexpr std::size_t K_MAX_ATOMS_FOR_POLYHEDRA = 4096;
constexpr float K_PLANE_EPS = 1e-4F;

[[nodiscard]] math::Vector3<float> minimumImageDelta(const math::Vector3<float> &raw_delta,
                                                     const Scene3D &scene) noexcept {
  if (!scene.hasLattice()) {
    return raw_delta;
  }
  const math::Vector3<real_t> delta_real(raw_delta.x(), raw_delta.y(), raw_delta.z());
  math::Vector3<real_t> frac = scene.inverseLatticeVectors() * delta_real;
  frac.x() -= std::round(frac.x());
  frac.y() -= std::round(frac.y());
  frac.z() -= std::round(frac.z());
  const math::Vector3<real_t> cart = scene.latticeVectors() * frac;
  const math::Vector3<float> cart_f(cart);
  return cart_f;
}

[[nodiscard]] bool isHullFace(const std::vector<math::Vector3<float>> &pts, std::size_t idx_a,
                              std::size_t idx_b, std::size_t idx_c,
                              math::Vector3<float> &out_normal, bool &out_flip_winding) noexcept {
  const auto edge1 = pts[idx_b] - pts[idx_a];
  const auto edge2 = pts[idx_c] - pts[idx_a];
  const auto cross_vec = math::cross(edge1, edge2);
  const float area2 = math::norm(cross_vec);
  if (area2 < 1e-5F) {
    return false;
  }
  const auto unit_n = cross_vec * (1.0F / area2);

  bool has_pos = false;
  bool has_neg = false;
  for (std::size_t idx = 0; idx < pts.size(); ++idx) {
    if (idx == idx_a || idx == idx_b || idx == idx_c) {
      continue;
    }
    const float signed_dist = math::dot(pts[idx] - pts[idx_a], unit_n);
    if (signed_dist > K_PLANE_EPS) {
      has_pos = true;
    } else if (signed_dist < -K_PLANE_EPS) {
      has_neg = true;
    }
    if (has_pos && has_neg) {
      return false;
    }
  }
  // If all other points lie on the positive side, flip normal to point outward.
  out_flip_winding = has_pos;
  out_normal = has_pos ? (unit_n * -1.0F) : unit_n;
  return true;
}

void appendConvexHullFaces(const std::vector<math::Vector3<float>> &pts, RgbaColor tint,
                           std::vector<PolyhedronFace> &out_faces) {
  const std::size_t num_pts = pts.size();
  for (std::size_t idx_a = 0; idx_a < num_pts; ++idx_a) {
    for (std::size_t idx_b = idx_a + 1; idx_b < num_pts; ++idx_b) {
      for (std::size_t idx_c = idx_b + 1; idx_c < num_pts; ++idx_c) {
        math::Vector3<float> normal{};
        bool flip = false;
        if (!isHullFace(pts, idx_a, idx_b, idx_c, normal, flip)) {
          continue;
        }
        const std::array<math::Vector3<float>, 3> verts =
            flip ? std::array<math::Vector3<float>, 3>{pts[idx_a], pts[idx_c], pts[idx_b]}
                 : std::array<math::Vector3<float>, 3>{pts[idx_a], pts[idx_b], pts[idx_c]};
        out_faces.push_back(PolyhedronFace{
            .vertices = verts,
            .normal = normal,
            .color = tint,
        });
      }
    }
  }
}

} // namespace

std::vector<PolyhedronFace> buildCoordinationPolyhedra(const Scene3D &scene,
                                                       const PolyhedraConfig &config) {
  std::vector<PolyhedronFace> faces;
  const auto &atoms = scene.atoms();
  if (atoms.size() < 4 || atoms.size() > K_MAX_ATOMS_FOR_POLYHEDRA) {
    return faces;
  }

  const auto cutoff_scale = static_cast<float>(config.bond_cutoff_scale);
  std::vector<math::Vector3<float>> neighbor_positions;
  neighbor_positions.reserve(16);

  for (std::size_t center_idx = 0; center_idx < atoms.size(); ++center_idx) {
    const auto &center = atoms[center_idx];
    if (center.dim_factor <= 0.0F) {
      continue;
    }
    neighbor_positions.clear();
    for (std::size_t other_idx = 0; other_idx < atoms.size(); ++other_idx) {
      if (other_idx == center_idx || atoms[other_idx].dim_factor <= 0.0F) {
        continue;
      }
      const auto delta = minimumImageDelta(atoms[other_idx].position - center.position, scene);
      const float cutoff =
          (center.covalent_radius + atoms[other_idx].covalent_radius) * cutoff_scale;
      const float dist = math::norm(delta);
      if (dist > 0.01F && dist <= cutoff) {
        neighbor_positions.push_back(center.position + delta);
      }
    }

    if (neighbor_positions.size() < config.min_coordination ||
        neighbor_positions.size() > config.max_coordination) {
      continue;
    }

    const RgbaColor tint{
        .r = center.color.r,
        .g = center.color.g,
        .b = center.color.b,
        .a = config.face_alpha,
    };
    appendConvexHullFaces(neighbor_positions, tint, faces);
  }
  return faces;
}

} // namespace correlation::render3d
