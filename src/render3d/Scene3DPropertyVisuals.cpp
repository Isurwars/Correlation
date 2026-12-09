/**
 * @file Scene3DPropertyVisuals.cpp
 * @brief Per-atom property colormapping, vector arrow tessellation, and property overrides.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/Scene3D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace correlation::render3d {

void Scene3D::applyPropertyColoring(const core::PropertyColumn &column,
                                    std::span<const RgbaColor, 256> lut,
                                    const PropertyColoringOptions &opts) {
  if (atoms_.empty() || column.rowCount() < atoms_.size()) {
    return;
  }

  std::vector<float> scalars;
  column.extractScalarValues(scalars, opts.component);

  float low = opts.min_val;
  float high = opts.max_val;
  if (low >= high) {
    const auto [min_it, max_it] = std::minmax_element(
        scalars.begin(), scalars.begin() + static_cast<std::ptrdiff_t>(atoms_.size()));
    low = *min_it;
    high = *max_it;
  }

  const float span = high - low;
  const float inv_span = (span > 1e-12F) ? (1.0F / span) : 0.0F;
  const float alpha_scale = std::clamp(opts.halo_intensity, 0.0F, 1.0F);

  for (std::size_t idx = 0U; idx < atoms_.size(); ++idx) {
    const float norm = std::clamp((scalars[idx] - low) * inv_span, 0.0F, 1.0F);
    const auto lut_idx = static_cast<std::size_t>(std::lround(norm * 255.0F));
    RgbaColor mapped = lut[std::min<std::size_t>(lut_idx, 255U)];
    if (opts.apply_to_halos) {
      mapped.a = static_cast<std::uint8_t>(std::lround(static_cast<float>(mapped.a) * alpha_scale));
      atoms_[idx].halo_color = mapped;
    } else {
      atoms_[idx].color = mapped;
    }
  }
}

void MeshInstance::computeSmoothNormals() noexcept {
  for (auto &vert : vertices) {
    vert.normal = math::Vector3<float>{0.0F, 0.0F, 0.0F};
  }
  const std::size_t tri_count = indices.size() / 3U;
  for (std::size_t tri = 0U; tri < tri_count; ++tri) {
    const std::uint32_t idx0 = indices[tri * 3U];
    const std::uint32_t idx1 = indices[(tri * 3U) + 1U];
    const std::uint32_t idx2 = indices[(tri * 3U) + 2U];
    if (idx0 >= vertices.size() || idx1 >= vertices.size() || idx2 >= vertices.size()) {
      continue;
    }
    const math::Vector3<float> edge1 = vertices[idx1].position - vertices[idx0].position;
    const math::Vector3<float> edge2 = vertices[idx2].position - vertices[idx0].position;
    const math::Vector3<float> face_normal = math::cross(edge1, edge2);
    vertices[idx0].normal = vertices[idx0].normal + face_normal;
    vertices[idx1].normal = vertices[idx1].normal + face_normal;
    vertices[idx2].normal = vertices[idx2].normal + face_normal;
  }
  for (auto &vert : vertices) {
    const float len = math::norm(vert.normal);
    if (len > 1e-8F) {
      vert.normal = vert.normal * (1.0F / len);
    } else {
      vert.normal = math::Vector3<float>{0.0F, 1.0F, 0.0F};
    }
  }
}

bool SlicePlaneConfig::isPointVisible(const math::Vector3<float> &point) const noexcept {
  if (!enabled) {
    return true;
  }
  const float norm_len = math::norm(normal);
  if (norm_len <= 1e-8F) {
    return true;
  }
  const math::Vector3<float> unit_n = normal * (1.0F / norm_len);
  const float signed_dist = math::dot(unit_n, point) - offset;
  const bool inside =
      (slab_width > 0.0F) ? (std::abs(signed_dist) <= (0.5F * slab_width)) : (signed_dist >= 0.0F);
  return invert ? !inside : inside;
}

SlicePlaneConfig SlicePlaneConfig::fromMillerIndices(std::array<int, 3> miller_hkl,
                                                     const math::Matrix3<real_t> &inv_lattice,
                                                     float offset, float slab_width,
                                                     bool invert) noexcept {
  // Reciprocal plane normal n = (A^-1)^T * [h, k, l]^T
  const auto h_val = static_cast<real_t>(miller_hkl[0]);
  const auto k_val = static_cast<real_t>(miller_hkl[1]);
  const auto l_val = static_cast<real_t>(miller_hkl[2]);
  const math::Vector3<real_t> rec_real{
      (inv_lattice[0][0] * h_val) + (inv_lattice[1][0] * k_val) + (inv_lattice[2][0] * l_val),
      (inv_lattice[0][1] * h_val) + (inv_lattice[1][1] * k_val) + (inv_lattice[2][1] * l_val),
      (inv_lattice[0][2] * h_val) + (inv_lattice[1][2] * k_val) + (inv_lattice[2][2] * l_val),
  };
  math::Vector3<float> rec_n(rec_real);
  const float len = math::norm(rec_n);
  if (len > 1e-8F) {
    rec_n = rec_n * (1.0F / len);
  } else {
    rec_n = math::Vector3<float>{0.0F, 0.0F, 1.0F};
  }
  return SlicePlaneConfig{
      .enabled = true,
      .normal = rec_n,
      .offset = offset,
      .slab_width = slab_width,
      .invert = invert,
  };
}

namespace {

struct ArrowTessellationFrame {
  math::Vector3<float> axis;
  math::Vector3<float> basis_u;
  math::Vector3<float> basis_v;
  RgbaColor color;
  std::uint32_t segments{10U};
};

void buildOrthonormalBasis(const math::Vector3<float> &axis, math::Vector3<float> &basis_u,
                           math::Vector3<float> &basis_v) noexcept {
  const math::Vector3<float> helper = (std::abs(axis.x()) < 0.9F)
                                          ? math::Vector3<float>{1.0F, 0.0F, 0.0F}
                                          : math::Vector3<float>{0.0F, 1.0F, 0.0F};
  basis_u = math::cross(axis, helper);
  const float u_len = math::norm(basis_u);
  if (u_len > 1e-8F) {
    basis_u = basis_u * (1.0F / u_len);
  }
  basis_v = math::cross(axis, basis_u);
}

void appendCylinderRing(const math::Vector3<float> &p_start, const math::Vector3<float> &p_end,
                        float radius, const ArrowTessellationFrame &frame,
                        std::vector<MeshVertex> &out_vertices,
                        std::vector<std::uint32_t> &out_indices) {
  const auto base_idx = static_cast<std::uint32_t>(out_vertices.size());
  constexpr float K_TWO_PI = 6.2831853071795864769F;
  for (std::uint32_t seg = 0U; seg < frame.segments; ++seg) {
    const float angle = (K_TWO_PI * static_cast<float>(seg)) / static_cast<float>(frame.segments);
    const math::Vector3<float> radial =
        (frame.basis_u * std::cos(angle)) + (frame.basis_v * std::sin(angle));
    const math::Vector3<float> offset = radial * radius;
    out_vertices.push_back(
        MeshVertex{.position = p_start + offset, .normal = radial, .color = frame.color});
    out_vertices.push_back(
        MeshVertex{.position = p_end + offset, .normal = radial, .color = frame.color});
  }
  for (std::uint32_t seg = 0U; seg < frame.segments; ++seg) {
    const std::uint32_t next_seg = (seg + 1U) % frame.segments;
    const std::uint32_t idx0 = base_idx + (seg * 2U);
    const std::uint32_t idx1 = idx0 + 1U;
    const std::uint32_t idx2 = base_idx + (next_seg * 2U);
    const std::uint32_t idx3 = idx2 + 1U;
    out_indices.insert(out_indices.end(), {idx0, idx2, idx1, idx1, idx2, idx3});
  }
}

void appendConeHead(const math::Vector3<float> &base_center, const math::Vector3<float> &tip,
                    float head_radius, float head_len, const ArrowTessellationFrame &frame,
                    std::vector<MeshVertex> &out_vertices,
                    std::vector<std::uint32_t> &out_indices) {
  const auto tip_idx = static_cast<std::uint32_t>(out_vertices.size());
  out_vertices.push_back(MeshVertex{.position = tip, .normal = frame.axis, .color = frame.color});
  const auto ring_start = static_cast<std::uint32_t>(out_vertices.size());
  const float slope = head_radius / std::max(head_len, 1e-6F);
  constexpr float K_TWO_PI = 6.2831853071795864769F;
  for (std::uint32_t seg = 0U; seg < frame.segments; ++seg) {
    const float angle = (K_TWO_PI * static_cast<float>(seg)) / static_cast<float>(frame.segments);
    const math::Vector3<float> radial =
        (frame.basis_u * std::cos(angle)) + (frame.basis_v * std::sin(angle));
    math::Vector3<float> cone_n = radial + (frame.axis * slope);
    const float n_len = math::norm(cone_n);
    if (n_len > 1e-8F) {
      cone_n = cone_n * (1.0F / n_len);
    }
    out_vertices.push_back(MeshVertex{
        .position = base_center + (radial * head_radius), .normal = cone_n, .color = frame.color});
  }
  for (std::uint32_t seg = 0U; seg < frame.segments; ++seg) {
    const std::uint32_t next_seg = (seg + 1U) % frame.segments;
    out_indices.insert(out_indices.end(), {ring_start + seg, ring_start + next_seg, tip_idx});
  }
}

} // namespace

void tessellateArrowGlyph(const ArrowInstance &arrow, std::vector<MeshVertex> &out_vertices,
                          std::vector<std::uint32_t> &out_indices, std::uint32_t radial_segments) {
  const float total_len = math::norm(arrow.vector);
  if (total_len <= 1e-6F || arrow.shaft_radius <= 1e-6F) {
    return;
  }
  const math::Vector3<float> axis = arrow.vector * (1.0F / total_len);
  ArrowTessellationFrame frame{
      .axis = axis,
      .basis_u = {},
      .basis_v = {},
      .color = arrow.color,
      .segments = std::max<std::uint32_t>(radial_segments, 4U),
  };
  buildOrthonormalBasis(axis, frame.basis_u, frame.basis_v);

  const bool has_head = (arrow.head_radius > 1e-6F) && (arrow.head_length_ratio > 1e-4F);
  const float head_ratio = has_head ? std::clamp(arrow.head_length_ratio, 0.05F, 0.80F) : 0.0F;
  const float shaft_len = total_len * (1.0F - head_ratio);
  const math::Vector3<float> shaft_end = arrow.origin + (axis * shaft_len);
  const math::Vector3<float> tip = arrow.origin + arrow.vector;

  if (shaft_len > 1e-6F) {
    appendCylinderRing(arrow.origin, shaft_end, arrow.shaft_radius, frame, out_vertices,
                       out_indices);
  }
  if (has_head) {
    appendConeHead(shaft_end, tip, arrow.head_radius, total_len - shaft_len, frame, out_vertices,
                   out_indices);
  }
}

void Scene3D::buildArrowsFromProperty(const core::PropertyColumn &vec3_column,
                                      const ArrowBuildOptions &opts) {
  arrows_.clear();
  if (atoms_.empty() || vec3_column.type() != core::PropertyType::Vec3f ||
      vec3_column.rowCount() < atoms_.size()) {
    return;
  }
  const auto data = vec3_column.asFloat32();
  arrows_.reserve(atoms_.size());
  for (std::size_t idx = 0U; idx < atoms_.size(); ++idx) {
    const std::size_t base = idx * 3U;
    const math::Vector3<float> vec{data[base] * opts.scale, data[base + 1U] * opts.scale,
                                   data[base + 2U] * opts.scale};
    if (math::norm(vec) <= 1e-6F) {
      continue;
    }
    arrows_.push_back(ArrowInstance{
        .origin = atoms_[idx].position,
        .vector = vec,
        .shaft_radius = opts.shaft_radius,
        .head_radius = opts.head_radius,
        .head_length_ratio = opts.head_length_ratio,
        .color = opts.color,
    });
  }
}

namespace {

[[nodiscard]] uint8_t normalizedToByte(double val) noexcept {
  return static_cast<uint8_t>(std::clamp(std::lround(val * 255.0), 0L, 255L));
}

void applyScalarRadiusOverride(const core::PropertyColumn &col, std::vector<AtomInstance> &atoms) {
  const std::size_t n_atoms = atoms.size();
  if (col.type() == core::PropertyType::Float32) {
    const auto vals = col.asFloat32();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      if (vals[idx] > 1e-4F) {
        atoms[idx].radius = vals[idx];
      }
    }
  } else if (col.type() == core::PropertyType::Float64) {
    const auto vals = col.asFloat64();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      if (vals[idx] > 1e-4) {
        atoms[idx].radius = static_cast<float>(vals[idx]);
      }
    }
  }
}

void applyScalarTransparencyOverride(const core::PropertyColumn &col,
                                     std::vector<AtomInstance> &atoms) {
  const std::size_t n_atoms = atoms.size();
  if (col.type() == core::PropertyType::Float32) {
    const auto vals = col.asFloat32();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      atoms[idx].color.a =
          normalizedToByte(1.0 - std::clamp(static_cast<double>(vals[idx]), 0.0, 1.0));
    }
  } else if (col.type() == core::PropertyType::Float64) {
    const auto vals = col.asFloat64();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      atoms[idx].color.a = normalizedToByte(1.0 - std::clamp(vals[idx], 0.0, 1.0));
    }
  }
}

} // namespace

void Scene3D::applyPropertyOverrides(const core::Cell &cell) {
  const auto &props = cell.properties();
  const std::size_t n_atoms = atoms_.size();
  if (n_atoms == 0U || props.empty()) {
    return;
  }

  if (const auto *color_col = props.find("Color"); color_col != nullptr &&
                                                   color_col->type() == core::PropertyType::Vec3f &&
                                                   color_col->rowCount() >= n_atoms) {
    const auto rgb = color_col->asFloat32();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      atoms_[idx].color.r = normalizedToByte(static_cast<double>(rgb[(idx * 3U) + 0U]));
      atoms_[idx].color.g = normalizedToByte(static_cast<double>(rgb[(idx * 3U) + 1U]));
      atoms_[idx].color.b = normalizedToByte(static_cast<double>(rgb[(idx * 3U) + 2U]));
    }
  }

  if (const auto *rad_col = props.find("Radius");
      rad_col != nullptr && rad_col->rowCount() >= n_atoms) {
    applyScalarRadiusOverride(*rad_col, atoms_);
  }

  if (const auto *trans_col = props.find("Transparency");
      trans_col != nullptr && trans_col->rowCount() >= n_atoms) {
    applyScalarTransparencyOverride(*trans_col, atoms_);
  }
}

} // namespace correlation::render3d
