/**
 * @file IsosurfaceExtractor.cpp
 * @brief Implementation of watertight Marching-Tetrahedra isosurface extraction.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/IsosurfaceExtractor.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <unordered_map>

namespace correlation::calculators::volumetric {

namespace {

struct FracVertex {
  double fx{0.0};
  double fy{0.0};
  double fz{0.0};
  double val{0.0};
};

// Cube corners in binary (dx, dy, dz) order: idx = (dx << 2) | (dy << 1) | dz.
constexpr std::array<std::array<int, 3>, 8> CUBE_CORNERS = {{
    {0, 0, 0},
    {0, 0, 1},
    {0, 1, 0},
    {0, 1, 1},
    {1, 0, 0},
    {1, 0, 1},
    {1, 1, 0},
    {1, 1, 1},
}};

// Kuhn triangulation: 6 tetrahedra sharing the main diagonal (0,0,0) -> (1,1,1).
constexpr std::array<std::array<size_t, 4>, 6> KUHN_TETS = {{
    {0, 1, 3, 7},
    {0, 1, 5, 7},
    {0, 2, 3, 7},
    {0, 2, 6, 7},
    {0, 4, 5, 7},
    {0, 4, 6, 7},
}};

struct QuantizedKey {
  int64_t qx{0};
  int64_t qy{0};
  int64_t qz{0};

  bool operator==(const QuantizedKey &other) const noexcept = default;
};

struct QuantizedKeyHash {
  size_t operator()(const QuantizedKey &key) const noexcept {
    const auto hash_x = static_cast<size_t>(key.qx) * 73856093ULL;
    const auto hash_y = static_cast<size_t>(key.qy) * 19349663ULL;
    const auto hash_z = static_cast<size_t>(key.qz) * 83492791ULL;
    return hash_x ^ hash_y ^ hash_z;
  }
};

constexpr double QUANT_SCALE = 1e6;

[[nodiscard]] std::array<float, 3> computeOutwardNormal(const core::VolumetricGrid &grid,
                                                        double frac_x, double frac_y,
                                                        double frac_z) noexcept {
  const auto dims = grid.dims();
  const double step_x = 0.5 / static_cast<double>(dims[0]);
  const double step_y = 0.5 / static_cast<double>(dims[1]);
  const double step_z = 0.5 / static_cast<double>(dims[2]);

  const double df_dx = (grid.sampleFractional(frac_x + step_x, frac_y, frac_z) -
                        grid.sampleFractional(frac_x - step_x, frac_y, frac_z)) /
                       (2.0 * step_x);
  const double df_dy = (grid.sampleFractional(frac_x, frac_y + step_y, frac_z) -
                        grid.sampleFractional(frac_x, frac_y - step_y, frac_z)) /
                       (2.0 * step_y);
  const double df_dz = (grid.sampleFractional(frac_x, frac_y, frac_z + step_z) -
                        grid.sampleFractional(frac_x, frac_y, frac_z - step_z)) /
                       (2.0 * step_z);

  // Convert fractional gradient to Cartesian gradient: grad_cart = (L^{-1})^T * grad_frac.
  const auto &inv_lat = grid.cell().inverseLatticeVectors();
  const double grad_x =
      -(static_cast<double>(inv_lat[0].x()) * df_dx + static_cast<double>(inv_lat[0].y()) * df_dy +
        static_cast<double>(inv_lat[0].z()) * df_dz);
  const double grad_y =
      -(static_cast<double>(inv_lat[1].x()) * df_dx + static_cast<double>(inv_lat[1].y()) * df_dy +
        static_cast<double>(inv_lat[1].z()) * df_dz);
  const double grad_z =
      -(static_cast<double>(inv_lat[2].x()) * df_dx + static_cast<double>(inv_lat[2].y()) * df_dy +
        static_cast<double>(inv_lat[2].z()) * df_dz);

  const double norm = std::sqrt(grad_x * grad_x + grad_y * grad_y + grad_z * grad_z);
  if (norm <= 1e-15) {
    return {0.0F, 0.0F, 1.0F};
  }
  const double inv_norm = 1.0 / norm;
  return {static_cast<float>(grad_x * inv_norm), static_cast<float>(grad_y * inv_norm),
          static_cast<float>(grad_z * inv_norm)};
}

class MeshBuilder {
public:
  MeshBuilder(const core::VolumetricGrid &grid, double isovalue)
      : grid_(&grid), isovalue_(isovalue) {
    mesh_.isovalue = isovalue;
  }

  void processTetrahedron(const std::array<FracVertex, 4> &tet) {
    std::array<size_t, 4> inside{};
    std::array<size_t, 4> outside{};
    size_t n_in = 0;
    size_t n_out = 0;

    for (size_t idx = 0; idx < 4U; ++idx) {
      if (tet.at(idx).val >= isovalue_) {
        inside.at(n_in++) = idx;
      } else {
        outside.at(n_out++) = idx;
      }
    }

    if (n_in == 0U || n_in == 4U) {
      return;
    }

    if (n_in == 1U) {
      const auto &vin = tet.at(inside[0]);
      const uint32_t idx_a = interpolateEdge(vin, tet.at(outside[0]));
      const uint32_t idx_b = interpolateEdge(vin, tet.at(outside[1]));
      const uint32_t idx_c = interpolateEdge(vin, tet.at(outside[2]));
      emitOrientedTriangle(idx_a, idx_b, idx_c);
    } else if (n_in == 3U) {
      const auto &vout = tet.at(outside[0]);
      const uint32_t idx_a = interpolateEdge(tet.at(inside[0]), vout);
      const uint32_t idx_b = interpolateEdge(tet.at(inside[1]), vout);
      const uint32_t idx_c = interpolateEdge(tet.at(inside[2]), vout);
      emitOrientedTriangle(idx_a, idx_b, idx_c);
    } else {
      // n_in == 2, n_out == 2: quad split into 2 triangles.
      const uint32_t e00 = interpolateEdge(tet.at(inside[0]), tet.at(outside[0]));
      const uint32_t e01 = interpolateEdge(tet.at(inside[0]), tet.at(outside[1]));
      const uint32_t e10 = interpolateEdge(tet.at(inside[1]), tet.at(outside[0]));
      const uint32_t e11 = interpolateEdge(tet.at(inside[1]), tet.at(outside[1]));
      emitOrientedTriangle(e00, e01, e11);
      emitOrientedTriangle(e00, e11, e10);
    }
  }

  [[nodiscard]] IsosurfaceMesh finalize() && noexcept {
    mesh_.enclosed_volume_a3 = std::abs(mesh_.enclosed_volume_a3);
    return std::move(mesh_);
  }

private:
  [[nodiscard]] uint32_t interpolateEdge(const FracVertex &vert_a, const FracVertex &vert_b) {
    const double denom = vert_b.val - vert_a.val;
    const double weight = (std::abs(denom) > 1e-15) ? ((isovalue_ - vert_a.val) / denom) : 0.5;
    const double clamped = std::clamp(weight, 0.0, 1.0);

    const double frac_x = vert_a.fx + clamped * (vert_b.fx - vert_a.fx);
    const double frac_y = vert_a.fy + clamped * (vert_b.fy - vert_a.fy);
    const double frac_z = vert_a.fz + clamped * (vert_b.fz - vert_a.fz);

    const QuantizedKey key{
        .qx = static_cast<int64_t>(std::llround(frac_x * QUANT_SCALE)),
        .qy = static_cast<int64_t>(std::llround(frac_y * QUANT_SCALE)),
        .qz = static_cast<int64_t>(std::llround(frac_z * QUANT_SCALE)),
    };

    if (const auto iter = vertex_map_.find(key); iter != vertex_map_.end()) {
      return iter->second;
    }

    const math::Vector3<real_t> cart =
        grid_->cell().latticeVectors() *
        math::Vector3<real_t>{static_cast<real_t>(frac_x), static_cast<real_t>(frac_y),
                              static_cast<real_t>(frac_z)};
    const auto vert_idx = static_cast<uint32_t>(mesh_.vertices.size());
    mesh_.vertices.push_back(
        {static_cast<float>(cart.x()), static_cast<float>(cart.y()), static_cast<float>(cart.z())});
    mesh_.normals.push_back(computeOutwardNormal(*grid_, frac_x, frac_y, frac_z));
    vertex_map_.emplace(key, vert_idx);
    return vert_idx;
  }

  void emitOrientedTriangle(uint32_t idx0, uint32_t idx1, uint32_t idx2) {
    if (idx0 == idx1 || idx1 == idx2 || idx2 == idx0) {
      return;
    }
    const auto &pos0 = mesh_.vertices[idx0];
    const auto &pos1 = mesh_.vertices[idx1];
    const auto &pos2 = mesh_.vertices[idx2];

    const auto edge1_x = static_cast<double>(pos1[0] - pos0[0]);
    const auto edge1_y = static_cast<double>(pos1[1] - pos0[1]);
    const auto edge1_z = static_cast<double>(pos1[2] - pos0[2]);
    const auto edge2_x = static_cast<double>(pos2[0] - pos0[0]);
    const auto edge2_y = static_cast<double>(pos2[1] - pos0[1]);
    const auto edge2_z = static_cast<double>(pos2[2] - pos0[2]);

    double face_x = edge1_y * edge2_z - edge1_z * edge2_y;
    double face_y = edge1_z * edge2_x - edge1_x * edge2_z;
    double face_z = edge1_x * edge2_y - edge1_y * edge2_x;

    const auto &norm0 = mesh_.normals[idx0];
    const auto &norm1 = mesh_.normals[idx1];
    const auto &norm2 = mesh_.normals[idx2];
    const auto avg_nx = static_cast<double>(norm0[0] + norm1[0] + norm2[0]);
    const auto avg_ny = static_cast<double>(norm0[1] + norm1[1] + norm2[1]);
    const auto avg_nz = static_cast<double>(norm0[2] + norm1[2] + norm2[2]);

    uint32_t tri1 = idx1;
    uint32_t tri2 = idx2;
    if (face_x * avg_nx + face_y * avg_ny + face_z * avg_nz < 0.0) {
      std::swap(tri1, tri2);
      face_x = -face_x;
      face_y = -face_y;
      face_z = -face_z;
    }

    const double area = 0.5 * std::sqrt(face_x * face_x + face_y * face_y + face_z * face_z);
    if (area <= 1e-12) {
      return;
    }

    mesh_.triangles.push_back({idx0, tri1, tri2});
    mesh_.surface_area_a2 += area;

    // Signed volume contribution: dot(p0, cross(p1, p2)) / 6.
    const auto &vert1 = mesh_.vertices[tri1];
    const auto &vert2 = mesh_.vertices[tri2];
    const auto p1x = static_cast<double>(vert1[0]);
    const auto p1y = static_cast<double>(vert1[1]);
    const auto p1z = static_cast<double>(vert1[2]);
    const auto p2x = static_cast<double>(vert2[0]);
    const auto p2y = static_cast<double>(vert2[1]);
    const auto p2z = static_cast<double>(vert2[2]);
    const double cross_x = p1y * p2z - p1z * p2y;
    const double cross_y = p1z * p2x - p1x * p2z;
    const double cross_z = p1x * p2y - p1y * p2x;
    mesh_.enclosed_volume_a3 +=
        (static_cast<double>(pos0[0]) * cross_x + static_cast<double>(pos0[1]) * cross_y +
         static_cast<double>(pos0[2]) * cross_z) /
        6.0;
  }

  const core::VolumetricGrid *grid_{nullptr};
  double isovalue_{0.0};
  IsosurfaceMesh mesh_;
  std::unordered_map<QuantizedKey, uint32_t, QuantizedKeyHash> vertex_map_;
};

} // namespace

std::expected<IsosurfaceMesh, std::string>
IsosurfaceExtractor::extract(const core::VolumetricGrid &grid, double isovalue) {
  if (grid.empty()) {
    return std::unexpected("IsosurfaceExtractor: volumetric grid is empty.");
  }
  const auto dims = grid.dims();
  if (dims[0] < 2U || dims[1] < 2U || dims[2] < 2U) {
    return std::unexpected("IsosurfaceExtractor: grid dimensions must all be >= 2.");
  }

  if (isovalue < grid.minValue() || isovalue > grid.maxValue()) {
    IsosurfaceMesh empty_mesh;
    empty_mesh.isovalue = isovalue;
    return empty_mesh;
  }

  const double inv_nx = 1.0 / static_cast<double>(dims[0]);
  const double inv_ny = 1.0 / static_cast<double>(dims[1]);
  const double inv_nz = 1.0 / static_cast<double>(dims[2]);

  MeshBuilder builder(grid, isovalue);
  std::array<FracVertex, 8> corners{};

  for (size_t ix = 0; ix < dims[0]; ++ix) {
    for (size_t iy = 0; iy < dims[1]; ++iy) {
      for (size_t iz = 0; iz < dims[2]; ++iz) {
        for (size_t c_idx = 0; c_idx < 8U; ++c_idx) {
          const auto &off = CUBE_CORNERS.at(c_idx);
          const auto grid_x = static_cast<int64_t>(ix) + off[0];
          const auto grid_y = static_cast<int64_t>(iy) + off[1];
          const auto grid_z = static_cast<int64_t>(iz) + off[2];
          corners.at(c_idx) = FracVertex{
              .fx = static_cast<double>(grid_x) * inv_nx,
              .fy = static_cast<double>(grid_y) * inv_ny,
              .fz = static_cast<double>(grid_z) * inv_nz,
              .val = grid.atWrapped(grid_x, grid_y, grid_z),
          };
        }

        for (const auto &tet_idx : KUHN_TETS) {
          const std::array<FracVertex, 4> tet{
              corners.at(tet_idx[0]),
              corners.at(tet_idx[1]),
              corners.at(tet_idx[2]),
              corners.at(tet_idx[3]),
          };
          builder.processTetrahedron(tet);
        }
      }
    }
  }

  return std::move(builder).finalize();
}

} // namespace correlation::calculators::volumetric
