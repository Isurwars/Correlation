/**
 * @file DxaInternal.hpp
 * @brief Internal geometry helpers, shared structures, and stage declarations for DXACalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/order/DXACalculator.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "core/Cell.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <type_traits>
#include <vector>

namespace correlation::calculators::dxa_detail {

using Vec3d = std::array<double, 3>;
using Mat3d = std::array<std::array<double, 3>, 3>;
using Quat4d = std::array<double, 4>;

[[nodiscard]] inline double dot3(const Vec3d &lhs, const Vec3d &rhs) noexcept {
  return (lhs[0] * rhs[0]) + (lhs[1] * rhs[1]) + (lhs[2] * rhs[2]);
}

[[nodiscard]] inline Vec3d cross3(const Vec3d &lhs, const Vec3d &rhs) noexcept {
  return {(lhs[1] * rhs[2]) - (lhs[2] * rhs[1]), (lhs[2] * rhs[0]) - (lhs[0] * rhs[2]),
          (lhs[0] * rhs[1]) - (lhs[1] * rhs[0])};
}

[[nodiscard]] inline double norm3(const Vec3d &vec) noexcept { return std::sqrt(dot3(vec, vec)); }

[[nodiscard]] inline Vec3d normalize3(const Vec3d &vec) noexcept {
  const double len = norm3(vec);
  if (len <= 1e-12) {
    return {0.0, 0.0, 1.0};
  }
  const double inv = 1.0 / len;
  return {vec[0] * inv, vec[1] * inv, vec[2] * inv};
}

[[nodiscard]] inline Quat4d normalizeQuat(const Quat4d &quat) noexcept {
  const double len = std::sqrt((quat[0] * quat[0]) + (quat[1] * quat[1]) + (quat[2] * quat[2]) +
                               (quat[3] * quat[3]));
  if (len <= 1e-12) {
    return {1.0, 0.0, 0.0, 0.0};
  }
  const double inv = 1.0 / len;
  return {quat[0] * inv, quat[1] * inv, quat[2] * inv, quat[3] * inv};
}

[[nodiscard]] inline Quat4d mulQuat(const Quat4d &lhs, const Quat4d &rhs) noexcept {
  return {
      (lhs[0] * rhs[0]) - (lhs[1] * rhs[1]) - (lhs[2] * rhs[2]) - (lhs[3] * rhs[3]),
      (lhs[0] * rhs[1]) + (lhs[1] * rhs[0]) + (lhs[2] * rhs[3]) - (lhs[3] * rhs[2]),
      (lhs[0] * rhs[2]) - (lhs[1] * rhs[3]) + (lhs[2] * rhs[0]) + (lhs[3] * rhs[1]),
      (lhs[0] * rhs[3]) + (lhs[1] * rhs[2]) - (lhs[2] * rhs[1]) + (lhs[3] * rhs[0]),
  };
}

[[nodiscard]] inline Mat3d quatToRotMat(const Quat4d &quat) noexcept {
  const double q_w = quat[0];
  const double q_x = quat[1];
  const double q_y = quat[2];
  const double q_z = quat[3];
  return {{
      {1.0 - (2.0 * ((q_y * q_y) + (q_z * q_z))), 2.0 * ((q_x * q_y) - (q_z * q_w)),
       2.0 * ((q_x * q_z) + (q_y * q_w))},
      {2.0 * ((q_x * q_y) + (q_z * q_w)), 1.0 - (2.0 * ((q_x * q_x) + (q_z * q_z))),
       2.0 * ((q_y * q_z) - (q_x * q_w))},
      {2.0 * ((q_x * q_z) - (q_y * q_w)), 2.0 * ((q_y * q_z) + (q_x * q_w)),
       1.0 - (2.0 * ((q_x * q_x) + (q_y * q_y)))},
  }};
}

[[nodiscard]] inline Vec3d mulMatVec(const Mat3d &mat, const Vec3d &vec) noexcept {
  return {
      (mat[0][0] * vec[0]) + (mat[0][1] * vec[1]) + (mat[0][2] * vec[2]),
      (mat[1][0] * vec[0]) + (mat[1][1] * vec[1]) + (mat[1][2] * vec[2]),
      (mat[2][0] * vec[0]) + (mat[2][1] * vec[1]) + (mat[2][2] * vec[2]),
  };
}

[[nodiscard]] inline Vec3d mulMatTVec(const Mat3d &mat, const Vec3d &vec) noexcept {
  return {
      (mat[0][0] * vec[0]) + (mat[1][0] * vec[1]) + (mat[2][0] * vec[2]),
      (mat[0][1] * vec[0]) + (mat[1][1] * vec[1]) + (mat[2][1] * vec[2]),
      (mat[0][2] * vec[0]) + (mat[1][2] * vec[1]) + (mat[2][2] * vec[2]),
  };
}

[[nodiscard]] inline float toFloat(real_t val) noexcept {
  if constexpr (std::is_same_v<real_t, float>) {
    return val;
  } else {
    return static_cast<float>(val);
  }
}

struct GoodEdge {
  std::size_t target{0U};
  Vec3d ideal_vec{0.0, 0.0, 0.0};
};

struct SkeletonGraph {
  std::vector<math::Vector3<real_t>> nodes;
  std::vector<std::vector<std::size_t>> adj;
};

struct ExtractedChain {
  std::vector<std::size_t> node_ids;
  bool is_closed{false};
};

struct BurgersIntegrationResult {
  bool valid{false};
  Vec3d burgers_crystal{0.0, 0.0, 0.0};
  Quat4d local_quat{1.0, 0.0, 0.0, 0.0};
};

// DxaReferenceLattices.cpp
[[nodiscard]] PTMStructureType toPtmType(DXACrystalStructure structure) noexcept;
[[nodiscard]] DXACrystalStructure detectMajorityStructure(const PTMResult &ptm) noexcept;
[[nodiscard]] double computeLatticeConstant(const PTMResult &ptm, PTMStructureType target_ptm,
                                            DXACrystalStructure structure);
[[nodiscard]] double nearestNeighborSpacing(DXACrystalStructure structure, double lat_a) noexcept;
[[nodiscard]] std::vector<std::vector<std::size_t>> buildNeighborList(const core::Cell &cell,
                                                                      double cutoff);
[[nodiscard]] std::vector<Quat4d>
alignGoodOrientations(const PTMResult &ptm, const std::vector<std::uint8_t> &defect_mask,
                      const std::vector<std::vector<std::size_t>> &adj,
                      DXACrystalStructure structure);
[[nodiscard]] std::vector<std::vector<GoodEdge>>
buildElasticMappingGraph(const core::Cell &cell, const std::vector<std::uint8_t> &defect_mask,
                         const std::vector<std::vector<std::size_t>> &adj,
                         const std::vector<Quat4d> &aligned_q, DXACrystalStructure structure,
                         double lat_a);

// DxaSkeletonExtractor.cpp
[[nodiscard]] std::vector<std::vector<std::size_t>>
collectCoreComponents(const std::vector<std::uint8_t> &defect_mask,
                      const std::vector<std::vector<std::size_t>> &adj);
[[nodiscard]] SkeletonGraph skeletonizeDefectComponent(const core::Cell &cell,
                                                       const std::vector<std::size_t> &comp_atoms,
                                                       double d_nn);
[[nodiscard]] std::vector<ExtractedChain> decomposeSkeletonChains(const SkeletonGraph &skel);
void smoothPolylinePeriodic(const core::Cell &cell, std::vector<math::Vector3<real_t>> &pts,
                            bool is_closed, float factor, std::size_t iterations);

// DxaBurgersIntegrator.cpp
[[nodiscard]] BurgersIntegrationResult
integrateSegmentBurgers(const core::Cell &cell, const std::vector<std::uint8_t> &defect_mask,
                        const std::vector<std::vector<GoodEdge>> &good_graph,
                        const std::vector<Quat4d> &aligned_q, const math::Vector3<real_t> &center,
                        const Vec3d &tangent_in, double lat_a, std::size_t max_hops);
void emitSegmentTubes(const core::Cell &cell, const DislocationSegment &seg, float tube_radius,
                      std::vector<render3d::ArrowInstance> &tubes);
void buildJunctions(const SkeletonGraph &skel, const std::vector<ExtractedChain> &chains,
                    const std::vector<std::size_t> &chain_to_seg,
                    const std::vector<DislocationSegment> &segments,
                    std::vector<DislocationJunction> &junctions);

} // namespace correlation::calculators::dxa_detail
