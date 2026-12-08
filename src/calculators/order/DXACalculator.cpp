/**
 * @file DXACalculator.cpp
 * @brief Native C++23 Dislocation Extraction Algorithm (DXA) for FCC, BCC, and HCP crystals.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/DXACalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "core/PropertyTable.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace {

const bool DXA_REGISTERED = CalculatorFactory::registerTypeSafe<DXACalculator>("DXACalculator");

using Vec3d = std::array<double, 3>;
using Mat3d = std::array<std::array<double, 3>, 3>;
using Quat4d = std::array<double, 4>;

[[nodiscard]] double dot3(const Vec3d &lhs, const Vec3d &rhs) noexcept {
  return (lhs[0] * rhs[0]) + (lhs[1] * rhs[1]) + (lhs[2] * rhs[2]);
}

[[nodiscard]] Vec3d cross3(const Vec3d &lhs, const Vec3d &rhs) noexcept {
  return {(lhs[1] * rhs[2]) - (lhs[2] * rhs[1]), (lhs[2] * rhs[0]) - (lhs[0] * rhs[2]),
          (lhs[0] * rhs[1]) - (lhs[1] * rhs[0])};
}

[[nodiscard]] double norm3(const Vec3d &vec) noexcept { return std::sqrt(dot3(vec, vec)); }

[[nodiscard]] Vec3d normalize3(const Vec3d &vec) noexcept {
  const double len = norm3(vec);
  if (len <= 1e-12) {
    return {0.0, 0.0, 1.0};
  }
  const double inv = 1.0 / len;
  return {vec[0] * inv, vec[1] * inv, vec[2] * inv};
}

[[nodiscard]] Quat4d normalizeQuat(const Quat4d &quat) noexcept {
  const double len = std::sqrt((quat[0] * quat[0]) + (quat[1] * quat[1]) + (quat[2] * quat[2]) +
                               (quat[3] * quat[3]));
  if (len <= 1e-12) {
    return {1.0, 0.0, 0.0, 0.0};
  }
  const double inv = 1.0 / len;
  return {quat[0] * inv, quat[1] * inv, quat[2] * inv, quat[3] * inv};
}

[[nodiscard]] Quat4d mulQuat(const Quat4d &lhs, const Quat4d &rhs) noexcept {
  return {
      (lhs[0] * rhs[0]) - (lhs[1] * rhs[1]) - (lhs[2] * rhs[2]) - (lhs[3] * rhs[3]),
      (lhs[0] * rhs[1]) + (lhs[1] * rhs[0]) + (lhs[2] * rhs[3]) - (lhs[3] * rhs[2]),
      (lhs[0] * rhs[2]) - (lhs[1] * rhs[3]) + (lhs[2] * rhs[0]) + (lhs[3] * rhs[1]),
      (lhs[0] * rhs[3]) + (lhs[1] * rhs[2]) - (lhs[2] * rhs[1]) + (lhs[3] * rhs[0]),
  };
}

[[nodiscard]] Mat3d quatToRotMat(const Quat4d &quat) noexcept {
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

[[nodiscard]] Vec3d mulMatVec(const Mat3d &mat, const Vec3d &vec) noexcept {
  return {
      (mat[0][0] * vec[0]) + (mat[0][1] * vec[1]) + (mat[0][2] * vec[2]),
      (mat[1][0] * vec[0]) + (mat[1][1] * vec[1]) + (mat[1][2] * vec[2]),
      (mat[2][0] * vec[0]) + (mat[2][1] * vec[1]) + (mat[2][2] * vec[2]),
  };
}

[[nodiscard]] Vec3d mulMatTVec(const Mat3d &mat, const Vec3d &vec) noexcept {
  return {
      (mat[0][0] * vec[0]) + (mat[1][0] * vec[1]) + (mat[2][0] * vec[2]),
      (mat[0][1] * vec[0]) + (mat[1][1] * vec[1]) + (mat[2][1] * vec[2]),
      (mat[0][2] * vec[0]) + (mat[1][2] * vec[1]) + (mat[2][2] * vec[2]),
  };
}

[[nodiscard]] const std::vector<Quat4d> &cubicSymmetryGroup() {
  static const std::vector<Quat4d> K_CUBIC = [] {
    const double inv_s2 = 1.0 / std::sqrt(2.0);
    std::vector<Quat4d> ops{
        {1, 0, 0, 0},
        {0, 1, 0, 0},
        {0, 0, 1, 0},
        {0, 0, 0, 1},
        {0.5, 0.5, 0.5, 0.5},
        {0.5, 0.5, 0.5, -0.5},
        {0.5, 0.5, -0.5, 0.5},
        {0.5, -0.5, 0.5, 0.5},
        {0.5, -0.5, -0.5, -0.5},
        {0.5, -0.5, -0.5, 0.5},
        {0.5, -0.5, 0.5, -0.5},
        {0.5, 0.5, -0.5, -0.5},
        {inv_s2, inv_s2, 0, 0},
        {inv_s2, -inv_s2, 0, 0},
        {inv_s2, 0, inv_s2, 0},
        {inv_s2, 0, -inv_s2, 0},
        {inv_s2, 0, 0, inv_s2},
        {inv_s2, 0, 0, -inv_s2},
        {0, inv_s2, inv_s2, 0},
        {0, inv_s2, -inv_s2, 0},
        {0, inv_s2, 0, inv_s2},
        {0, inv_s2, 0, -inv_s2},
        {0, 0, inv_s2, inv_s2},
        {0, 0, inv_s2, -inv_s2},
    };
    return ops;
  }();
  return K_CUBIC;
}

[[nodiscard]] const std::vector<Quat4d> &hexSymmetryGroup() {
  static const std::vector<Quat4d> K_HEX = [] {
    std::vector<Quat4d> ops;
    ops.reserve(12U);
    constexpr double K_PI = std::numbers::pi;
    for (int step = 0; step < 6; ++step) {
      const double half_ang = (static_cast<double>(step) * K_PI) / 6.0;
      ops.push_back({std::cos(half_ang), 0.0, 0.0, std::sin(half_ang)});
      ops.push_back({0.0, std::cos(half_ang), std::sin(half_ang), 0.0});
    }
    return ops;
  }();
  return K_HEX;
}

[[nodiscard]] Quat4d alignQuatToReference(const Quat4d &ref_q, const Quat4d &raw_q,
                                          DXACrystalStructure structure) noexcept {
  const auto &sym_ops =
      (structure == DXACrystalStructure::HCP) ? hexSymmetryGroup() : cubicSymmetryGroup();
  double best_abs_dot = -1.0;
  Quat4d best_q = raw_q;
  for (const auto &sym : sym_ops) {
    const Quat4d cand = mulQuat(raw_q, sym);
    const double dot_val = (ref_q[0] * cand[0]) + (ref_q[1] * cand[1]) + (ref_q[2] * cand[2]) +
                           (ref_q[3] * cand[3]);
    if (std::abs(dot_val) > best_abs_dot) {
      best_abs_dot = std::abs(dot_val);
      best_q = (dot_val >= 0.0) ? cand : Quat4d{-cand[0], -cand[1], -cand[2], -cand[3]};
    }
  }
  return normalizeQuat(best_q);
}

[[nodiscard]] PTMStructureType toPtmType(DXACrystalStructure structure) noexcept {
  switch (structure) {
  case DXACrystalStructure::BCC:
    return PTMStructureType::BCC;
  case DXACrystalStructure::HCP:
    return PTMStructureType::HCP;
  case DXACrystalStructure::Auto:
  case DXACrystalStructure::FCC:
  default:
    return PTMStructureType::FCC;
  }
}

[[nodiscard]] DXACrystalStructure detectMajorityStructure(const PTMResult &ptm) noexcept {
  std::size_t fcc_cnt = 0U;
  std::size_t bcc_cnt = 0U;
  std::size_t hcp_cnt = 0U;
  for (const auto stype : ptm.structure_types) {
    if (stype == PTMStructureType::FCC) {
      ++fcc_cnt;
    } else if (stype == PTMStructureType::BCC) {
      ++bcc_cnt;
    } else if (stype == PTMStructureType::HCP) {
      ++hcp_cnt;
    }
  }
  if (bcc_cnt >= fcc_cnt && bcc_cnt >= hcp_cnt) {
    return DXACrystalStructure::BCC;
  }
  if (hcp_cnt > fcc_cnt && hcp_cnt > bcc_cnt) {
    return DXACrystalStructure::HCP;
  }
  return DXACrystalStructure::FCC;
}

[[nodiscard]] std::vector<Vec3d> idealLatticeVectors(DXACrystalStructure structure) {
  if (structure == DXACrystalStructure::FCC) {
    return {
        {0.5, 0.5, 0.0},  {0.5, -0.5, 0.0}, {-0.5, 0.5, 0.0}, {-0.5, -0.5, 0.0},
        {0.5, 0.0, 0.5},  {0.5, 0.0, -0.5}, {-0.5, 0.0, 0.5}, {-0.5, 0.0, -0.5},
        {0.0, 0.5, 0.5},  {0.0, 0.5, -0.5}, {0.0, -0.5, 0.5}, {0.0, -0.5, -0.5},
    };
  }
  if (structure == DXACrystalStructure::BCC) {
    return {
        {0.5, 0.5, 0.5},   {0.5, 0.5, -0.5},  {0.5, -0.5, 0.5},  {0.5, -0.5, -0.5},
        {-0.5, 0.5, 0.5},  {-0.5, 0.5, -0.5}, {-0.5, -0.5, 0.5}, {-0.5, -0.5, -0.5},
        {1.0, 0.0, 0.0},   {-1.0, 0.0, 0.0},  {0.0, 1.0, 0.0},   {0.0, -1.0, 0.0},
        {0.0, 0.0, 1.0},   {0.0, 0.0, -1.0},
    };
  }
  // HCP ideal neighbor vectors in units of a (both A and B sublattice pyramidal orientations)
  const double sqrt3 = std::sqrt(3.0);
  const double c_half = std::sqrt(2.0 / 3.0);
  return {
      {1.0, 0.0, 0.0},
      {-1.0, 0.0, 0.0},
      {0.5, 0.5 * sqrt3, 0.0},
      {-0.5, 0.5 * sqrt3, 0.0},
      {0.5, -0.5 * sqrt3, 0.0},
      {-0.5, -0.5 * sqrt3, 0.0},
      {0.5, sqrt3 / 6.0, c_half},
      {-0.5, sqrt3 / 6.0, c_half},
      {0.0, -sqrt3 / 3.0, c_half},
      {0.5, sqrt3 / 6.0, -c_half},
      {-0.5, sqrt3 / 6.0, -c_half},
      {0.0, -sqrt3 / 3.0, -c_half},
      {0.5, -sqrt3 / 6.0, c_half},
      {-0.5, -sqrt3 / 6.0, c_half},
      {0.0, sqrt3 / 3.0, c_half},
      {0.5, -sqrt3 / 6.0, -c_half},
      {-0.5, -sqrt3 / 6.0, -c_half},
      {0.0, sqrt3 / 3.0, -c_half},
  };
}

[[nodiscard]] double computeLatticeConstant(const PTMResult &ptm, PTMStructureType target_ptm,
                                            DXACrystalStructure structure) {
  std::vector<float> good_scales;
  good_scales.reserve(ptm.scales.size());
  for (std::size_t idx = 0U; idx < ptm.structure_types.size(); ++idx) {
    if (ptm.structure_types[idx] == target_ptm && ptm.scales[idx] > 1e-4F) {
      good_scales.push_back(ptm.scales[idx]);
    }
  }
  if (good_scales.empty()) {
    return 0.0;
  }
  const std::size_t mid = good_scales.size() / 2U;
  std::ranges::nth_element(good_scales, good_scales.begin() + static_cast<std::ptrdiff_t>(mid));
  const auto med_scale = static_cast<double>(good_scales[mid]);

  if (structure == DXACrystalStructure::FCC) {
    return med_scale * std::sqrt(2.0);
  }
  if (structure == DXACrystalStructure::BCC) {
    const double mean_factor = ((4.0 * std::sqrt(3.0)) + 6.0) / 14.0;
    return med_scale / mean_factor;
  }
  return med_scale;
}

struct GoodEdge {
  std::size_t target{0U};
  Vec3d ideal_vec{0.0, 0.0, 0.0};
};

struct SpatialBinGrid {
  std::size_t grid_x{1U};
  std::size_t grid_y{1U};
  std::size_t grid_z{1U};
  std::vector<std::vector<std::size_t>> bins;
  std::vector<std::array<std::size_t, 3>> atom_bin;

  [[nodiscard]] std::size_t index(std::size_t bin_x, std::size_t bin_y,
                                  std::size_t bin_z) const noexcept {
    return ((bin_z * grid_y) + bin_y) * grid_x + bin_x;
  }
};

[[nodiscard]] float toFloat(real_t val) noexcept {
  if constexpr (std::is_same_v<real_t, float>) {
    return val;
  } else {
    return static_cast<float>(val);
  }
}

[[nodiscard]] double wrapUnitInterval(double val) noexcept {
  double wrapped = val - std::floor(val);
  if (wrapped >= 1.0) {
    wrapped = 0.0;
  }
  return wrapped;
}

void appendNeighborsForAtom(const core::Cell &cell, const SpatialBinGrid &grid,
                            std::size_t atom_idx, double cutoff_sq,
                            std::vector<std::vector<std::size_t>> &adj) {
  const auto &atoms = cell.atoms();
  const auto [bin_x, bin_y, bin_z] = grid.atom_bin[atom_idx];
  for (int delta_z = -1; delta_z <= 1; ++delta_z) {
    const std::size_t nb_z = (bin_z + grid.grid_z + static_cast<std::size_t>(delta_z)) %
                             grid.grid_z;
    for (int delta_y = -1; delta_y <= 1; ++delta_y) {
      const std::size_t nb_y = (bin_y + grid.grid_y + static_cast<std::size_t>(delta_y)) %
                               grid.grid_y;
      for (int delta_x = -1; delta_x <= 1; ++delta_x) {
        const std::size_t nb_x = (bin_x + grid.grid_x + static_cast<std::size_t>(delta_x)) %
                                 grid.grid_x;
        for (const std::size_t nb_idx : grid.bins[grid.index(nb_x, nb_y, nb_z)]) {
          if (nb_idx <= atom_idx) {
            continue;
          }
          const auto diff = cell.minimumImage(atoms[nb_idx].position() - atoms[atom_idx].position());
          const auto dist_sq = static_cast<double>(math::dot(diff, diff));
          if (dist_sq > 1e-8 && dist_sq <= cutoff_sq) {
            adj[atom_idx].push_back(nb_idx);
            adj[nb_idx].push_back(atom_idx);
          }
        }
      }
    }
  }
}

[[nodiscard]] std::vector<std::vector<std::size_t>>
buildNeighborList(const core::Cell &cell, double cutoff) {
  const auto &atoms = cell.atoms();
  const std::size_t n_atoms = atoms.size();
  std::vector<std::vector<std::size_t>> adj(n_atoms);
  if (n_atoms < 2U || cutoff <= 1e-6) {
    return adj;
  }

  const auto &lat = cell.latticeVectors();
  SpatialBinGrid grid;
  grid.grid_x =
      std::max<std::size_t>(1U, static_cast<std::size_t>(static_cast<double>(math::norm(lat[0])) /
                                                         cutoff));
  grid.grid_y =
      std::max<std::size_t>(1U, static_cast<std::size_t>(static_cast<double>(math::norm(lat[1])) /
                                                         cutoff));
  grid.grid_z =
      std::max<std::size_t>(1U, static_cast<std::size_t>(static_cast<double>(math::norm(lat[2])) /
                                                         cutoff));
  grid.bins.resize(grid.grid_x * grid.grid_y * grid.grid_z);
  grid.atom_bin.resize(n_atoms);

  const auto &inv_lat = cell.inverseLatticeVectors();
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    const auto frac = inv_lat * atoms[idx].position();
    const std::size_t bin_x =
        std::min(grid.grid_x - 1U,
                 static_cast<std::size_t>(wrapUnitInterval(static_cast<double>(frac.x())) *
                                          static_cast<double>(grid.grid_x)));
    const std::size_t bin_y =
        std::min(grid.grid_y - 1U,
                 static_cast<std::size_t>(wrapUnitInterval(static_cast<double>(frac.y())) *
                                          static_cast<double>(grid.grid_y)));
    const std::size_t bin_z =
        std::min(grid.grid_z - 1U,
                 static_cast<std::size_t>(wrapUnitInterval(static_cast<double>(frac.z())) *
                                          static_cast<double>(grid.grid_z)));
    grid.atom_bin[idx] = {bin_x, bin_y, bin_z};
    grid.bins[grid.index(bin_x, bin_y, bin_z)].push_back(idx);
  }

  const double cutoff_sq = cutoff * cutoff;
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    appendNeighborsForAtom(cell, grid, idx, cutoff_sq, adj);
  }
  return adj;
}

[[nodiscard]] std::vector<Quat4d>
alignGoodOrientations(const PTMResult &ptm, const std::vector<std::uint8_t> &defect_mask,
                      const std::vector<std::vector<std::size_t>> &adj,
                      DXACrystalStructure structure) {
  const std::size_t n_atoms = ptm.orientations.size();
  std::vector<Quat4d> aligned(n_atoms, {1.0, 0.0, 0.0, 0.0});
  std::vector<std::uint8_t> visited(n_atoms, 0U);

  for (std::size_t seed = 0U; seed < n_atoms; ++seed) {
    if (defect_mask[seed] != 0U || visited[seed] != 0U) {
      continue;
    }
    const auto &raw0 = ptm.orientations[seed];
    aligned[seed] = normalizeQuat({static_cast<double>(raw0[0]), static_cast<double>(raw0[1]),
                                   static_cast<double>(raw0[2]), static_cast<double>(raw0[3])});
    visited[seed] = 1U;
    std::queue<std::size_t> bfs;
    bfs.push(seed);

    while (!bfs.empty()) {
      const std::size_t cur = bfs.front();
      bfs.pop();
      for (const std::size_t nb_idx : adj[cur]) {
        if (defect_mask[nb_idx] != 0U || visited[nb_idx] != 0U) {
          continue;
        }
        const auto &raw_nb = ptm.orientations[nb_idx];
        const Quat4d nb_q =
            normalizeQuat({static_cast<double>(raw_nb[0]), static_cast<double>(raw_nb[1]),
                           static_cast<double>(raw_nb[2]), static_cast<double>(raw_nb[3])});
        aligned[nb_idx] = alignQuatToReference(aligned[cur], nb_q, structure);
        visited[nb_idx] = 1U;
        bfs.push(nb_idx);
      }
    }
  }
  return aligned;
}

[[nodiscard]] std::vector<std::vector<GoodEdge>>
buildElasticMappingGraph(const core::Cell &cell, const std::vector<std::uint8_t> &defect_mask,
                         const std::vector<std::vector<std::size_t>> &adj,
                         const std::vector<Quat4d> &aligned_q, DXACrystalStructure structure,
                         double lat_a) {
  const auto &atoms = cell.atoms();
  const std::size_t n_atoms = atoms.size();
  const auto ideal_vecs = idealLatticeVectors(structure);
  const double inv_a0 = (lat_a > 1e-6) ? (1.0 / lat_a) : 1.0;

  std::vector<std::vector<GoodEdge>> good_graph(n_atoms);
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    if (defect_mask[idx] != 0U) {
      continue;
    }
    const Mat3d rot = quatToRotMat(aligned_q[idx]);
    good_graph[idx].reserve(adj[idx].size());
    for (const std::size_t nb_idx : adj[idx]) {
      if (defect_mask[nb_idx] != 0U) {
        continue;
      }
      const auto diff = cell.minimumImage(atoms[nb_idx].position() - atoms[idx].position());
      const Vec3d spatial{static_cast<double>(diff.x()) * inv_a0,
                          static_cast<double>(diff.y()) * inv_a0,
                          static_cast<double>(diff.z()) * inv_a0};
      const Vec3d crys = mulMatTVec(rot, spatial);

      double best_err_sq = std::numeric_limits<double>::max();
      Vec3d best_ideal{0.0, 0.0, 0.0};
      for (const auto &cand : ideal_vecs) {
        const Vec3d delta{crys[0] - cand[0], crys[1] - cand[1], crys[2] - cand[2]};
        const double err_sq = dot3(delta, delta);
        if (err_sq < best_err_sq) {
          best_err_sq = err_sq;
          best_ideal = cand;
        }
      }
      if (best_err_sq <= 0.12) {
        good_graph[idx].push_back(GoodEdge{.target = nb_idx, .ideal_vec = best_ideal});
      }
    }
  }
  return good_graph;
}

struct SkeletonGraph {
  std::vector<math::Vector3<real_t>> nodes;
  std::vector<std::vector<std::size_t>> adj;
};

void removeTriangleLongEdges(const core::Cell &cell, SkeletonGraph &skel) {
  const std::size_t n_nodes = skel.nodes.size();
  const auto has_edge = [&](std::size_t first, std::size_t second) {
    return std::ranges::find(skel.adj[first], second) != skel.adj[first].end();
  };
  const auto erase_edge = [&](std::size_t first, std::size_t second) {
    std::erase(skel.adj[first], second);
    std::erase(skel.adj[second], first);
  };
  const auto dist_sq = [&](std::size_t first, std::size_t second) {
    const auto delta = cell.minimumImage(skel.nodes[second] - skel.nodes[first]);
    return static_cast<double>(math::dot(delta, delta));
  };

  for (std::size_t node_a = 0U; node_a < n_nodes; ++node_a) {
    const auto nbs = skel.adj[node_a];
    for (std::size_t i_idx = 0U; i_idx < nbs.size(); ++i_idx) {
      for (std::size_t j_idx = i_idx + 1U; j_idx < nbs.size(); ++j_idx) {
        const std::size_t node_b = nbs[i_idx];
        const std::size_t node_c = nbs[j_idx];
        if (!has_edge(node_a, node_b) || !has_edge(node_a, node_c) || !has_edge(node_b, node_c)) {
          continue;
        }
        const double d_ab = dist_sq(node_a, node_b);
        const double d_ac = dist_sq(node_a, node_c);
        const double d_bc = dist_sq(node_b, node_c);
        if (d_bc >= d_ab && d_bc >= d_ac) {
          erase_edge(node_b, node_c);
        } else if (d_ab >= d_ac) {
          erase_edge(node_a, node_b);
        } else {
          erase_edge(node_a, node_c);
        }
      }
    }
  }
}

[[nodiscard]] SkeletonGraph skeletonizeDefectComponent(const core::Cell &cell,
                                                       const std::vector<std::size_t> &comp_atoms,
                                                       double d_nn) {
  SkeletonGraph skel;
  const auto &atoms = cell.atoms();
  const std::size_t n_comp = comp_atoms.size();
  const double cluster_rad_sq = (1.35 * d_nn) * (1.35 * d_nn);
  const double edge_rad_sq = (2.35 * d_nn) * (2.35 * d_nn);

  std::vector<std::uint8_t> assigned(n_comp, 0U);
  for (std::size_t idx = 0U; idx < n_comp; ++idx) {
    if (assigned[idx] != 0U) {
      continue;
    }
    const auto seed_pos = atoms[comp_atoms[idx]].position();
    double sum_x = 0.0;
    double sum_y = 0.0;
    double sum_z = 0.0;
    std::size_t count = 0U;
    for (std::size_t jdx = idx; jdx < n_comp; ++jdx) {
      if (assigned[jdx] != 0U) {
        continue;
      }
      const auto diff = cell.minimumImage(atoms[comp_atoms[jdx]].position() - seed_pos);
      if (static_cast<double>(math::dot(diff, diff)) <= cluster_rad_sq) {
        assigned[jdx] = 1U;
        sum_x += static_cast<double>(diff.x());
        sum_y += static_cast<double>(diff.y());
        sum_z += static_cast<double>(diff.z());
        ++count;
      }
    }
    const double inv_cnt = 1.0 / static_cast<double>(count);
    const math::Vector3<real_t> centroid{
        seed_pos.x() + static_cast<real_t>(sum_x * inv_cnt),
        seed_pos.y() + static_cast<real_t>(sum_y * inv_cnt),
        seed_pos.z() + static_cast<real_t>(sum_z * inv_cnt),
    };
    skel.nodes.push_back(centroid);
  }

  const std::size_t n_nodes = skel.nodes.size();
  skel.adj.resize(n_nodes);
  for (std::size_t u_id = 0U; u_id < n_nodes; ++u_id) {
    for (std::size_t v_id = u_id + 1U; v_id < n_nodes; ++v_id) {
      const auto delta = cell.minimumImage(skel.nodes[v_id] - skel.nodes[u_id]);
      if (static_cast<double>(math::dot(delta, delta)) <= edge_rad_sq) {
        skel.adj[u_id].push_back(v_id);
        skel.adj[v_id].push_back(u_id);
      }
    }
  }
  removeTriangleLongEdges(cell, skel);
  return skel;
}

struct ExtractedChain {
  std::vector<std::size_t> node_ids;
  bool is_closed{false};
};

void markSkeletonEdge(const SkeletonGraph &skel, std::vector<std::vector<std::uint8_t>> &used_edge,
                      std::size_t first, std::size_t second) {
  for (std::size_t idx = 0U; idx < skel.adj[first].size(); ++idx) {
    if (skel.adj[first][idx] == second) {
      used_edge[first][idx] = 1U;
    }
  }
  for (std::size_t idx = 0U; idx < skel.adj[second].size(); ++idx) {
    if (skel.adj[second][idx] == first) {
      used_edge[second][idx] = 1U;
    }
  }
}

[[nodiscard]] ExtractedChain traceSkeletonChain(const SkeletonGraph &skel,
                                                std::vector<std::vector<std::uint8_t>> &used_edge,
                                                std::size_t start_node, std::size_t next_node,
                                                bool allow_loop) {
  ExtractedChain chain;
  chain.node_ids.push_back(start_node);
  markSkeletonEdge(skel, used_edge, start_node, next_node);
  std::size_t prev = start_node;
  std::size_t cur = next_node;
  while (true) {
    chain.node_ids.push_back(cur);
    if (cur == start_node) {
      chain.is_closed = true;
      break;
    }
    if (skel.adj[cur].size() != 2U) {
      break;
    }
    const std::size_t next = (skel.adj[cur][0] == prev) ? skel.adj[cur][1] : skel.adj[cur][0];
    if (!allow_loop && next == start_node) {
      markSkeletonEdge(skel, used_edge, cur, next);
      chain.node_ids.push_back(next);
      chain.is_closed = true;
      break;
    }
    markSkeletonEdge(skel, used_edge, cur, next);
    prev = cur;
    cur = next;
  }
  return chain;
}

[[nodiscard]] std::vector<ExtractedChain> decomposeSkeletonChains(const SkeletonGraph &skel) {
  const std::size_t n_nodes = skel.nodes.size();
  std::vector<ExtractedChain> chains;
  std::vector<std::vector<std::uint8_t>> used_edge(n_nodes);
  for (std::size_t node_id = 0U; node_id < n_nodes; ++node_id) {
    used_edge[node_id].assign(skel.adj[node_id].size(), 0U);
  }

  for (std::size_t node_id = 0U; node_id < n_nodes; ++node_id) {
    if (skel.adj[node_id].size() == 2U || skel.adj[node_id].empty()) {
      continue;
    }
    for (std::size_t idx = 0U; idx < skel.adj[node_id].size(); ++idx) {
      if (used_edge[node_id][idx] == 0U) {
        chains.push_back(
            traceSkeletonChain(skel, used_edge, node_id, skel.adj[node_id][idx], false));
      }
    }
  }

  for (std::size_t node_id = 0U; node_id < n_nodes; ++node_id) {
    if (skel.adj[node_id].size() != 2U) {
      continue;
    }
    for (std::size_t idx = 0U; idx < skel.adj[node_id].size(); ++idx) {
      if (used_edge[node_id][idx] == 0U) {
        chains.push_back(
            traceSkeletonChain(skel, used_edge, node_id, skel.adj[node_id][idx], true));
      }
    }
  }
  return chains;
}

void smoothPolylinePeriodic(const core::Cell &cell, std::vector<math::Vector3<real_t>> &pts,
                            bool is_closed, float factor, std::size_t iterations) {
  if (pts.size() < 3U || factor <= 1e-4F || iterations == 0U) {
    return;
  }
  const std::size_t count = is_closed ? (pts.size() - 1U) : pts.size();
  if (count < 3U) {
    return;
  }
  const double alpha = std::clamp(static_cast<double>(factor), 0.0, 0.5);
  std::vector<math::Vector3<real_t>> next_pts = pts;

  for (std::size_t iter = 0U; iter < iterations; ++iter) {
    for (std::size_t idx = 0U; idx < count; ++idx) {
      if (!is_closed && (idx == 0U || idx + 1U == count)) {
        continue;
      }
      const std::size_t prev_i = (idx + count - 1U) % count;
      const std::size_t next_i = (idx + 1U) % count;
      const auto d_prev = cell.minimumImage(pts[prev_i] - pts[idx]);
      const auto d_next = cell.minimumImage(pts[next_i] - pts[idx]);
      const auto avg = (d_prev + d_next) * static_cast<real_t>(0.5 * alpha);
      next_pts[idx] = pts[idx] + avg;
    }
    if (is_closed) {
      next_pts[count] = next_pts[0];
    }
    pts.swap(next_pts);
  }
}

struct ShellAtom {
  std::size_t atom_idx{0U};
  double angle{0.0};
  double radius{0.0};
};

struct BurgersIntegrationResult {
  bool valid{false};
  Vec3d burgers_crystal{0.0, 0.0, 0.0};
  Quat4d local_quat{1.0, 0.0, 0.0, 0.0};
};

[[nodiscard]] double wrapPi(double angle) noexcept {
  constexpr double K_PI = std::numbers::pi;
  constexpr double K_TWO_PI = 2.0 * K_PI;
  while (angle > K_PI) {
    angle -= K_TWO_PI;
  }
  while (angle <= -K_PI) {
    angle += K_TWO_PI;
  }
  return angle;
}

struct WindingBfsState {
  std::vector<std::size_t> dist;
  std::vector<std::size_t> parent;
  std::vector<Vec3d> edge_vec;
  std::queue<std::size_t> queue;
};

[[nodiscard]] int computeBranchCrossingDelta(double cur_ang, double nb_ang) noexcept {
  if (cur_ang > 0.0 && nb_ang <= 0.0 && (nb_ang - cur_ang) < -std::numbers::pi) {
    return 1;
  }
  if (cur_ang <= 0.0 && nb_ang > 0.0 && (nb_ang - cur_ang) > std::numbers::pi) {
    return -1;
  }
  return 0;
}

[[nodiscard]] std::size_t
expandWindingBfsNode(const std::vector<ShellAtom> &shell,
                     const std::unordered_map<std::size_t, std::size_t> &atom_to_shell,
                     const std::vector<std::vector<GoodEdge>> &good_graph, std::size_t start_sh,
                     std::size_t cur_state, WindingBfsState &bfs_state) {
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  const std::size_t n_shell = shell.size();
  const std::size_t cur_hops = bfs_state.dist[cur_state];
  const std::size_t cur_cross = cur_state / n_shell;
  const std::size_t cur_sh = cur_state % n_shell;
  const double cur_ang = shell[cur_sh].angle;

  for (const auto &edge : good_graph[shell[cur_sh].atom_idx]) {
    const auto map_it = atom_to_shell.find(edge.target);
    if (map_it == atom_to_shell.end()) {
      continue;
    }
    const std::size_t nb_sh = map_it->second;
    const double nb_ang = shell[nb_sh].angle;
    if (wrapPi(nb_ang - cur_ang) < -0.45) {
      continue;
    }
    const int next_cross = static_cast<int>(cur_cross) + computeBranchCrossingDelta(cur_ang, nb_ang);
    if (next_cross < 0 || next_cross > 1) {
      continue;
    }
    const std::size_t nb_state = (static_cast<std::size_t>(next_cross) * n_shell) + nb_sh;
    if (nb_sh == start_sh && next_cross == 1 && cur_hops + 1U >= 3U) {
      bfs_state.parent[nb_state] = cur_state;
      bfs_state.edge_vec[nb_state] = edge.ideal_vec;
      return nb_state;
    }
    if (bfs_state.dist[nb_state] == K_NONE) {
      bfs_state.dist[nb_state] = cur_hops + 1U;
      bfs_state.parent[nb_state] = cur_state;
      bfs_state.edge_vec[nb_state] = edge.ideal_vec;
      bfs_state.queue.push(nb_state);
    }
  }
  return K_NONE;
}

[[nodiscard]] BurgersIntegrationResult
runWindingOneBfs(const std::vector<ShellAtom> &shell,
                 const std::unordered_map<std::size_t, std::size_t> &atom_to_shell,
                 const std::vector<std::vector<GoodEdge>> &good_graph,
                 const std::vector<Quat4d> &aligned_q, std::size_t start_sh,
                 std::size_t max_hops) {
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  const std::size_t n_states = shell.size() * 2U;
  WindingBfsState bfs_state;
  bfs_state.dist.assign(n_states, K_NONE);
  bfs_state.parent.assign(n_states, K_NONE);
  bfs_state.edge_vec.assign(n_states, {0.0, 0.0, 0.0});
  bfs_state.dist[start_sh] = 0U;
  bfs_state.queue.push(start_sh);

  std::size_t goal_state = K_NONE;
  while (!bfs_state.queue.empty() && goal_state == K_NONE) {
    const std::size_t cur_state = bfs_state.queue.front();
    bfs_state.queue.pop();
    if (bfs_state.dist[cur_state] >= max_hops) {
      continue;
    }
    goal_state =
        expandWindingBfsNode(shell, atom_to_shell, good_graph, start_sh, cur_state, bfs_state);
  }

  if (goal_state == K_NONE) {
    return {};
  }

  Vec3d sum_ideal{0.0, 0.0, 0.0};
  std::size_t trace = goal_state;
  while (trace != start_sh && trace != K_NONE) {
    sum_ideal[0] += bfs_state.edge_vec[trace][0];
    sum_ideal[1] += bfs_state.edge_vec[trace][1];
    sum_ideal[2] += bfs_state.edge_vec[trace][2];
    trace = bfs_state.parent[trace];
  }
  return BurgersIntegrationResult{
      .valid = true,
      .burgers_crystal = {-sum_ideal[0], -sum_ideal[1], -sum_ideal[2]},
      .local_quat = aligned_q[shell[start_sh].atom_idx],
  };
}

[[nodiscard]] BurgersIntegrationResult
integrateSegmentBurgers(const core::Cell &cell, const std::vector<std::uint8_t> &defect_mask,
                        const std::vector<std::vector<GoodEdge>> &good_graph,
                        const std::vector<Quat4d> &aligned_q, const math::Vector3<real_t> &center,
                        const Vec3d &tangent_in, double lat_a, std::size_t max_hops) {
  const Vec3d tangent = normalize3(tangent_in);
  const Vec3d ref_axis = (std::abs(tangent[0]) < 0.8) ? Vec3d{1.0, 0.0, 0.0} : Vec3d{0.0, 1.0, 0.0};
  const Vec3d u_axis = normalize3(cross3(tangent, ref_axis));
  const Vec3d v_axis = normalize3(cross3(tangent, u_axis));

  const double min_r = 0.40 * lat_a;
  const double max_r = 3.20 * lat_a;
  const double max_z = 1.45 * lat_a;
  const auto &atoms = cell.atoms();

  std::vector<ShellAtom> shell;
  std::unordered_map<std::size_t, std::size_t> atom_to_shell;
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    if (defect_mask[idx] != 0U) {
      continue;
    }
    const auto diff = cell.minimumImage(atoms[idx].position() - center);
    const Vec3d d_vec{static_cast<double>(diff.x()), static_cast<double>(diff.y()),
                      static_cast<double>(diff.z())};
    const double z_proj = dot3(d_vec, tangent);
    if (std::abs(z_proj) > max_z) {
      continue;
    }
    const double u_proj = dot3(d_vec, u_axis);
    const double v_proj = dot3(d_vec, v_axis);
    const double rad = std::hypot(u_proj, v_proj);
    if (rad < min_r || rad > max_r) {
      continue;
    }
    atom_to_shell.emplace(idx, shell.size());
    shell.push_back(ShellAtom{.atom_idx = idx, .angle = std::atan2(v_proj, u_proj), .radius = rad});
  }

  if (shell.size() < 4U) {
    return {};
  }

  std::vector<std::size_t> start_order(shell.size());
  for (std::size_t idx = 0U; idx < shell.size(); ++idx) {
    start_order[idx] = idx;
  }
  std::ranges::sort(start_order, [&shell](std::size_t lhs, std::size_t rhs) {
    return shell[lhs].radius < shell[rhs].radius;
  });

  const std::size_t max_trials = std::min<std::size_t>(start_order.size(), 10U);
  for (std::size_t trial = 0U; trial < max_trials; ++trial) {
    const auto res = runWindingOneBfs(shell, atom_to_shell, good_graph, aligned_q,
                                      start_order[trial], max_hops);
    if (res.valid) {
      return res;
    }
  }
  return {};
}

void emitSegmentTubes(const core::Cell &cell, const DislocationSegment &seg, float tube_radius,
                      std::vector<render3d::ArrowInstance> &tubes) {
  if (seg.points.size() < 2U) {
    return;
  }
  for (std::size_t idx = 0U; idx + 1U < seg.points.size(); ++idx) {
    const math::Vector3<real_t> p0{static_cast<real_t>(seg.points[idx][0]),
                                   static_cast<real_t>(seg.points[idx][1]),
                                   static_cast<real_t>(seg.points[idx][2])};
    const math::Vector3<real_t> p1{static_cast<real_t>(seg.points[idx + 1U][0]),
                                   static_cast<real_t>(seg.points[idx + 1U][1]),
                                   static_cast<real_t>(seg.points[idx + 1U][2])};
    const auto delta = cell.minimumImage(p1 - p0);
    const math::Vector3<float> raw_delta{seg.points[idx + 1U][0] - seg.points[idx][0],
                                         seg.points[idx + 1U][1] - seg.points[idx][1],
                                         seg.points[idx + 1U][2] - seg.points[idx][2]};
    if (math::norm(raw_delta) > static_cast<float>(math::norm(delta)) * 1.5F + 0.1F) {
      continue; // Skip periodic wrap-around jump
    }
    const auto to_byte = [](float val) {
      return static_cast<std::uint8_t>(std::clamp(std::lround(val * 255.0F), 0L, 255L));
    };
    tubes.push_back(render3d::ArrowInstance{
        .origin = {seg.points[idx][0], seg.points[idx][1], seg.points[idx][2]},
        .vector = {toFloat(delta.x()), toFloat(delta.y()), toFloat(delta.z())},
        .shaft_radius = tube_radius,
        .head_radius = 0.0F,
        .head_length_ratio = 0.0F,
        .color =
            {.r = to_byte(seg.color[0]),
             .g = to_byte(seg.color[1]),
             .b = to_byte(seg.color[2]),
             .a = 255U},
    });
  }
}

[[nodiscard]] double chainEndpointSign(const ExtractedChain &chain, std::size_t node_id) noexcept {
  if (chain.node_ids.front() == node_id) {
    return 1.0;
  }
  if (chain.node_ids.back() == node_id) {
    return -1.0;
  }
  return 0.0;
}

void buildJunctions(const SkeletonGraph &skel, const std::vector<ExtractedChain> &chains,
                    const std::vector<std::size_t> &chain_to_seg,
                    const std::vector<DislocationSegment> &segments,
                    std::vector<DislocationJunction> &junctions) {
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  for (std::size_t node_id = 0U; node_id < skel.nodes.size(); ++node_id) {
    if (skel.adj[node_id].size() < 3U) {
      continue;
    }
    DislocationJunction junc;
    junc.position = {toFloat(skel.nodes[node_id].x()), toFloat(skel.nodes[node_id].y()),
                     toFloat(skel.nodes[node_id].z())};
    for (std::size_t c_idx = 0U; c_idx < chains.size(); ++c_idx) {
      const std::size_t seg_idx = chain_to_seg[c_idx];
      if (seg_idx == K_NONE || chains[c_idx].is_closed || chains[c_idx].node_ids.size() < 2U) {
        continue;
      }
      const double sign = chainEndpointSign(chains[c_idx], node_id);
      if (sign == 0.0) {
        continue;
      }
      junc.incident_segment_ids.push_back(segments[seg_idx].id);
      junc.net_burgers_crystal[0] += sign * segments[seg_idx].burgers_vector_crystal[0];
      junc.net_burgers_crystal[1] += sign * segments[seg_idx].burgers_vector_crystal[1];
      junc.net_burgers_crystal[2] += sign * segments[seg_idx].burgers_vector_crystal[2];
    }
    if (junc.incident_segment_ids.size() >= 2U) {
      junctions.push_back(std::move(junc));
    }
  }
}

[[nodiscard]] DislocationType classifyFccBurgers(double b_sq) noexcept {
  if (std::abs(b_sq - 0.5) < 0.04) {
    return DislocationType::FCC_Perfect_110;
  }
  if (std::abs(b_sq - (1.0 / 6.0)) < 0.025) {
    return DislocationType::FCC_Shockley_112;
  }
  if (std::abs(b_sq - (1.0 / 18.0)) < 0.015) {
    return DislocationType::FCC_StairRod_110;
  }
  if (std::abs(b_sq - (1.0 / 9.0)) < 0.015) {
    return DislocationType::FCC_Hirth_100;
  }
  if (std::abs(b_sq - (1.0 / 3.0)) < 0.03) {
    return DislocationType::FCC_Frank_111;
  }
  return DislocationType::Other;
}

[[nodiscard]] DislocationType classifyBccBurgers(double b_sq) noexcept {
  if (std::abs(b_sq - 0.75) < 0.05) {
    return DislocationType::BCC_Half111;
  }
  if (std::abs(b_sq - 1.0) < 0.06) {
    return DislocationType::BCC_100;
  }
  if (std::abs(b_sq - 2.0) < 0.08) {
    return DislocationType::BCC_110;
  }
  return DislocationType::Other;
}

[[nodiscard]] DislocationType classifyHcpBurgers(const Vec3d &burgers_crystal) noexcept {
  const double bz_abs = std::abs(burgers_crystal[2]);
  const double basal_sq =
      (burgers_crystal[0] * burgers_crystal[0]) + (burgers_crystal[1] * burgers_crystal[1]);
  if (bz_abs < 0.25 && std::abs(basal_sq - 1.0) < 0.12) {
    return DislocationType::HCP_Basal_a;
  }
  if (bz_abs > 1.2 && basal_sq < 0.25) {
    return DislocationType::HCP_Prismatic_c;
  }
  if (bz_abs > 1.2 && basal_sq >= 0.5) {
    return DislocationType::HCP_Pyramidal_ca;
  }
  return DislocationType::Other;
}

[[nodiscard]] double nearestNeighborSpacing(DXACrystalStructure structure, double lat_a) noexcept {
  if (structure == DXACrystalStructure::FCC) {
    return lat_a / std::sqrt(2.0);
  }
  if (structure == DXACrystalStructure::BCC) {
    return 0.5 * std::sqrt(3.0) * lat_a;
  }
  return lat_a;
}

[[nodiscard]] std::vector<std::vector<std::size_t>>
collectCoreComponents(const std::vector<std::uint8_t> &defect_mask,
                      const std::vector<std::vector<std::size_t>> &adj) {
  const std::size_t n_atoms = defect_mask.size();
  std::vector<std::uint8_t> comp_vis(n_atoms, 0U);
  std::vector<std::vector<std::size_t>> components;

  for (std::size_t seed = 0U; seed < n_atoms; ++seed) {
    if (defect_mask[seed] != 1U || comp_vis[seed] != 0U) {
      continue;
    }
    std::vector<std::size_t> comp_atoms;
    std::queue<std::size_t> bfs;
    comp_vis[seed] = 1U;
    bfs.push(seed);
    while (!bfs.empty()) {
      const std::size_t cur = bfs.front();
      bfs.pop();
      comp_atoms.push_back(cur);
      for (const std::size_t nb_idx : adj[cur]) {
        if (defect_mask[nb_idx] == 1U && comp_vis[nb_idx] == 0U) {
          comp_vis[nb_idx] = 1U;
          bfs.push(nb_idx);
        }
      }
    }
    if (comp_atoms.size() >= 4U) {
      components.push_back(std::move(comp_atoms));
    }
  }
  return components;
}

struct DxaAnalyzeContext {
  const core::Cell *cell{nullptr};
  const std::vector<std::vector<GoodEdge>> *good_graph{nullptr};
  const std::vector<Quat4d> *aligned_q{nullptr};
  DXACrystalStructure structure{DXACrystalStructure::FCC};
  double lat_a{0.0};
  double d_nn{0.0};
  DXAParams params;
};

void processDefectComponent(const DxaAnalyzeContext &ctx,
                            const std::vector<std::size_t> &comp_atoms, DXAResult &result) {
  const core::Cell &cell = *ctx.cell;
  const SkeletonGraph skel = skeletonizeDefectComponent(cell, comp_atoms, ctx.d_nn);
  const auto chains = decomposeSkeletonChains(skel);
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  std::vector<std::size_t> chain_to_seg(chains.size(), K_NONE);

  for (std::size_t c_idx = 0U; c_idx < chains.size(); ++c_idx) {
    const auto &chain = chains[c_idx];
    if (chain.node_ids.size() < 2U) {
      continue;
    }
    std::vector<math::Vector3<real_t>> pts;
    pts.reserve(chain.node_ids.size());
    for (const std::size_t nid : chain.node_ids) {
      pts.push_back(skel.nodes[nid]);
    }
    smoothPolylinePeriodic(cell, pts, chain.is_closed, ctx.params.line_smoothing_factor,
                           ctx.params.smoothing_iterations);

    const std::size_t mid = pts.size() / 2U;
    const std::size_t prev_i = (mid > 0U) ? (mid - 1U) : 0U;
    const std::size_t next_i = (mid + 1U < pts.size()) ? (mid + 1U) : (pts.size() - 1U);
    const auto tan_r = cell.minimumImage(pts[next_i] - pts[prev_i]);
    const Vec3d tangent{static_cast<double>(tan_r.x()), static_cast<double>(tan_r.y()),
                        static_cast<double>(tan_r.z())};

    const auto b_res = integrateSegmentBurgers(cell, result.atom_defect_mask, *ctx.good_graph,
                                               *ctx.aligned_q, pts[mid], tangent, ctx.lat_a,
                                               ctx.params.max_trial_circuit_size);
    if (!b_res.valid || norm3(b_res.burgers_crystal) < 0.08) {
      continue;
    }

    DislocationSegment seg;
    seg.id = result.segments.size();
    seg.burgers_vector_crystal = b_res.burgers_crystal;
    const Mat3d rot = quatToRotMat(b_res.local_quat);
    const Vec3d b_rot = mulMatVec(rot, b_res.burgers_crystal);
    seg.burgers_vector_spatial = {b_rot[0] * ctx.lat_a, b_rot[1] * ctx.lat_a, b_rot[2] * ctx.lat_a};
    seg.type = DXACalculator::classifyBurgersVector(ctx.structure, seg.burgers_vector_crystal);
    seg.color = DXACalculator::typeColor(seg.type);
    seg.is_closed_loop = chain.is_closed;
    seg.points.reserve(pts.size());
    for (const auto &pt_r : pts) {
      seg.points.push_back({toFloat(pt_r.x()), toFloat(pt_r.y()), toFloat(pt_r.z())});
    }
    for (std::size_t idx = 0U; idx + 1U < pts.size(); ++idx) {
      const auto d_seg = cell.minimumImage(pts[idx + 1U] - pts[idx]);
      seg.length_ang += static_cast<double>(math::norm(d_seg));
    }

    result.total_line_length_ang += seg.length_ang;
    result.length_by_type_ang[seg.type] += seg.length_ang;
    emitSegmentTubes(cell, seg, ctx.params.tube_radius, result.dislocation_tubes);
    chain_to_seg[c_idx] = result.segments.size();
    result.segments.push_back(std::move(seg));
  }

  buildJunctions(skel, chains, chain_to_seg, result.segments, result.junctions);
}

} // namespace

DislocationType
DXACalculator::classifyBurgersVector(DXACrystalStructure structure,
                                     const std::array<double, 3> &burgers_crystal) noexcept {
  const double b_sq = dot3(burgers_crystal, burgers_crystal);
  if (b_sq < 1e-3) {
    return DislocationType::Other;
  }
  if (structure == DXACrystalStructure::FCC) {
    return classifyFccBurgers(b_sq);
  }
  if (structure == DXACrystalStructure::BCC) {
    return classifyBccBurgers(b_sq);
  }
  if (structure == DXACrystalStructure::HCP) {
    return classifyHcpBurgers(burgers_crystal);
  }
  return DislocationType::Other;
}

std::string_view DXACalculator::typeName(DislocationType type) noexcept {
  switch (type) {
  case DislocationType::FCC_Perfect_110:
    return "1/2<110> (Perfect)";
  case DislocationType::FCC_Shockley_112:
    return "1/6<112> (Shockley)";
  case DislocationType::FCC_StairRod_110:
    return "1/6<110> (Stair-rod)";
  case DislocationType::FCC_Hirth_100:
    return "1/3<100> (Hirth)";
  case DislocationType::FCC_Frank_111:
    return "1/3<111> (Frank)";
  case DislocationType::BCC_Half111:
    return "1/2<111>";
  case DislocationType::BCC_100:
    return "<100>";
  case DislocationType::BCC_110:
    return "<110>";
  case DislocationType::HCP_Basal_a:
    return "1/3<11-20> (<a>)";
  case DislocationType::HCP_Pyramidal_ca:
    return "1/3<11-23> (<c+a>)";
  case DislocationType::HCP_Prismatic_c:
    return "<0001> (<c>)";
  case DislocationType::Other:
  default:
    return "Other";
  }
}

std::array<float, 3> DXACalculator::typeColor(DislocationType type) noexcept {
  switch (type) {
  case DislocationType::FCC_Perfect_110:
    return {0.15F, 0.35F, 0.95F}; // Blue
  case DislocationType::FCC_Shockley_112:
    return {0.15F, 0.85F, 0.25F}; // Green
  case DislocationType::FCC_StairRod_110:
    return {0.85F, 0.25F, 0.85F}; // Magenta
  case DislocationType::FCC_Hirth_100:
    return {0.95F, 0.85F, 0.15F}; // Yellow
  case DislocationType::FCC_Frank_111:
    return {0.15F, 0.85F, 0.85F}; // Cyan
  case DislocationType::BCC_Half111:
    return {0.15F, 0.80F, 0.25F}; // Green
  case DislocationType::BCC_100:
    return {0.90F, 0.20F, 0.65F}; // Pink/Magenta
  case DislocationType::BCC_110:
    return {0.15F, 0.45F, 0.95F}; // Blue
  case DislocationType::HCP_Basal_a:
    return {0.15F, 0.80F, 0.30F}; // Green
  case DislocationType::HCP_Pyramidal_ca:
    return {0.95F, 0.55F, 0.15F}; // Orange
  case DislocationType::HCP_Prismatic_c:
    return {0.20F, 0.45F, 0.95F}; // Blue
  case DislocationType::Other:
  default:
    return {0.90F, 0.20F, 0.20F}; // Red
  }
}

DXAResult DXACalculator::analyze(const core::Cell &cell, DXAParams params) {
  DXAResult result;
  const std::size_t n_atoms = cell.atomCount();
  if (n_atoms < 8U) {
    return result;
  }

  PTMParams ptm_params;
  ptm_params.rmsd_cutoff = params.ptm_rmsd_cutoff;
  ptm_params.enable_ico = false;
  ptm_params.enable_sc = false;
  ptm_params.enable_cubic_diamond = false;
  ptm_params.enable_hex_diamond = false;
  const PTMResult ptm = PTMCalculator::calculatePerAtom(cell, ptm_params);

  const DXACrystalStructure structure = (params.crystal_structure == DXACrystalStructure::Auto)
                                            ? detectMajorityStructure(ptm)
                                            : params.crystal_structure;
  const PTMStructureType target_ptm = toPtmType(structure);
  result.detected_structure = structure;
  result.lattice_constant_ang = computeLatticeConstant(ptm, target_ptm, structure);
  if (result.lattice_constant_ang <= 1e-4) {
    return result;
  }

  result.atom_defect_mask.assign(n_atoms, 0U);
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    if (ptm.structure_types[idx] == target_ptm) {
      result.atom_defect_mask[idx] = 0U;
    } else if (structure == DXACrystalStructure::FCC &&
               ptm.structure_types[idx] == PTMStructureType::HCP) {
      result.atom_defect_mask[idx] = 2U; // Stacking fault
      ++result.defect_atom_count;
    } else {
      result.atom_defect_mask[idx] = 1U; // Dislocation core
      ++result.defect_atom_count;
    }
  }

  const double lat_a = result.lattice_constant_ang;
  const double d_nn = nearestNeighborSpacing(structure, lat_a);
  const double nb_cutoff =
      (structure == DXACrystalStructure::BCC) ? (1.18 * lat_a) : (1.28 * d_nn);
  const auto adj = buildNeighborList(cell, nb_cutoff);
  const auto aligned_q = alignGoodOrientations(ptm, result.atom_defect_mask, adj, structure);
  const auto good_graph =
      buildElasticMappingGraph(cell, result.atom_defect_mask, adj, aligned_q, structure, lat_a);

  const DxaAnalyzeContext ctx{
      .cell = &cell,
      .good_graph = &good_graph,
      .aligned_q = &aligned_q,
      .structure = structure,
      .lat_a = lat_a,
      .d_nn = d_nn,
      .params = params,
  };
  for (const auto &comp_atoms : collectCoreComponents(result.atom_defect_mask, adj)) {
    processDefectComponent(ctx, comp_atoms, result);
  }

  const auto vol_ang3 = static_cast<double>(cell.volume());
  if (vol_ang3 > 1e-6) {
    result.dislocation_density_m2 = (result.total_line_length_ang / vol_ang3) * 1.0e20;
  }
  return result;
}

DXAResult DXACalculator::analyzeAndWriteProperties(core::Cell &cell, DXAParams params) {
  DXAResult res = analyze(cell, params);
  if (res.atom_defect_mask.size() == cell.atomCount()) {
    auto &col = cell.properties().addColumn("dxa.defect_mask", core::PropertyType::UInt8,
                                            cell.atomCount());
    const auto span = col.asUInt8();
    std::ranges::copy(res.atom_defect_mask, span.begin());
  }
  return res;
}

void DXACalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                   const analysis::AnalysisSettings & /*settings*/) const {
  const DXAResult res = analyze(dists.cell());
  analysis::Histogram hist;
  hist.title = "Dislocation Line Length by Burgers Family";
  hist.x_label = "Dislocation Type";
  hist.x_unit = "type";
  hist.y_label = "Line Length";
  hist.y_unit = "A";
  constexpr std::size_t K_NUM_TYPES = 12U;
  hist.bins.resize(K_NUM_TYPES);
  std::vector<real_t> lengths(K_NUM_TYPES, static_cast<real_t>(0.0));
  for (std::size_t idx = 0U; idx < K_NUM_TYPES; ++idx) {
    hist.bins[idx] = static_cast<real_t>(idx);
    const auto d_type = static_cast<DislocationType>(idx);
    if (const auto iter = res.length_by_type_ang.find(d_type);
        iter != res.length_by_type_ang.end()) {
      lengths[idx] = static_cast<real_t>(iter->second);
    }
  }
  hist.partials["Total"] = std::move(lengths);
  dists.addHistogram("DXA", std::move(hist));
}

} // namespace correlation::calculators
