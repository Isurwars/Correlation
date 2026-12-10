/**
 * @file DxaReferenceLattices.cpp
 * @brief Ideal crystal lattices, symmetry groups, periodic neighbor grid, and elastic mapping graph
 * for DXA.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/detail/DxaInternal.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <queue>
#include <vector>

namespace correlation::calculators::dxa_detail {

namespace {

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
    const double dot_val =
        (ref_q[0] * cand[0]) + (ref_q[1] * cand[1]) + (ref_q[2] * cand[2]) + (ref_q[3] * cand[3]);
    if (std::abs(dot_val) > best_abs_dot) {
      best_abs_dot = std::abs(dot_val);
      best_q = (dot_val >= 0.0) ? cand : Quat4d{-cand[0], -cand[1], -cand[2], -cand[3]};
    }
  }
  return normalizeQuat(best_q);
}

[[nodiscard]] std::vector<Vec3d> idealLatticeVectors(DXACrystalStructure structure) {
  if (structure == DXACrystalStructure::FCC) {
    return {
        {0.5, 0.5, 0.0}, {0.5, -0.5, 0.0}, {-0.5, 0.5, 0.0}, {-0.5, -0.5, 0.0},
        {0.5, 0.0, 0.5}, {0.5, 0.0, -0.5}, {-0.5, 0.0, 0.5}, {-0.5, 0.0, -0.5},
        {0.0, 0.5, 0.5}, {0.0, 0.5, -0.5}, {0.0, -0.5, 0.5}, {0.0, -0.5, -0.5},
    };
  }
  if (structure == DXACrystalStructure::BCC) {
    return {
        {0.5, 0.5, 0.5},  {0.5, 0.5, -0.5},  {0.5, -0.5, 0.5},  {0.5, -0.5, -0.5},
        {-0.5, 0.5, 0.5}, {-0.5, 0.5, -0.5}, {-0.5, -0.5, 0.5}, {-0.5, -0.5, -0.5},
        {1.0, 0.0, 0.0},  {-1.0, 0.0, 0.0},  {0.0, 1.0, 0.0},   {0.0, -1.0, 0.0},
        {0.0, 0.0, 1.0},  {0.0, 0.0, -1.0},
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
    const std::size_t nb_z =
        (bin_z + grid.grid_z + static_cast<std::size_t>(delta_z)) % grid.grid_z;
    for (int delta_y = -1; delta_y <= 1; ++delta_y) {
      const std::size_t nb_y =
          (bin_y + grid.grid_y + static_cast<std::size_t>(delta_y)) % grid.grid_y;
      for (int delta_x = -1; delta_x <= 1; ++delta_x) {
        const std::size_t nb_x =
            (bin_x + grid.grid_x + static_cast<std::size_t>(delta_x)) % grid.grid_x;
        for (const std::size_t nb_idx : grid.bins[grid.index(nb_x, nb_y, nb_z)]) {
          if (nb_idx <= atom_idx) {
            continue;
          }
          const auto diff =
              cell.minimumImage(atoms[nb_idx].position() - atoms[atom_idx].position());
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

} // namespace

PTMStructureType toPtmType(DXACrystalStructure structure) noexcept {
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

DXACrystalStructure detectMajorityStructure(const PTMResult &ptm) noexcept {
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

double computeLatticeConstant(const PTMResult &ptm, PTMStructureType target_ptm,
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

double nearestNeighborSpacing(DXACrystalStructure structure, double lat_a) noexcept {
  if (structure == DXACrystalStructure::FCC) {
    return lat_a / std::sqrt(2.0);
  }
  if (structure == DXACrystalStructure::BCC) {
    return 0.5 * std::sqrt(3.0) * lat_a;
  }
  return lat_a;
}

std::vector<std::vector<std::size_t>> buildNeighborList(const core::Cell &cell, double cutoff) {
  const auto &atoms = cell.atoms();
  const std::size_t n_atoms = atoms.size();
  std::vector<std::vector<std::size_t>> adj(n_atoms);
  if (n_atoms < 2U || cutoff <= 1e-6) {
    return adj;
  }

  const auto &lat = cell.latticeVectors();
  SpatialBinGrid grid;
  grid.grid_x = std::max<std::size_t>(
      1U, static_cast<std::size_t>(static_cast<double>(math::norm(lat[0])) / cutoff));
  grid.grid_y = std::max<std::size_t>(
      1U, static_cast<std::size_t>(static_cast<double>(math::norm(lat[1])) / cutoff));
  grid.grid_z = std::max<std::size_t>(
      1U, static_cast<std::size_t>(static_cast<double>(math::norm(lat[2])) / cutoff));
  grid.bins.resize(grid.grid_x * grid.grid_y * grid.grid_z);
  grid.atom_bin.resize(n_atoms);

  const auto &inv_lat = cell.inverseLatticeVectors();
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    const auto frac = inv_lat * atoms[idx].position();
    const std::size_t bin_x = std::min(
        grid.grid_x - 1U, static_cast<std::size_t>(wrapUnitInterval(static_cast<double>(frac.x())) *
                                                   static_cast<double>(grid.grid_x)));
    const std::size_t bin_y = std::min(
        grid.grid_y - 1U, static_cast<std::size_t>(wrapUnitInterval(static_cast<double>(frac.y())) *
                                                   static_cast<double>(grid.grid_y)));
    const std::size_t bin_z = std::min(
        grid.grid_z - 1U, static_cast<std::size_t>(wrapUnitInterval(static_cast<double>(frac.z())) *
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

std::vector<Quat4d> alignGoodOrientations(const PTMResult &ptm,
                                          const std::vector<std::uint8_t> &defect_mask,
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

std::vector<std::vector<GoodEdge>>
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

} // namespace correlation::calculators::dxa_detail
