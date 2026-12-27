/**
 * @file BaderAnalyzer.cpp
 * @brief Implementation of periodic near-grid steepest-ascent Bader charge analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/BaderAnalyzer.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <unordered_map>
#include <utility>
#include <vector>

namespace correlation::calculators::volumetric {

namespace {

struct NeighborStep {
  int64_t dx{0};
  int64_t dy{0};
  int64_t dz{0};
  double inv_dist{0.0};
};

[[nodiscard]] std::vector<NeighborStep>
buildNeighborSteps(const core::VolumetricGrid &grid) {
  const auto &lat = grid.cell().latticeVectors();
  const auto dims = grid.dims();
  const double inv_nx = 1.0 / static_cast<double>(dims[0]);
  const double inv_ny = 1.0 / static_cast<double>(dims[1]);
  const double inv_nz = 1.0 / static_cast<double>(dims[2]);

  std::vector<NeighborStep> steps;
  steps.reserve(26U);
  for (int64_t dx = -1; dx <= 1; ++dx) {
    for (int64_t dy = -1; dy <= 1; ++dy) {
      for (int64_t dz = -1; dz <= 1; ++dz) {
        if (dx == 0 && dy == 0 && dz == 0) {
          continue;
        }
        const math::Vector3<real_t> disp =
            lat[0] * static_cast<real_t>(static_cast<double>(dx) * inv_nx) +
            lat[1] * static_cast<real_t>(static_cast<double>(dy) * inv_ny) +
            lat[2] * static_cast<real_t>(static_cast<double>(dz) * inv_nz);
        const auto dist = static_cast<double>(math::norm(disp));
        if (dist > 0.0) {
          steps.push_back(NeighborStep{.dx = dx, .dy = dy, .dz = dz, .inv_dist = 1.0 / dist});
        }
      }
    }
  }
  return steps;
}

[[nodiscard]] int64_t findSteepestNeighbor(const core::VolumetricGrid &grid,
                                           const std::vector<NeighborStep> &steps, int64_t grid_x,
                                           int64_t grid_y, int64_t grid_z,
                                           double center_val) noexcept {
  const auto &data = grid.data();
  double best_grad = 0.0;
  int64_t best_idx = -1;

  for (const auto &step : steps) {
    const size_t nb_idx =
        grid.wrappedIndex(grid_x + step.dx, grid_y + step.dy, grid_z + step.dz);
    const double diff = data[nb_idx] - center_val;
    if (diff > 0.0) {
      const double grad = diff * step.inv_dist;
      if (grad > best_grad) {
        best_grad = grad;
        best_idx = static_cast<int64_t>(nb_idx);
      }
    }
  }
  return best_idx;
}

[[nodiscard]] std::vector<int64_t>
computeAscentParents(const core::VolumetricGrid &grid, const std::vector<NeighborStep> &steps,
                     double vacuum_tol) {
  const auto dims = grid.dims();
  const auto &data = grid.data();
  std::vector<int64_t> parents(grid.size(), -1);

  for (size_t ix = 0; ix < dims[0]; ++ix) {
    for (size_t iy = 0; iy < dims[1]; ++iy) {
      for (size_t iz = 0; iz < dims[2]; ++iz) {
        const size_t idx = (ix * dims[1] + iy) * dims[2] + iz;
        const double val = data[idx];
        if (val < vacuum_tol) {
          parents[idx] = -1;
          continue;
        }
        const int64_t steepest = findSteepestNeighbor(grid, steps, static_cast<int64_t>(ix),
                                                      static_cast<int64_t>(iy),
                                                      static_cast<int64_t>(iz), val);
        parents[idx] = (steepest >= 0) ? steepest : static_cast<int64_t>(idx);
      }
    }
  }
  return parents;
}

[[nodiscard]] int64_t resolveBasinRoot(std::vector<int64_t> &parents, int64_t start_idx) noexcept {
  int64_t curr = start_idx;
  while (curr >= 0 && parents[static_cast<size_t>(curr)] != curr) {
    curr = parents[static_cast<size_t>(curr)];
  }
  const int64_t root = curr;
  curr = start_idx;
  while (curr >= 0 && parents[static_cast<size_t>(curr)] != root) {
    const int64_t next = parents[static_cast<size_t>(curr)];
    parents[static_cast<size_t>(curr)] = root;
    curr = next;
  }
  return root;
}

[[nodiscard]] int32_t findNearestAtomIndex(const core::Cell &cell,
                                           const math::Vector3<real_t> &cart_pos) noexcept {
  double best_sq = std::numeric_limits<double>::max();
  int32_t best_atom = 0;
  for (size_t idx = 0; idx < cell.atomCount(); ++idx) {
    const auto diff = cell.minimumImage(cart_pos - cell.atoms()[idx].position());
    const auto dsq = static_cast<double>(math::dot(diff, diff));
    if (dsq < best_sq) {
      best_sq = dsq;
      best_atom = static_cast<int32_t>(idx);
    }
  }
  return best_atom;
}

[[nodiscard]] math::Vector3<real_t> linearIndexToCartesian(const core::VolumetricGrid &grid,
                                                           size_t linear_idx) noexcept {
  const auto dims = grid.dims();
  const size_t grid_z = linear_idx % dims[2];
  const size_t tmp = linear_idx / dims[2];
  const size_t grid_y = tmp % dims[1];
  const size_t grid_x = tmp / dims[1];

  const math::Vector3<real_t> frac{
      static_cast<real_t>(static_cast<double>(grid_x) / static_cast<double>(dims[0])),
      static_cast<real_t>(static_cast<double>(grid_y) / static_cast<double>(dims[1])),
      static_cast<real_t>(static_cast<double>(grid_z) / static_cast<double>(dims[2])),
  };
  return grid.cell().latticeVectors() * frac;
}

} // namespace

std::expected<BaderResult, std::string> BaderAnalyzer::analyze(const core::VolumetricGrid &grid,
                                                               const BaderOptions &options) {
  if (grid.empty()) {
    return std::unexpected("BaderAnalyzer: volumetric grid is empty.");
  }
  if (grid.cell().isEmpty()) {
    return std::unexpected("BaderAnalyzer: cell contains no atoms.");
  }

  const auto steps = buildNeighborSteps(grid);
  auto parents = computeAscentParents(grid, steps, options.vacuum_tolerance);

  std::unordered_map<int64_t, int32_t> max_to_atom;
  for (size_t idx = 0; idx < parents.size(); ++idx) {
    if (std::cmp_equal(parents[idx], idx)) {
      const auto pos = linearIndexToCartesian(grid, idx);
      max_to_atom[static_cast<int64_t>(idx)] = findNearestAtomIndex(grid.cell(), pos);
    }
  }

  BaderResult result;
  const size_t natoms = grid.cell().atomCount();
  result.atoms.resize(natoms);
  for (size_t idx = 0; idx < natoms; ++idx) {
    result.atoms[idx].atom_index = idx;
    result.atoms[idx].element = grid.cell().atoms()[idx].element().symbol;
  }
  result.num_maxima = max_to_atom.size();
  result.basin_labels.assign(grid.size(), -1);

  const double voxel_vol = grid.voxelVolume();
  const auto &data = grid.data();
  for (size_t idx = 0; idx < grid.size(); ++idx) {
    const double val = data[idx];
    const double voxel_charge = val * voxel_vol;
    result.total_charge += voxel_charge;
    result.total_volume_a3 += voxel_vol;

    if (parents[idx] < 0) {
      result.vacuum_charge += voxel_charge;
      result.vacuum_voxels += 1U;
      continue;
    }

    const int64_t root = resolveBasinRoot(parents, static_cast<int64_t>(idx));
    const int32_t atom_idx = max_to_atom[root];
    result.basin_labels[idx] = atom_idx;

    auto &atom_res = result.atoms[static_cast<size_t>(atom_idx)];
    atom_res.charge += voxel_charge;
    atom_res.volume_a3 += voxel_vol;
    atom_res.voxel_count += 1U;
    atom_res.max_density = std::max(atom_res.max_density, val);
  }

  return result;
}

} // namespace correlation::calculators::volumetric
