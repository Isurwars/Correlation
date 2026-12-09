/**
 * @file Scene3DPeriodicBonds.cpp
 * @brief Periodic-boundary spatial-grid bond extraction and unit-cell clipping for Scene3D.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/detail/Scene3DBondBuilders.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace correlation::render3d::scene_detail {

namespace {

bool clipTest(float param_p, float param_q, float &t_min, float &t_max) noexcept {
  if (param_p < 0.0F) {
    const float ratio = param_q / param_p;
    if (ratio > t_max) {
      return false;
    }
    t_min = std::max(ratio, t_min);
  } else if (param_p > 0.0F) {
    const float ratio = param_q / param_p;
    if (ratio < t_min) {
      return false;
    }
    t_max = std::min(ratio, t_max);
  } else if (param_q < 0.0F) {
    return false;
  }
  return true;
}

bool clipSegmentToUnitBox(const math::Vector3<float> &seg_start,
                          const math::Vector3<float> &seg_end, math::Vector3<float> &out_start,
                          math::Vector3<float> &out_end) noexcept {
  float t_min = 0.0F;
  float t_max = 1.0F;
  const float delta_x = seg_end.x() - seg_start.x();
  const float delta_y = seg_end.y() - seg_start.y();
  const float delta_z = seg_end.z() - seg_start.z();

  const bool inside = clipTest(-delta_x, seg_start.x(), t_min, t_max) &&
                      clipTest(delta_x, 1.0F - seg_start.x(), t_min, t_max) &&
                      clipTest(-delta_y, seg_start.y(), t_min, t_max) &&
                      clipTest(delta_y, 1.0F - seg_start.y(), t_min, t_max) &&
                      clipTest(-delta_z, seg_start.z(), t_min, t_max) &&
                      clipTest(delta_z, 1.0F - seg_start.z(), t_min, t_max) && (t_min <= t_max);

  if (!inside) {
    return false;
  }

  out_start = math::Vector3<float>(seg_start.x() + t_min * delta_x, seg_start.y() + t_min * delta_y,
                                   seg_start.z() + t_min * delta_z);
  out_end = math::Vector3<float>(seg_start.x() + t_max * delta_x, seg_start.y() + t_max * delta_y,
                                 seg_start.z() + t_max * delta_z);
  return true;
}

math::Vector3<float> toCartesian(const math::Vector3<float> &frac,
                                 const math::Matrix3<real_t> &lattice) noexcept {
  return math::Vector3<float>(lattice[0] * frac.x() + lattice[1] * frac.y() +
                              lattice[2] * frac.z());
}

void appendClippedStub(const math::Vector3<float> &atom_pos, const math::Vector3<float> &frac_start,
                       const math::Vector3<float> &frac_end, const math::Matrix3<real_t> &lattice,
                       float full_dist, float bond_radius, const RgbaColor &color_near,
                       const RgbaColor &color_far, std::vector<BondInstance> &out_bonds) {
  math::Vector3<float> clipped_start;
  math::Vector3<float> clipped_end;
  if (!clipSegmentToUnitBox(frac_start, frac_end, clipped_start, clipped_end)) {
    return;
  }
  const math::Vector3<float> end_cart = toCartesian(clipped_end, lattice);
  const float stub_len = math::norm(end_cart - atom_pos);
  if (stub_len < 1e-4F) {
    return;
  }
  const float half_dist = 0.5F * full_dist;
  const float split = (stub_len > half_dist) ? std::clamp(half_dist / stub_len, 0.0F, 1.0F) : 1.0F;
  out_bonds.push_back(BondInstance{
      .start = atom_pos,
      .end = end_cart,
      .radius = bond_radius,
      .color = color_near,
      .color_end = (split < 1.0F) ? color_far : color_near,
      .split_ratio = split,
  });
}

void appendInCellBonds(const AtomInstance &atom_i, const AtomInstance &atom_j,
                       const math::Vector3<float> &frac_i, const math::Vector3<float> &frac_j,
                       const math::Matrix3<real_t> &lattice, double cutoff_scale, float bond_radius,
                       const analysis::BondCutoffMatrix *bond_cutoffs,
                       std::vector<BondInstance> &out_bonds) {
  const CutoffRangeSq range = resolveBondCutoffSq(atom_i, atom_j, cutoff_scale, bond_cutoffs);
  if (range.max_sq <= 0.0F) {
    return;
  }

  const math::Vector3<float> delta = frac_j - frac_i;
  const float shift_x = -std::round(delta.x());
  const float shift_y = -std::round(delta.y());
  const float shift_z = -std::round(delta.z());
  const math::Vector3<float> shift_vec(shift_x, shift_y, shift_z);

  const math::Vector3<float> mic_delta = delta + shift_vec;
  const math::Vector3<float> cart_diff = toCartesian(mic_delta, lattice);

  const float dist_sq = math::dot(cart_diff, cart_diff);
  if (dist_sq < range.min_sq || dist_sq > range.max_sq) {
    return;
  }

  const RgbaColor color_i = applyDimFactor(atom_i.color, atom_i.dim_factor);
  const RgbaColor color_j = applyDimFactor(atom_j.color, atom_j.dim_factor);

  // Intra-cell bond (no periodic boundary crossing)
  if (std::abs(shift_x) < 0.5F && std::abs(shift_y) < 0.5F && std::abs(shift_z) < 0.5F) {
    out_bonds.push_back(BondInstance{
        .start = atom_i.position,
        .end = atom_j.position,
        .radius = bond_radius,
        .color = color_i,
        .color_end = color_j,
        .split_ratio = 0.5F,
    });
    return;
  }

  // Crossing bond: create boundary-clipped stubs with geometrically accurate midpoint split
  const float dist = std::sqrt(dist_sq);
  appendClippedStub(atom_i.position, frac_i, frac_j + shift_vec, lattice, dist, bond_radius,
                    color_i, color_j, out_bonds);
  appendClippedStub(atom_j.position, frac_j, frac_i - shift_vec, lattice, dist, bond_radius,
                    color_j, color_i, out_bonds);
}

[[nodiscard]] std::array<int, 3> computePeriodicGridDims(const math::Matrix3<real_t> &lattice,
                                                         float max_cutoff) noexcept {
  const math::Vector3<float> basis_a(lattice[0]);
  const math::Vector3<float> basis_b(lattice[1]);
  const math::Vector3<float> basis_c(lattice[2]);
  const float volume = std::abs(math::dot(basis_a, math::cross(basis_b, basis_c)));
  if (volume < 1e-4F || max_cutoff <= 0.0F) {
    return {1, 1, 1};
  }
  const float area_bc = std::max(math::norm(math::cross(basis_b, basis_c)), 1e-4F);
  const float area_ca = std::max(math::norm(math::cross(basis_c, basis_a)), 1e-4F);
  const float area_ab = std::max(math::norm(math::cross(basis_a, basis_b)), 1e-4F);
  const int dim_x = std::clamp(static_cast<int>(std::floor((volume / area_bc) / max_cutoff)), 1,
                               K_MAX_PBC_GRID_DIM);
  const int dim_y = std::clamp(static_cast<int>(std::floor((volume / area_ca) / max_cutoff)), 1,
                               K_MAX_PBC_GRID_DIM);
  const int dim_z = std::clamp(static_cast<int>(std::floor((volume / area_ab) / max_cutoff)), 1,
                               K_MAX_PBC_GRID_DIM);
  return {dim_x, dim_y, dim_z};
}

struct PeriodicGrid {
  int nx{1};
  int ny{1};
  int nz{1};
  std::vector<uint32_t> head;
  std::vector<uint32_t> next;

  [[nodiscard]] std::size_t cellIndex(int cell_x, int cell_y, int cell_z) const noexcept {
    return (static_cast<std::size_t>(cell_z) * static_cast<std::size_t>(ny) +
            static_cast<std::size_t>(cell_y)) *
               static_cast<std::size_t>(nx) +
           static_cast<std::size_t>(cell_x);
  }

  [[nodiscard]] std::array<int, 3> locate(const math::Vector3<float> &frac) const noexcept {
    return {
        std::clamp(static_cast<int>(frac.x() * static_cast<float>(nx)), 0, nx - 1),
        std::clamp(static_cast<int>(frac.y() * static_cast<float>(ny)), 0, ny - 1),
        std::clamp(static_cast<int>(frac.z() * static_cast<float>(nz)), 0, nz - 1),
    };
  }
};

[[nodiscard]] std::vector<math::Vector3<float>>
computeWrappedFractionalCoords(const std::vector<AtomInstance> &atoms,
                               const math::Matrix3<real_t> &inv_lattice) {
  std::vector<math::Vector3<float>> frac_coords;
  frac_coords.reserve(atoms.size());
  for (const auto &atom : atoms) {
    const math::Vector3<real_t> cart(atom.position.x(), atom.position.y(), atom.position.z());
    math::Vector3<real_t> frac_raw = inv_lattice * cart;
    frac_raw.x() -= std::floor(frac_raw.x());
    frac_raw.y() -= std::floor(frac_raw.y());
    frac_raw.z() -= std::floor(frac_raw.z());
    const auto frac_float = math::Vector3<float>(frac_raw);
    frac_coords.emplace_back(std::clamp(frac_float.x(), 0.0F, 0.999999F),
                             std::clamp(frac_float.y(), 0.0F, 0.999999F),
                             std::clamp(frac_float.z(), 0.0F, 0.999999F));
  }
  return frac_coords;
}

[[nodiscard]] PeriodicGrid buildPeriodicGrid(const std::vector<AtomInstance> &atoms,
                                             const std::vector<math::Vector3<float>> &frac_coords,
                                             const math::Matrix3<real_t> &lattice,
                                             float max_cutoff) {
  const auto [dim_x, dim_y, dim_z] = computePeriodicGridDims(lattice, max_cutoff);
  const auto total_cells = static_cast<std::size_t>(dim_x) * static_cast<std::size_t>(dim_y) *
                           static_cast<std::size_t>(dim_z);

  PeriodicGrid grid{.nx = dim_x, .ny = dim_y, .nz = dim_z, .head = {}, .next = {}};
  grid.head.assign(total_cells, K_EMPTY_CELL);
  grid.next.assign(atoms.size(), K_EMPTY_CELL);

  for (std::size_t i = 0; i < atoms.size(); ++i) {
    if (atoms[i].dim_factor <= 0.0F) {
      continue;
    }
    const auto [cell_x, cell_y, cell_z] = grid.locate(frac_coords[i]);
    const std::size_t idx = grid.cellIndex(cell_x, cell_y, cell_z);
    grid.next[i] = grid.head[idx];
    grid.head[idx] = static_cast<uint32_t>(i);
  }
  return grid;
}

struct PeriodicBondContext {
  const std::vector<AtomInstance> *atoms{nullptr};
  const std::vector<math::Vector3<float>> *frac_coords{nullptr};
  const math::Matrix3<real_t> *lattice{nullptr};
  const PeriodicGrid *grid{nullptr};
  double cutoff_scale{1.05};
  float bond_radius{0.12F};
  const analysis::BondCutoffMatrix *bond_cutoffs{nullptr};
};

void scanPeriodicCellBucket(std::size_t idx_i, std::size_t bucket_idx,
                            const PeriodicBondContext &ctx, std::vector<BondInstance> &out_bonds) {
  for (uint32_t j = ctx.grid->head[bucket_idx]; j != K_EMPTY_CELL; j = ctx.grid->next[j]) {
    if (static_cast<std::size_t>(j) > idx_i) {
      appendInCellBonds((*ctx.atoms)[idx_i], (*ctx.atoms)[j], (*ctx.frac_coords)[idx_i],
                        (*ctx.frac_coords)[j], *ctx.lattice, ctx.cutoff_scale, ctx.bond_radius,
                        ctx.bond_cutoffs, out_bonds);
      if (out_bonds.size() >= K_MAX_BONDS) {
        return;
      }
    }
  }
}

void scanPeriodicAtomNeighbors(std::size_t idx_i, const PeriodicBondContext &ctx,
                               std::vector<BondInstance> &out_bonds) {
  const auto [cell_x, cell_y, cell_z] = ctx.grid->locate((*ctx.frac_coords)[idx_i]);
  const int dx_min = (ctx.grid->nx >= 3) ? -1 : 0;
  const int dx_max = (ctx.grid->nx >= 3) ? 1 : (ctx.grid->nx - 1);
  const int dy_min = (ctx.grid->ny >= 3) ? -1 : 0;
  const int dy_max = (ctx.grid->ny >= 3) ? 1 : (ctx.grid->ny - 1);
  const int dz_min = (ctx.grid->nz >= 3) ? -1 : 0;
  const int dz_max = (ctx.grid->nz >= 3) ? 1 : (ctx.grid->nz - 1);

  for (int dz = dz_min; dz <= dz_max; ++dz) {
    const int gcz = (ctx.grid->nz >= 3) ? ((cell_z + dz + ctx.grid->nz) % ctx.grid->nz) : dz;
    for (int dy = dy_min; dy <= dy_max; ++dy) {
      const int gcy = (ctx.grid->ny >= 3) ? ((cell_y + dy + ctx.grid->ny) % ctx.grid->ny) : dy;
      for (int dx = dx_min; dx <= dx_max; ++dx) {
        const int gcx = (ctx.grid->nx >= 3) ? ((cell_x + dx + ctx.grid->nx) % ctx.grid->nx) : dx;
        scanPeriodicCellBucket(idx_i, ctx.grid->cellIndex(gcx, gcy, gcz), ctx, out_bonds);
        if (out_bonds.size() >= K_MAX_BONDS) {
          return;
        }
      }
    }
  }
}

} // namespace

void extractInCellBonds(const std::vector<AtomInstance> &atoms,
                        const math::Matrix3<real_t> &lattice,
                        const math::Matrix3<real_t> &inv_lattice, double cutoff_scale,
                        float bond_radius, const analysis::BondCutoffMatrix *bond_cutoffs,
                        std::vector<BondInstance> &out_bonds) {
  if (atoms.size() < 2) {
    return;
  }

  const std::vector<math::Vector3<float>> frac_coords =
      computeWrappedFractionalCoords(atoms, inv_lattice);
  const float max_cutoff = computeMaxSearchCutoff(atoms, cutoff_scale, bond_cutoffs);
  const PeriodicGrid grid = buildPeriodicGrid(atoms, frac_coords, lattice, max_cutoff);
  const PeriodicBondContext ctx{
      .atoms = &atoms,
      .frac_coords = &frac_coords,
      .lattice = &lattice,
      .grid = &grid,
      .cutoff_scale = cutoff_scale,
      .bond_radius = bond_radius,
      .bond_cutoffs = bond_cutoffs,
  };

  for (std::size_t i = 0; i < atoms.size(); ++i) {
    if (atoms[i].dim_factor <= 0.0F) {
      continue;
    }
    scanPeriodicAtomNeighbors(i, ctx, out_bonds);
    if (out_bonds.size() >= K_MAX_BONDS) {
      return;
    }
  }
}

} // namespace correlation::render3d::scene_detail
