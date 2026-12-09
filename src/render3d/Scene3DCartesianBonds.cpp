/**
 * @file Scene3DCartesianBonds.cpp
 * @brief Cartesian spatial-grid bond extraction, atom conversion, and unit-cell wireframe builder.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/detail/Scene3DBondBuilders.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::render3d::scene_detail {

[[nodiscard]] RgbaColor applyDimFactor(const RgbaColor &color, float dim_factor) noexcept {
  const float dim = std::clamp(dim_factor, 0.0F, 1.0F);
  return RgbaColor{
      .r = static_cast<uint8_t>(std::clamp(static_cast<float>(color.r) * dim, 0.0F, 255.0F)),
      .g = static_cast<uint8_t>(std::clamp(static_cast<float>(color.g) * dim, 0.0F, 255.0F)),
      .b = static_cast<uint8_t>(std::clamp(static_cast<float>(color.b) * dim, 0.0F, 255.0F)),
      .a = color.a,
  };
}

[[nodiscard]] CutoffRangeSq
resolveBondCutoffSq(const AtomInstance &atom_i, const AtomInstance &atom_j, double cutoff_scale,
                    const analysis::BondCutoffMatrix *bond_cutoffs) noexcept {
  if (bond_cutoffs != nullptr && atom_i.element_id < bond_cutoffs->size() &&
      atom_j.element_id < (*bond_cutoffs)[atom_i.element_id].size()) {
    const auto &range = core::BondCutoffEngine::getBondCutoffRange(
        *bond_cutoffs, static_cast<size_t>(atom_i.element_id),
        static_cast<size_t>(atom_j.element_id));
    if (range.max_sq <= static_cast<real_t>(0.0)) {
      return CutoffRangeSq{.min_sq = K_MIN_BOND_DISTANCE_SQ, .max_sq = 0.0F};
    }
    return CutoffRangeSq{
        .min_sq = std::max(K_MIN_BOND_DISTANCE_SQ, static_cast<float>(range.min_sq)),
        .max_sq = static_cast<float>(range.max_sq),
    };
  }
  const auto max_cutoff =
      static_cast<float>((atom_i.covalent_radius + atom_j.covalent_radius) * cutoff_scale);
  return CutoffRangeSq{
      .min_sq = K_MIN_BOND_DISTANCE_SQ,
      .max_sq = max_cutoff * max_cutoff,
  };
}

[[nodiscard]] float
computeMaxSearchCutoff(const std::vector<AtomInstance> &atoms, double cutoff_scale,
                       const analysis::BondCutoffMatrix *bond_cutoffs) noexcept {
  float max_cutoff = 0.0F;
  if (bond_cutoffs != nullptr && !bond_cutoffs->empty()) {
    for (const auto &row : *bond_cutoffs) {
      for (const auto &entry : row) {
        if (entry.max_sq > static_cast<real_t>(0.0)) {
          max_cutoff = std::max(max_cutoff, std::sqrt(static_cast<float>(entry.max_sq)));
        }
      }
    }
  }
  if (max_cutoff <= 0.0F) {
    float max_cov = 0.0F;
    for (const auto &atom : atoms) {
      max_cov = std::max(max_cov, atom.covalent_radius);
    }
    max_cutoff = static_cast<float>(2.0 * static_cast<double>(max_cov) * cutoff_scale);
  }
  return std::max(max_cutoff, 0.5F);
}

void generateBoxEdges(const std::array<math::Vector3<float>, 8> &vertices,
                      std::vector<LineSegment> &lines) {
  constexpr std::array<std::pair<std::size_t, std::size_t>, 12> K_EDGE_INDICES = {
      {
          {0, 1},
          {1, 3},
          {3, 2},
          {2, 0}, // Bottom
          {4, 5},
          {5, 7},
          {7, 6},
          {6, 4}, // Top
          {0, 4},
          {1, 5},
          {2, 6},
          {3, 7}, // Vertical pillars
      },
  };

  lines.reserve(lines.size() + K_EDGE_INDICES.size());
  for (const auto &[idx_start, idx_end] : K_EDGE_INDICES) {
    lines.push_back(LineSegment{
        .start = vertices.at(idx_start),
        .end = vertices.at(idx_end),
        .color = K_UNIT_CELL_COLOR,
    });
  }
}

void extractUnitCellLines(const math::Matrix3<real_t> &lattice,
                          std::vector<LineSegment> &out_lines) {
  const math::Vector3<float> a_vec(lattice[0]);
  const math::Vector3<float> b_vec(lattice[1]);
  const math::Vector3<float> c_vec(lattice[2]);

  // Only generate unit cell wireframe if vectors are non-zero
  if (math::norm(a_vec) < 1e-4F && math::norm(b_vec) < 1e-4F && math::norm(c_vec) < 1e-4F) {
    return;
  }

  const std::array<math::Vector3<float>, 8> vertices = {
      {
          math::Vector3<float>(0.0F, 0.0F, 0.0F),
          a_vec,
          b_vec,
          a_vec + b_vec,
          c_vec,
          a_vec + c_vec,
          b_vec + c_vec,
          a_vec + b_vec + c_vec,
      },
  };

  generateBoxEdges(vertices, out_lines);
}

void extractAtoms(const std::vector<core::Atom> &cell_atoms, const math::Matrix3<real_t> &lattice,
                  const math::Matrix3<real_t> &inv_lattice, bool has_lattice, bool in_cell,
                  float atom_scale, std::vector<AtomInstance> &out_atoms) {
  out_atoms.reserve(cell_atoms.size());
  for (const auto &atom : cell_atoms) {
    const std::string_view symbol = atom.element().symbol;
    auto pos = atom.position();

    if (in_cell && has_lattice) {
      math::Vector3<real_t> frac_pos = inv_lattice * pos;
      frac_pos.x() -= std::floor(frac_pos.x());
      frac_pos.y() -= std::floor(frac_pos.y());
      frac_pos.z() -= std::floor(frac_pos.z());
      pos = lattice * frac_pos;
    }

    const float cov_radius = getElementDisplayRadius(symbol, 1.0F);
    out_atoms.push_back(AtomInstance{
        .position = math::Vector3<float>(pos),
        .radius = cov_radius * atom_scale,
        .covalent_radius = cov_radius,
        .color = getElementColor(symbol),
        .id = static_cast<uint32_t>(atom.id()),
        .element_id = static_cast<uint32_t>(atom.element().id.value),
        .atomic_number = 0,
    });
  }
}

namespace {

struct SpatialGrid {
  math::Vector3<float> origin{0.0F, 0.0F, 0.0F};
  math::Vector3<float> inv_cell_size{1.0F, 1.0F, 1.0F};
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

  [[nodiscard]] std::array<int, 3> locate(const math::Vector3<float> &pos) const noexcept {
    const int cell_x = std::clamp(
        static_cast<int>(std::floor((pos.x() - origin.x()) * inv_cell_size.x())), 0, nx - 1);
    const int cell_y = std::clamp(
        static_cast<int>(std::floor((pos.y() - origin.y()) * inv_cell_size.y())), 0, ny - 1);
    const int cell_z = std::clamp(
        static_cast<int>(std::floor((pos.z() - origin.z()) * inv_cell_size.z())), 0, nz - 1);
    return {cell_x, cell_y, cell_z};
  }
};

[[nodiscard]] SpatialGrid buildCartesianGrid(const std::vector<AtomInstance> &atoms,
                                             float max_cutoff) {
  float min_x = std::numeric_limits<float>::max();
  float min_y = min_x;
  float min_z = min_x;
  float max_x = std::numeric_limits<float>::lowest();
  float max_y = max_x;
  float max_z = max_x;

  for (const auto &atom : atoms) {
    min_x = std::min(min_x, atom.position.x());
    min_y = std::min(min_y, atom.position.y());
    min_z = std::min(min_z, atom.position.z());
    max_x = std::max(max_x, atom.position.x());
    max_y = std::max(max_y, atom.position.y());
    max_z = std::max(max_z, atom.position.z());
  }

  const float span_x = std::max(max_x - min_x, max_cutoff);
  const float span_y = std::max(max_y - min_y, max_cutoff);
  const float span_z = std::max(max_z - min_z, max_cutoff);

  const float cell_x = std::max(max_cutoff, span_x / static_cast<float>(K_MAX_GRID_DIM));
  const float cell_y = std::max(max_cutoff, span_y / static_cast<float>(K_MAX_GRID_DIM));
  const float cell_z = std::max(max_cutoff, span_z / static_cast<float>(K_MAX_GRID_DIM));

  SpatialGrid grid;
  grid.origin = math::Vector3<float>(min_x, min_y, min_z);
  grid.inv_cell_size = math::Vector3<float>(1.0F / cell_x, 1.0F / cell_y, 1.0F / cell_z);
  grid.nx = std::clamp(static_cast<int>(std::ceil(span_x / cell_x)), 1, K_MAX_GRID_DIM);
  grid.ny = std::clamp(static_cast<int>(std::ceil(span_y / cell_y)), 1, K_MAX_GRID_DIM);
  grid.nz = std::clamp(static_cast<int>(std::ceil(span_z / cell_z)), 1, K_MAX_GRID_DIM);

  const auto total_cells = static_cast<std::size_t>(grid.nx) * static_cast<std::size_t>(grid.ny) *
                           static_cast<std::size_t>(grid.nz);
  grid.head.assign(total_cells, K_EMPTY_CELL);
  grid.next.assign(atoms.size(), K_EMPTY_CELL);

  for (std::size_t i = 0; i < atoms.size(); ++i) {
    if (atoms[i].dim_factor <= 0.0F) {
      continue;
    }
    const auto [bin_x, bin_y, bin_z] = grid.locate(atoms[i].position);
    const std::size_t idx = grid.cellIndex(bin_x, bin_y, bin_z);
    grid.next[i] = grid.head[idx];
    grid.head[idx] = static_cast<uint32_t>(i);
  }
  return grid;
}

void tryAppendCartesianBond(const AtomInstance &atom_i, const AtomInstance &atom_j,
                            double cutoff_scale, float bond_radius,
                            const analysis::BondCutoffMatrix *bond_cutoffs,
                            std::vector<BondInstance> &out_bonds) {
  const CutoffRangeSq range = resolveBondCutoffSq(atom_i, atom_j, cutoff_scale, bond_cutoffs);
  if (range.max_sq <= 0.0F) {
    return;
  }
  const math::Vector3<float> diff = atom_i.position - atom_j.position;
  const float dist_sq = math::dot(diff, diff);
  if (dist_sq >= range.min_sq && dist_sq <= range.max_sq) {
    out_bonds.push_back(BondInstance{
        .start = atom_i.position,
        .end = atom_j.position,
        .radius = bond_radius,
        .color = applyDimFactor(atom_i.color, atom_i.dim_factor),
        .color_end = applyDimFactor(atom_j.color, atom_j.dim_factor),
        .split_ratio = 0.5F,
    });
  }
}

void scanCartesianAtomNeighbors(std::size_t idx_i, const std::vector<AtomInstance> &atoms,
                                const SpatialGrid &grid, double cutoff_scale, float bond_radius,
                                const analysis::BondCutoffMatrix *bond_cutoffs,
                                std::vector<BondInstance> &out_bonds) {
  const auto [cell_x, cell_y, cell_z] = grid.locate(atoms[idx_i].position);
  const int min_cx = std::max(0, cell_x - 1);
  const int max_cx = std::min(grid.nx - 1, cell_x + 1);
  const int min_cy = std::max(0, cell_y - 1);
  const int max_cy = std::min(grid.ny - 1, cell_y + 1);
  const int min_cz = std::max(0, cell_z - 1);
  const int max_cz = std::min(grid.nz - 1, cell_z + 1);

  for (int nbr_z = min_cz; nbr_z <= max_cz; ++nbr_z) {
    for (int nbr_y = min_cy; nbr_y <= max_cy; ++nbr_y) {
      for (int nbr_x = min_cx; nbr_x <= max_cx; ++nbr_x) {
        for (uint32_t j = grid.head[grid.cellIndex(nbr_x, nbr_y, nbr_z)]; j != K_EMPTY_CELL;
             j = grid.next[j]) {
          if (static_cast<std::size_t>(j) > idx_i) {
            tryAppendCartesianBond(atoms[idx_i], atoms[j], cutoff_scale, bond_radius, bond_cutoffs,
                                   out_bonds);
            if (out_bonds.size() >= K_MAX_BONDS) {
              return;
            }
          }
        }
      }
    }
  }
}

} // namespace

void extractBonds(const std::vector<AtomInstance> &atoms, double cutoff_scale, float bond_radius,
                  const analysis::BondCutoffMatrix *bond_cutoffs,
                  std::vector<BondInstance> &out_bonds) {
  if (atoms.size() < 2) {
    return;
  }

  const float max_cutoff = computeMaxSearchCutoff(atoms, cutoff_scale, bond_cutoffs);
  const SpatialGrid grid = buildCartesianGrid(atoms, max_cutoff);

  for (std::size_t i = 0; i < atoms.size(); ++i) {
    if (atoms[i].dim_factor <= 0.0F) {
      continue;
    }
    scanCartesianAtomNeighbors(i, atoms, grid, cutoff_scale, bond_radius, bond_cutoffs, out_bonds);
    if (out_bonds.size() >= K_MAX_BONDS) {
      return;
    }
  }
}

} // namespace correlation::render3d::scene_detail
