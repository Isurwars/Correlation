/**
 * @file Scene3D.cpp
 * @brief Implementation of Scene3D molecular geometry and wireframe builder.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/Scene3D.hpp"
#include "core/BondCutoffEngine.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace correlation::render3d {

namespace {

constexpr RgbaColor K_UNIT_CELL_COLOR{.r = 190, .g = 195, .b = 205, .a = 220};
constexpr float K_MIN_BOND_DISTANCE = 0.4F;
constexpr float K_MIN_BOND_DISTANCE_SQ = K_MIN_BOND_DISTANCE * K_MIN_BOND_DISTANCE;
constexpr std::size_t K_MAX_BONDS = 500000;
constexpr int K_MAX_GRID_DIM = 96;
constexpr int K_MAX_PBC_GRID_DIM = 64;
constexpr uint32_t K_EMPTY_CELL = std::numeric_limits<uint32_t>::max();

struct CutoffRangeSq {
  float min_sq{K_MIN_BOND_DISTANCE_SQ};
  float max_sq{0.0F};
};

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

} // namespace

void Scene3D::clear() noexcept {
  atoms_.clear();
  bonds_.clear();
  unit_cell_lines_.clear();
  guide_lines_.clear();
  polyhedra_.clear();
  meshes_.clear();
  arrows_.clear();
  slice_plane_ = SlicePlaneConfig{};
  guide_lines_.clear();
  polyhedra_.clear();
  bounds_min_ = math::Vector3<float>(0.0F, 0.0F, 0.0F);
  bounds_max_ = math::Vector3<float>(0.0F, 0.0F, 0.0F);
  has_lattice_ = false;
  in_cell_ = false;
}

void Scene3D::addAtom(const AtomInstance &atom) { atoms_.push_back(atom); }

void Scene3D::addBond(const BondInstance &bond) { bonds_.push_back(bond); }

void Scene3D::addUnitCellLine(const LineSegment &line) { unit_cell_lines_.push_back(line); }

void Scene3D::setAtomScale(float atom_scale) noexcept {
  atom_scale_ = std::clamp(atom_scale, 0.05F, 2.0F);
  for (auto &atom : atoms_) {
    atom.radius = atom.covalent_radius * atom_scale_;
  }
}

void Scene3D::setBondRadius(float bond_radius) noexcept {
  bond_radius_ = std::clamp(bond_radius, 0.02F, 0.40F);
  for (auto &bond : bonds_) {
    bond.radius = bond_radius_;
  }
}

void Scene3D::updateBounds() noexcept {
  if (atoms_.empty() && unit_cell_lines_.empty()) {
    bounds_min_ = math::Vector3<float>(-5.0F, -5.0F, -5.0F);
    bounds_max_ = math::Vector3<float>(5.0F, 5.0F, 5.0F);
    return;
  }

  float min_x = 1e9F;
  float min_y = 1e9F;
  float min_z = 1e9F;
  float max_x = -1e9F;
  float max_y = -1e9F;
  float max_z = -1e9F;

  for (const auto &atom : atoms_) {
    min_x = std::min(min_x, atom.position.x() - atom.radius);
    min_y = std::min(min_y, atom.position.y() - atom.radius);
    min_z = std::min(min_z, atom.position.z() - atom.radius);
    max_x = std::max(max_x, atom.position.x() + atom.radius);
    max_y = std::max(max_y, atom.position.y() + atom.radius);
    max_z = std::max(max_z, atom.position.z() + atom.radius);
  }

  for (const auto &line : unit_cell_lines_) {
    min_x = std::min({min_x, line.start.x(), line.end.x()});
    min_y = std::min({min_y, line.start.y(), line.end.y()});
    min_z = std::min({min_z, line.start.z(), line.end.z()});
    max_x = std::max({max_x, line.start.x(), line.end.x()});
    max_y = std::max({max_y, line.start.y(), line.end.y()});
    max_z = std::max({max_z, line.start.z(), line.end.z()});
  }

  bounds_min_ = math::Vector3<float>(min_x, min_y, min_z);
  bounds_max_ = math::Vector3<float>(max_x, max_y, max_z);
}

void Scene3D::updateAtomPositions(const std::vector<core::Atom> &cell_atoms, bool in_cell) {
  in_cell_ = in_cell;
  const auto update_count = std::min(atoms_.size(), cell_atoms.size());
  for (std::size_t i = 0; i < update_count; ++i) {
    auto pos = cell_atoms[i].position();
    if (in_cell_ && has_lattice_) {
      math::Vector3<real_t> frac_pos = inv_lattice_vectors_ * pos;
      frac_pos.x() -= std::floor(frac_pos.x());
      frac_pos.y() -= std::floor(frac_pos.y());
      frac_pos.z() -= std::floor(frac_pos.z());
      pos = lattice_vectors_ * frac_pos;
    }
    atoms_[i].position = math::Vector3<float>(pos);
  }
}

void Scene3D::recomputeBonds(double bond_cutoff_scale, bool in_cell,
                             const analysis::BondCutoffMatrix *bond_cutoffs) {
  in_cell_ = in_cell;
  bonds_.clear();
  if (in_cell_ && has_lattice_) {
    extractInCellBonds(atoms_, lattice_vectors_, inv_lattice_vectors_, bond_cutoff_scale,
                       bond_radius_, bond_cutoffs, bonds_);
  } else {
    extractBonds(atoms_, bond_cutoff_scale, bond_radius_, bond_cutoffs, bonds_);
  }
}

bool Scene3D::updateFromCell(const core::Cell &cell, bool recompute_bonds, double bond_cutoff_scale,
                             bool in_cell, const analysis::BondCutoffMatrix *bond_cutoffs) {
  lattice_vectors_ = cell.latticeVectors();
  inv_lattice_vectors_ = cell.inverseLatticeVectors();
  has_lattice_ = (cell.volume() > 1e-4);
  in_cell_ = in_cell;

  const auto &cell_atoms = cell.atoms();
  if (atoms_.size() != cell_atoms.size()) {
    unit_cell_lines_.clear();
    atoms_.clear();
    bonds_.clear();
    extractUnitCellLines(lattice_vectors_, unit_cell_lines_);
    extractAtoms(cell_atoms, lattice_vectors_, inv_lattice_vectors_, has_lattice_, in_cell_,
                 atom_scale_, atoms_);
    if (recompute_bonds) {
      recomputeBonds(bond_cutoff_scale, in_cell_, bond_cutoffs);
    }
    updateBounds();
    return false;
  }

  updateAtomPositions(cell_atoms, in_cell_);

  unit_cell_lines_.clear();
  extractUnitCellLines(lattice_vectors_, unit_cell_lines_);

  if (recompute_bonds) {
    recomputeBonds(bond_cutoff_scale, in_cell_, bond_cutoffs);
  }

  updateBounds();
  return true;
}

std::shared_ptr<Scene3D> Scene3D::fromCell(const core::Cell &cell, double bond_cutoff_scale,
                                           bool generate_bonds, bool in_cell,
                                           const analysis::BondCutoffMatrix *bond_cutoffs) {
  auto scene = std::make_shared<Scene3D>();
  scene->lattice_vectors_ = cell.latticeVectors();
  scene->inv_lattice_vectors_ = cell.inverseLatticeVectors();
  scene->has_lattice_ = (cell.volume() > 1e-4);
  scene->in_cell_ = in_cell;

  extractUnitCellLines(scene->lattice_vectors_, scene->unit_cell_lines_);
  extractAtoms(cell.atoms(), scene->lattice_vectors_, scene->inv_lattice_vectors_,
               scene->has_lattice_, scene->in_cell_, scene->atom_scale_, scene->atoms_);

  if (generate_bonds) {
    scene->recomputeBonds(bond_cutoff_scale, scene->in_cell_, bond_cutoffs);
  }

  scene->updateBounds();
  return scene;
}

void Scene3D::applyRepresentationPreset(RepresentationPreset preset) noexcept {
  switch (preset) {
  case RepresentationPreset::SpaceFilling:
    atom_scale_ = 1.0F;
    for (auto &atom : atoms_) {
      atom.radius = std::max(0.25F, atom.covalent_radius * atom_scale_);
    }
    break;
  case RepresentationPreset::Licorice:
    atom_scale_ = 0.22F;
    bond_radius_ = 0.16F;
    for (auto &atom : atoms_) {
      atom.radius = 0.16F;
    }
    for (auto &bond : bonds_) {
      bond.radius = bond_radius_;
    }
    break;
  case RepresentationPreset::Polyhedra:
    atom_scale_ = 0.30F;
    bond_radius_ = 0.10F;
    for (auto &atom : atoms_) {
      atom.radius = std::max(0.15F, atom.covalent_radius * atom_scale_);
    }
    for (auto &bond : bonds_) {
      bond.radius = bond_radius_;
    }
    break;
  case RepresentationPreset::BallAndStick:
  default:
    atom_scale_ = 0.35F;
    bond_radius_ = 0.12F;
    for (auto &atom : atoms_) {
      atom.radius = std::max(0.15F, atom.covalent_radius * atom_scale_);
    }
    for (auto &bond : bonds_) {
      bond.radius = bond_radius_;
    }
    break;
  }
}

namespace {

void appendShiftedGeometry(const std::vector<AtomInstance> &src_atoms,
                           const std::vector<BondInstance> &src_bonds,
                           const std::vector<PolyhedronFace> &src_polyhedra,
                           const math::Vector3<float> &shift, std::vector<AtomInstance> &dst_atoms,
                           std::vector<BondInstance> &dst_bonds,
                           std::vector<PolyhedronFace> &dst_polyhedra) {
  for (const auto &atom : src_atoms) {
    AtomInstance copy = atom;
    copy.position = atom.position + shift;
    dst_atoms.push_back(copy);
  }
  for (const auto &bond : src_bonds) {
    BondInstance copy = bond;
    copy.start = bond.start + shift;
    copy.end = bond.end + shift;
    dst_bonds.push_back(copy);
  }
  for (const auto &face : src_polyhedra) {
    PolyhedronFace copy = face;
    for (auto &vert : copy.vertices) {
      vert = vert + shift;
    }
    dst_polyhedra.push_back(copy);
  }
}

} // namespace

std::shared_ptr<Scene3D> Scene3D::buildVisualSupercell(int rep_a, int rep_b, int rep_c,
                                                       std::size_t max_atoms) const {
  const int rep_x = std::clamp(rep_a, 1, 3);
  const int rep_y = std::clamp(rep_b, 1, 3);
  const int rep_z = std::clamp(rep_c, 1, 3);
  if ((rep_x == 1 && rep_y == 1 && rep_z == 1) || !has_lattice_ || atoms_.empty()) {
    return std::make_shared<Scene3D>(*this);
  }

  auto result = std::make_shared<Scene3D>();
  result->lattice_vectors_ = lattice_vectors_;
  result->inv_lattice_vectors_ = inv_lattice_vectors_;
  result->has_lattice_ = has_lattice_;
  result->in_cell_ = in_cell_;
  result->atom_scale_ = atom_scale_;
  result->bond_radius_ = bond_radius_;
  result->guide_lines_ = guide_lines_;

  const math::Vector3<float> vec_a(lattice_vectors_[0]);
  const math::Vector3<float> vec_b(lattice_vectors_[1]);
  const math::Vector3<float> vec_c(lattice_vectors_[2]);

  const std::size_t total_cells = static_cast<std::size_t>(rep_x) *
                                  static_cast<std::size_t>(rep_y) * static_cast<std::size_t>(rep_z);
  const std::size_t target_atoms = std::min(atoms_.size() * total_cells, max_atoms);
  result->atoms_.reserve(target_atoms);
  result->bonds_.reserve(bonds_.size() * total_cells);

  for (int ix = 0; ix < rep_x; ++ix) {
    for (int iy = 0; iy < rep_y; ++iy) {
      for (int iz = 0; iz < rep_z; ++iz) {
        if (result->atoms_.size() + atoms_.size() > max_atoms && !result->atoms_.empty()) {
          continue;
        }
        const math::Vector3<float> shift = vec_a * static_cast<float>(ix) +
                                           vec_b * static_cast<float>(iy) +
                                           vec_c * static_cast<float>(iz);
        appendShiftedGeometry(atoms_, bonds_, polyhedra_, shift, result->atoms_, result->bonds_,
                              result->polyhedra_);
      }
    }
  }

  // Render supercell outer bounding wireframe
  math::Matrix3<real_t> super_lattice = lattice_vectors_;
  for (std::size_t col = 0; col < 3; ++col) {
    super_lattice[0][col] *= static_cast<real_t>(rep_x);
    super_lattice[1][col] *= static_cast<real_t>(rep_y);
    super_lattice[2][col] *= static_cast<real_t>(rep_z);
  }
  extractUnitCellLines(super_lattice, result->unit_cell_lines_);
  result->updateBounds();
  return result;
}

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
  const math::Vector3<float> helper =
      (std::abs(axis.x()) < 0.9F) ? math::Vector3<float>{1.0F, 0.0F, 0.0F}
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
    out_vertices.push_back(MeshVertex{.position = base_center + (radial * head_radius),
                                      .normal = cone_n,
                                      .color = frame.color});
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

void Scene3D::addMesh(MeshInstance mesh) { meshes_.push_back(std::move(mesh)); }

void Scene3D::addArrow(const ArrowInstance &arrow) { arrows_.push_back(arrow); }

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

  if (const auto *color_col = props.find("Color");
      color_col != nullptr && color_col->type() == core::PropertyType::Vec3f &&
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
