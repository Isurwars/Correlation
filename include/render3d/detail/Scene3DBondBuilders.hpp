/**
 * @file Scene3DBondBuilders.hpp
 * @brief Internal spatial-grid bond, atom, and wireframe builders for Scene3D.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/BondCutoffEngine.hpp"
#include "render3d/Scene3D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace correlation::render3d::scene_detail {

inline constexpr RgbaColor K_UNIT_CELL_COLOR{.r = 190, .g = 195, .b = 205, .a = 220};
inline constexpr float K_MIN_BOND_DISTANCE = 0.4F;
inline constexpr float K_MIN_BOND_DISTANCE_SQ = K_MIN_BOND_DISTANCE * K_MIN_BOND_DISTANCE;
inline constexpr std::size_t K_MAX_BONDS = 500000;
inline constexpr int K_MAX_GRID_DIM = 96;
inline constexpr int K_MAX_PBC_GRID_DIM = 64;
inline constexpr uint32_t K_EMPTY_CELL = std::numeric_limits<uint32_t>::max();

struct CutoffRangeSq {
  float min_sq{K_MIN_BOND_DISTANCE_SQ};
  float max_sq{0.0F};
};

[[nodiscard]] RgbaColor applyDimFactor(const RgbaColor &color, float dim_factor) noexcept;

[[nodiscard]] CutoffRangeSq
resolveBondCutoffSq(const AtomInstance &atom_i, const AtomInstance &atom_j, double cutoff_scale,
                    const analysis::BondCutoffMatrix *bond_cutoffs) noexcept;

[[nodiscard]] float computeMaxSearchCutoff(const std::vector<AtomInstance> &atoms,
                                           double cutoff_scale,
                                           const analysis::BondCutoffMatrix *bond_cutoffs) noexcept;

void generateBoxEdges(const std::array<math::Vector3<float>, 8> &vertices,
                      std::vector<LineSegment> &lines);

void extractUnitCellLines(const math::Matrix3<real_t> &lattice,
                          std::vector<LineSegment> &out_lines);

void extractAtoms(const std::vector<core::Atom> &cell_atoms, const math::Matrix3<real_t> &lattice,
                  const math::Matrix3<real_t> &inv_lattice, bool has_lattice, bool in_cell,
                  float atom_scale, std::vector<AtomInstance> &out_atoms);

void extractBonds(const std::vector<AtomInstance> &atoms, double cutoff_scale, float bond_radius,
                  const analysis::BondCutoffMatrix *bond_cutoffs,
                  std::vector<BondInstance> &out_bonds);

void extractInCellBonds(const std::vector<AtomInstance> &atoms,
                        const math::Matrix3<real_t> &lattice,
                        const math::Matrix3<real_t> &inv_lattice, double cutoff_scale,
                        float bond_radius, const analysis::BondCutoffMatrix *bond_cutoffs,
                        std::vector<BondInstance> &out_bonds);

} // namespace correlation::render3d::scene_detail
