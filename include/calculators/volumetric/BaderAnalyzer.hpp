/**
 * @file BaderAnalyzer.hpp
 * @brief In-house near-grid steepest-ascent Bader charge partitioning on VolumetricGrid.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/VolumetricGrid.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace correlation::calculators::volumetric {

/**
 * @brief Configuration options for Bader charge analysis.
 */
struct BaderOptions {
  double vacuum_tolerance{1e-6}; ///< Voxels strictly below this density are assigned to vacuum.
};

/**
 * @brief Integrated Bader basin properties for a single atom.
 */
struct BaderAtomResult {
  size_t atom_index{0};   ///< Atom index in the Cell.
  std::string element;    ///< Chemical symbol of the atom.
  double charge{0.0};     ///< Integrated density in the basin: sum(rho) * voxelVolume().
  double volume_a3{0.0};  ///< Basin volume in cubic Angstroms.
  size_t voxel_count{0};  ///< Number of grid voxels assigned to this atom.
  double max_density{0.0}; ///< Maximum density value inside the basin.
};

/**
 * @brief Complete Bader partitioning result over a VolumetricGrid.
 */
struct BaderResult {
  std::vector<BaderAtomResult> atoms; ///< Per-atom Bader charge and volume summaries.
  double total_charge{0.0};           ///< Total integrated charge over the entire cell.
  double vacuum_charge{0.0};          ///< Integrated charge in vacuum voxels.
  size_t vacuum_voxels{0};            ///< Count of vacuum voxels.
  double total_volume_a3{0.0};        ///< Total cell volume (sum of atomic + vacuum volumes).
  size_t num_maxima{0};               ///< Number of distinct density maxima discovered.
  std::vector<int32_t> basin_labels;  ///< Per-voxel atom index (or -1 for vacuum), row-major.
};

/**
 * @brief Stateless calculator performing periodic steepest-ascent Bader charge analysis.
 *
 * Uses exact Cartesian neighbor step lengths (26-neighborhood) so non-orthogonal
 * cells are handled accurately, with iterative path compression for O(N) basin assignment.
 */
class BaderAnalyzer {
public:
  /**
   * @brief Partitions a periodic 3D scalar density grid into atomic Bader basins.
   * @param[in] grid Periodic volumetric charge density grid with attached Cell atoms.
   * @param[in] options Analysis thresholds (e.g. vacuum cutoff).
   * @return BaderResult or an error string if the grid or cell is empty.
   */
  [[nodiscard]] static std::expected<BaderResult, std::string>
  analyze(const core::VolumetricGrid &grid, const BaderOptions &options = {});
};

} // namespace correlation::calculators::volumetric
