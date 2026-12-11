/**
 * @file GrainSegmentationCalculator.hpp
 * @brief Polycrystalline grain segmentation via symmetry-reduced PTM quaternion misorientation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "core/Cell.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::calculators {

/**
 * @struct GrainSegmentationParams
 * @brief Configuration for orientation-based polycrystalline grain segmentation.
 */
struct GrainSegmentationParams {
  float neighbor_cutoff{3.5F};        ///< Neighbor bonding cutoff radius (Angstroms).
  float misorientation_deg{5.0F};     ///< Maximum crystal misorientation angle within a grain (deg).
  std::size_t min_grain_size{10U};    ///< Minimum atom count for a valid grain (smaller -> ID 0).
  PTMParams ptm_params{};             ///< PTM settings used when precomputed PTM is not provided.
};

/**
 * @struct GrainInfo
 * @brief Summary metadata for a single identified crystalline grain.
 */
struct GrainInfo {
  std::int32_t grain_id{0};                      ///< 1-based grain identifier (sorted largest-first).
  std::size_t atom_count{0U};                    ///< Number of atoms in the grain.
  PTMStructureType structure_type{PTMStructureType::Other}; ///< Dominant crystal phase.
  std::array<float, 4> mean_orientation{1.0F, 0.0F, 0.0F, 0.0F}; ///< Representative quaternion.
};

/**
 * @struct GrainSegmentationResult
 * @brief Per-atom grain IDs, grain sizes, and sorted grain metadata table.
 */
struct GrainSegmentationResult {
  std::vector<std::int32_t> grain_ids;   ///< 1-based grain ID per atom (0 = boundary / amorphous).
  std::vector<std::int32_t> grain_sizes; ///< Size of each atom's assigned grain (0 if unassigned).
  std::vector<GrainInfo> grains;         ///< Summary table of all grains >= min_grain_size.
};

/**
 * @class GrainSegmentationCalculator
 * @brief Clusters crystalline atoms into grains using symmetry-reduced quaternion misorientation
 * angles derived from PTM local orientations.
 */
class GrainSegmentationCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "GrainSegmentation"; }
  [[nodiscard]] std::string_view getShortName() const override { return "grains"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Segments polycrystalline microstructures into grains using PTM quaternion "
           "misorientation.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Computes the symmetry-reduced disorientation angle (in degrees) between two unit
   * quaternions (w, x, y, z) under the crystal symmetry group of structure_type.
   */
  [[nodiscard]] static float computeMisorientationDeg(const std::array<float, 4> &quat_a,
                                                      const std::array<float, 4> &quat_b,
                                                      PTMStructureType structure_type) noexcept;

  /**
   * @brief Segments grains in cell using either precomputed PTMResult or fresh PTM evaluation.
   */
  [[nodiscard]] static GrainSegmentationResult
  calculatePerAtom(const correlation::core::Cell &cell, GrainSegmentationParams params = {},
                   const PTMResult *precomputed_ptm = nullptr);

  /**
   * @brief Computes grain segmentation and writes "grain.id" (Int32) and "grain.size" (Int32)
   * into cell.properties().
   */
  static GrainSegmentationResult writeToPropertyTable(correlation::core::Cell &cell,
                                                      GrainSegmentationParams params = {},
                                                      const PTMResult *precomputed_ptm = nullptr);

  /**
   * @brief Computes a grain-size distribution histogram (grain index vs atom count).
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell, GrainSegmentationParams params = {});
};

} // namespace correlation::calculators
