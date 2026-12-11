/**
 * @file WignerSeitzCalculator.hpp
 * @brief Wigner-Seitz reference-frame point-defect analysis (vacancies, interstitials, antisites).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"

#include <cstddef>
#include <cstdint>
#include <vector>

namespace correlation::calculators {

/**
 * @struct WignerSeitzParams
 * @brief Configuration options for Wigner-Seitz point-defect analysis.
 */
struct WignerSeitzParams {
  bool use_affine_mapping{true}; ///< Map displaced coordinates into reference box via fractional
                                 ///< coordinates (handles NPT volume changes).
};

/**
 * @struct WignerSeitzResult
 * @brief Per-site occupancies, antisite flags, per-atom site assignments, and summary defect
 * counts.
 */
struct WignerSeitzResult {
  std::vector<std::int32_t> site_occupancy;     ///< Occupancy per reference site (0=vac, >=2=int).
  std::vector<std::uint8_t> site_antisite;      ///< 1 if singly-occupied by a different species.
  std::vector<std::int32_t> atom_assigned_site; ///< Reference site index for each displaced atom.
  std::size_t vacancy_count{0U};                ///< Total sites with occupancy == 0.
  std::size_t interstitial_count{0U};           ///< Total excess atoms sum(max(occ - 1, 0)).
  std::size_t antisite_count{0U};               ///< Total singly-occupied species swaps.
};

/**
 * @class WignerSeitzCalculator
 * @brief Performs Wigner-Seitz cell analysis comparing a displaced Cell against a reference Cell.
 *
 * Assigns each atom in current_cell to its nearest periodic reference lattice site in
 * reference_cell (its Voronoi / Wigner-Seitz cell). Conservation invariant:
 * sum(site_occupancy) == current_cell.atomCount().
 */
class WignerSeitzCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "WignerSeitz"; }
  [[nodiscard]] std::string_view getShortName() const override { return "ws"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Identifies vacancies, interstitials, and antisites via Wigner-Seitz reference-cell "
           "analysis.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return false; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return true; }

  void calculateTrajectory(correlation::analysis::DistributionFunctions &dists,
                           const correlation::core::Trajectory &traj,
                           const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Runs Wigner-Seitz defect analysis between reference_cell and current_cell.
   * @param[in] reference_cell Undistorted reference lattice sites.
   * @param[in] current_cell Displaced configuration (atom count may differ from reference).
   * @param[in] params Affine mapping configuration.
   * @return WignerSeitzResult with per-site occupancy, antisite flags, and defect totals.
   */
  [[nodiscard]] static WignerSeitzResult calculatePerSite(const correlation::core::Cell &reference_cell,
                                                          const correlation::core::Cell &current_cell,
                                                          WignerSeitzParams params = {});

  /**
   * @brief Computes Wigner-Seitz analysis and populates PropertyTable columns on current_cell:
   * "ws.site_index" (Int32) and "ws.site_occupancy" (Int32).
   * @param[in] reference_cell Reference lattice configuration.
   * @param[in,out] current_cell Displaced configuration receiving per-atom WS properties.
   * @param[in] params Affine mapping configuration.
   * @return Computed WignerSeitzResult.
   */
  static WignerSeitzResult writeToPropertyTable(const correlation::core::Cell &reference_cell,
                                                correlation::core::Cell &current_cell,
                                                WignerSeitzParams params = {});

  /**
   * @brief Builds a lightweight defect-only Cell containing only vacancy (occ==0) and interstitial
   * (occ>=2) reference sites with "ws.occupancy" attached for 3D visualization.
   */
  [[nodiscard]] static correlation::core::Cell
  buildDefectCell(const correlation::core::Cell &reference_cell, const WignerSeitzResult &result);

  /**
   * @brief Computes a categorical occupancy histogram (0=Vacancy, 1=Normal, 2=Interstitial,
   * 3=Multi-Interstitial).
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &reference_cell,
            const correlation::core::Cell &current_cell, WignerSeitzParams params = {});
};

} // namespace correlation::calculators
