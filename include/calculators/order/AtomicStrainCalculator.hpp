/**
 * @file AtomicStrainCalculator.hpp
 * @brief Local Green-Lagrangian strain tensor, von Mises shear strain, volumetric strain, and
 * Falk-Langer D^2_min calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace correlation::calculators {

/**
 * @struct AtomicStrainParams
 * @brief Configuration parameters for local atomic strain tensor calculation.
 */
struct AtomicStrainParams {
  real_t cutoff{static_cast<real_t>(3.5)}; ///< Reference-frame neighbor cutoff radius (Angstroms).
  bool use_affine_mapping{false};          ///< Map reference coordinates via current/ref box ratio.
  std::size_t num_bins{100U};              ///< Histogram bin count for von Mises shear strain.
  real_t max_von_mises{static_cast<real_t>(1.0)}; ///< Upper bound for von Mises histogram.
};

/**
 * @struct AtomicStrainResult
 * @brief Per-atom strain invariants, symmetric Green-Lagrangian tensors, D^2_min, and
 * displacements.
 */
struct AtomicStrainResult {
  /// Symmetric Green-Lagrangian strain (Exx, Eyy, Ezz, Exy, Exz, Eyz) per atom.
  std::vector<std::array<float, 6>> strain_tensors;
  std::vector<float> volumetric_strain; ///< (Exx + Eyy + Ezz) / 3 per atom.
  std::vector<float> von_mises_strain;  ///< Local shear invariant eta_Mises per atom.
  std::vector<float> d2_min;            ///< Falk-Langer non-affine squared displacement (A^2).
  std::vector<std::array<float, 3>> displacements; ///< Minimum-image displacement vectors (A).
  std::vector<std::uint8_t> valid;                 ///< 1 if local V matrix was invertible, else 0.
};

/**
 * @class AtomicStrainCalculator
 * @brief Computes local deformation gradient F_i, Green-Lagrangian strain E_i, von Mises shear
 * invariant, volumetric strain, and non-affine squared displacement D^2_min.
 *
 * Citations:
 * - M. L. Falk and J. S. Langer, Phys. Rev. E 57, 7192 (1998).
 * - F. Shimizu, S. Ogata, and J. Li, Mater. Trans. 48, 2923 (2007).
 */
class AtomicStrainCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "AtomicStrain"; }
  [[nodiscard]] std::string_view getShortName() const override { return "strain"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes local Green-Lagrangian strain tensor, von Mises shear strain, and D^2_min.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return false; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return true; }

  void calculateTrajectory(correlation::analysis::DistributionFunctions &dists,
                           const correlation::core::Trajectory &traj,
                           const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Computes per-atom atomic strain comparing current_cell against reference_cell.
   * @param[in] reference_cell Undeformed reference configuration.
   * @param[in] current_cell Deformed configuration (must match atomCount()).
   * @param[in] params Cutoff and affine-mapping options.
   * @return AtomicStrainResult containing tensors, invariants, D^2_min, and displacements.
   */
  [[nodiscard]] static AtomicStrainResult
  calculatePerAtom(const correlation::core::Cell &reference_cell,
                   const correlation::core::Cell &current_cell, AtomicStrainParams params = {});

  /**
   * @brief Computes atomic strain and writes "strain.tensor", "strain.volumetric",
   * "strain.von_mises", "strain.d2min", and "displacement" into current_cell.properties().
   * @param[in] reference_cell Undeformed reference configuration.
   * @param[in,out] current_cell Deformed configuration receiving PropertyTable columns.
   * @param[in] params Cutoff and affine-mapping options.
   * @return Computed AtomicStrainResult.
   */
  static AtomicStrainResult writeToPropertyTable(const correlation::core::Cell &reference_cell,
                                                 correlation::core::Cell &current_cell,
                                                 AtomicStrainParams params = {});

  /**
   * @brief Computes a 1D histogram of von Mises local shear strain across all valid atoms.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &reference_cell,
            const correlation::core::Cell &current_cell, AtomicStrainParams params = {});
};

} // namespace correlation::calculators
