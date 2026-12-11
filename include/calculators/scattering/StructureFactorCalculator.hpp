/**
 * @file StructureFactorCalculator.hpp
 * @brief Structure factor S(Q) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

namespace correlation::calculators {

/**
 * @class StructureFactorCalculator
 * @brief Computes the static structure factor S(Q) using plane wave summation
 *        over reciprocal lattice vectors for periodic systems.
 *
 * For each reciprocal lattice vector q, computes:
 *   rho(q) = sum_j exp(i q . r_j)
 *   S(q)   = |rho(q)|^2 / N
 *
 * Results are averaged over q-vectors with similar magnitudes (|q| shells).
 */
class StructureFactorCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Static Structure Factor"; }
  [[nodiscard]] std::string_view getShortName() const override { return "SQ"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kScattering; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes the static structure factor S(Q) via plane wave summation "
           "over reciprocal lattice vectors (for periodic systems).";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Computes static structure factor S(Q) for a single frame.
   * @param[in,out] dists Distribution functions container receiving S(Q) histogram.
   * @param[in] settings Calculation parameters including q_max and q_bin_width.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;
};

} // namespace correlation::calculators
