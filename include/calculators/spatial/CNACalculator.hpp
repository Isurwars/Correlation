/**
 * @file CNACalculator.hpp
 * @brief Common Neighbor Analysis (CNA) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */
#pragma once

#include "calculators/BaseCalculator.hpp"

namespace correlation::calculators {

/**
 * @class CNACalculator
 * @brief Performs Common Neighbor Analysis (CNA) to classify local structures.
 */
class CNACalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Common Neighbor Analysis"; }
  [[nodiscard]] std::string_view getShortName() const override { return "CNA"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Common Neighbor Analysis for local environment classification.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Dispatches the calculation for a single configuration frame.
   *
   * @param[in,out] dists Distribution functions container to append results to.
   * @param[in] settings Current analysis configuration settings.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Performs CNA on a single cell.
   *
   * @param[in] cell The simulation cell.
   * @param[in] neighbors The structural analyzer with neighbor info.
   * @return A histogram of CNA indices.
   * @throws std::logic_error If @p neighbors is nullptr.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell,
            const correlation::analysis::StructureAnalyzer *neighbors);
};

} // namespace correlation::calculators
