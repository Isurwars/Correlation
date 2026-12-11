/**
 * @file SDFCalculator.hpp
 * @brief Spatial Distribution Function (SDF) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

#include <string>

namespace correlation::calculators {

/**
 * @class SDFCalculator
 * @brief Computes the Spatial Distribution Function (SDF) in 3D.
 *
 * It calculates the 3D density of particles. The results are stored
 * as flattened 3D grids in the DistributionFunctions::Histogram to
 * enable standard accumulation and averaging.
 */
class SDFCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override {
    return "Spatial Distribution Function (3D)";
  }
  [[nodiscard]] std::string_view getShortName() const override { return "SDF"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDistributions; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes the 3D Spatial Distribution Function (SDF) density grid.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Computes 3D Spatial Distribution Function on a frame.
   * @param[in,out] dists Target distribution functions.
   * @param[in] settings Calculation settings.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;
};

} // namespace correlation::calculators
