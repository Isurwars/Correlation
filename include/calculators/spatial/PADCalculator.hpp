/**
 * @file PADCalculator.hpp
 * @brief Plane angle distribution (PAD) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

namespace correlation::calculators {

/**
 * @class PADCalculator
 * @brief Computes the Plane-Angle Distribution (PAD).
 */
class PADCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Plane Angle Distribution"; }
  [[nodiscard]] std::string_view getShortName() const override { return "PAD"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDistributions; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes the Plane-Angle Distribution (PAD).";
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
   * @brief High-performance computation of the Plane Angle Distribution (PAD).
   *
   * @param[in] cell The periodic cell.
   * @param[in] neighbors Structural analyzer containing the neighbor graph.
   * @param[in] bin_width Angular resolution (degrees).
   * @return A map of histograms containing normalized "PAD" and raw "PAD_raw".
   * @throws std::invalid_argument If @p bin_width is less than or equal to zero.
   * @throws std::logic_error If @p neighbors is nullptr.
   */
  [[nodiscard]] static std::map<std::string, correlation::analysis::Histogram>
  calculate(const correlation::core::Cell &cell,
            const correlation::analysis::StructureAnalyzer *neighbors, real_t bin_width);
};

} // namespace correlation::calculators
