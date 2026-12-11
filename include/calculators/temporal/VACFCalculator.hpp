/**
 * @file VACFCalculator.hpp
 * @brief Velocity autocorrelation function (VACF) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Trajectory.hpp"

#include <map>
#include <string>

namespace correlation::calculators {

/**
 * @class VACFCalculator
 * @brief Computes the Velocity Autocorrelation Function (VACF).
 */
class VACFCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override {
    return "Velocity Autocorrelation Function";
  }
  [[nodiscard]] std::string_view getShortName() const override { return "VACF"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDynamicsVibrations; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes the Velocity Autocorrelation Function (VACF).";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return false; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return true; }

  /**
   * @brief Dispatches the calculation for an entire trajectory.
   *
   * @param[in,out] dists Distribution functions container to append results to.
   * @param[in] traj Atomic trajectory container.
   * @param[in] settings Current analysis configuration settings.
   */
  void calculateTrajectory(correlation::analysis::DistributionFunctions &dists,
                           const correlation::core::Trajectory &traj,
                           const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief High-performance computation of the Velocity Autocorrelation Function (VACF).
   *
   * @param[in] traj The source trajectory containing atomic velocities.
   * @param[in] max_correlation_frames Maximum time lag (dt) for correlation.
   * @param[in] start_frame Index of the first frame to include.
   * @param[in] end_frame Index of the last frame to include.
   * @return A map of histograms (VACF per element).
   */
  [[nodiscard]] static std::map<std::string, correlation::analysis::Histogram>
  calculate(const correlation::core::Trajectory &traj,
            correlation::analysis::MaxFrames max_correlation_frames,
            correlation::analysis::StartFrame start_frame,
            correlation::analysis::EndFrame end_frame);
};

} // namespace correlation::calculators
