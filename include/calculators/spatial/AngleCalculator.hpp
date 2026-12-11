/**
 * @file AngleCalculator.hpp
 * @brief Calculator for 3-body plane angle histogram distributions.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"

#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace correlation::calculators {

/**
 * @struct AngleHistogramConfig
 * @brief Configuration for inline 3-body plane angle histogramming.
 */
struct AngleHistogramConfig {
  real_t min_angle_deg{static_cast<real_t>(0.0)};   ///< Lower angular bound in degrees.
  real_t max_angle_deg{static_cast<real_t>(180.0)}; ///< Upper angular bound in degrees.
  real_t bin_width_deg{static_cast<real_t>(1.0)};   ///< Bin width in degrees.
};

/**
 * @struct FlatAngleHistogram
 * @brief Contiguous flat 4D histogram `[outer1][center][outer2][bin]` storing raw angle counts.
 */
struct FlatAngleHistogram {
  size_t num_elements{0};       ///< Number of distinct chemical elements.
  size_t num_bins{0};           ///< Number of angular bins.
  std::vector<uint64_t> counts; ///< Flat counts `((outer1 * E + center) * E + outer2) * B + bin`.

  /**
   * @brief Returns a read-only view of the angular bins for a species triplet `(outer1, center,
   * outer2)`.
   */
  [[nodiscard]] std::span<const uint64_t> tripletBins(size_t outer1, size_t center,
                                                      size_t outer2) const noexcept {
    if (num_bins == 0U || outer1 >= num_elements || center >= num_elements ||
        outer2 >= num_elements) {
      return {};
    }
    const size_t offset = ((outer1 * num_elements + center) * num_elements + outer2) * num_bins;
    return std::span<const uint64_t>(counts.data() + offset, num_bins);
  }
};

/**
 * @class AngleCalculator
 * @brief Computes inline 3-body plane angle histograms directly from a NeighborGraph.
 *
 * Uses unit-vector SoA blocks, SIMD dot products, and exact cosine-edge binning to
 * avoid materializing intermediate angle arrays and transcendental `acos` calls.
 */
class AngleCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Bond Angles (Histogram)"; }
  [[nodiscard]] std::string_view getShortName() const override { return "Angle"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDistributions; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes 3-body plane angle histograms for structural analysis.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Dispatches the calculation for a single configuration frame.
   * @param[in,out] dists Distribution functions container.
   * @param[in] settings Current analysis configuration settings.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Computes a flat inline 3-body plane angle histogram directly from the neighbor graph.
   *
   * @param[in] cell The simulation cell containing atoms and elements.
   * @param[in] graph The pre-computed CSR neighbor graph.
   * @param[in] config Angular binning range and resolution in degrees.
   * @return FlatAngleHistogram with symmetric triplet bin counts (`triplet(a, c, b) == triplet(b,
   * c, a)`).
   * @throws std::invalid_argument If `bin_width_deg <= 0` or `max_angle_deg <= min_angle_deg`.
   */
  [[nodiscard]] static FlatAngleHistogram
  computeHistogram(const correlation::core::Cell &cell,
                   const correlation::core::NeighborGraph &graph,
                   const AngleHistogramConfig &config = {});
};

} // namespace correlation::calculators
