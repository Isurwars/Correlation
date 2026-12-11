/**
 * @file DihedralCalculator.hpp
 * @brief Dihedral angle histogram calculator.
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
 * @struct DihedralHistogramConfig
 * @brief Configuration for inline 4-body dihedral angle histogramming.
 */
struct DihedralHistogramConfig {
  real_t min_angle_deg{static_cast<real_t>(-180.0)}; ///< Lower dihedral bound in degrees.
  real_t max_angle_deg{static_cast<real_t>(180.0)};  ///< Upper dihedral bound in degrees.
  real_t bin_width_deg{static_cast<real_t>(2.0)};    ///< Bin width in degrees.
};

/**
 * @struct FlatDihedralHistogram
 * @brief Contiguous flat 5D histogram `[eA][eB][eC][eD][bin]` storing raw dihedral counts.
 */
struct FlatDihedralHistogram {
  size_t num_elements{0};       ///< Number of distinct chemical elements.
  size_t num_bins{0};           ///< Number of dihedral bins.
  std::vector<uint64_t> counts; ///< Flat counts `(((eA * E + eB) * E + eC) * E + eD) * B + bin`.

  /**
   * @brief Returns a read-only view of the dihedral bins for a species quadruplet `(eA, eB, eC,
   * eD)`.
   */
  [[nodiscard]] std::span<const uint64_t>
  quadrupletBins(size_t elem_a, size_t elem_b, size_t elem_c, size_t elem_d) const noexcept {
    if (num_bins == 0U || elem_a >= num_elements || elem_b >= num_elements ||
        elem_c >= num_elements || elem_d >= num_elements) {
      return {};
    }
    const size_t offset =
        (((elem_a * num_elements + elem_b) * num_elements + elem_c) * num_elements + elem_d) *
        num_bins;
    return std::span<const uint64_t>(counts.data() + offset, num_bins);
  }
};

/**
 * @class DihedralCalculator
 * @brief Computes inline 4-body dihedral (torsion) angle histograms directly from a NeighborGraph.
 *
 * Precomputes plane normals once per central bond `(B, C)` and accumulates directly into
 * cache-aligned flat `uint64_t` histograms to eliminate intermediate 5D tensor allocations.
 */
class DihedralCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Dihedral Angles (Histogram)"; }
  [[nodiscard]] std::string_view getShortName() const override { return "Dihedral"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDistributions; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes 4-body dihedral angle histograms for structural analysis.";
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
   * @brief Computes a flat inline 4-body dihedral angle histogram directly from the neighbor graph.
   *
   * @param[in] cell The simulation cell containing atoms and elements.
   * @param[in] graph The pre-computed CSR neighbor graph.
   * @param[in] config Dihedral binning range and resolution in degrees.
   * @return FlatDihedralHistogram with symmetric quadruplet bin counts.
   * @throws std::invalid_argument If `bin_width_deg <= 0` or `max_angle_deg <= min_angle_deg`.
   */
  [[nodiscard]] static FlatDihedralHistogram
  computeHistogram(const correlation::core::Cell &cell,
                   const correlation::core::NeighborGraph &graph,
                   const DihedralHistogramConfig &config = {});
};

} // namespace correlation::calculators
