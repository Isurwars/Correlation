/**
 * @file CSPCalculator.hpp
 * @brief Centrosymmetry Parameter (CSP) calculator (Kelchner et al., PRB 1998).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"

#include <cstddef>
#include <vector>

namespace correlation::calculators {

/**
 * @struct CSPParams
 * @brief Configuration parameters for Centrosymmetry Parameter (CSP) calculation.
 */
struct CSPParams {
  std::size_t num_neighbors{12U};               ///< Even neighbor count (12 for FCC, 8 for BCC).
  std::size_t num_bins{100U};                   ///< Histogram bin count for distribution output.
  real_t max_domain{static_cast<real_t>(25.0)}; ///< Upper domain bound for CSP histogram (A^2).
};

/**
 * @class CSPCalculator
 * @brief Computes Kelchner-Plimpton-Hamilton centrosymmetry parameter per atom.
 *
 * Citation: C. L. Kelchner, S. J. Plimpton, and J. C. Hamilton, Phys. Rev. B 58, 11085 (1998).
 * Ideal centrosymmetric lattices (FCC with N=12, BCC with N=8) yield CSP = 0.
 */
class CSPCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Centrosymmetry"; }
  [[nodiscard]] std::string_view getShortName() const override { return "csp"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kCrystalsDefects; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes Kelchner-Plimpton-Hamilton centrosymmetry parameter (CSP) for defect "
           "detection.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Computes per-atom centrosymmetry parameter values in A^2.
   * @param[in] cell Periodic simulation cell.
   * @param[in] params CSP configuration (must have even num_neighbors >= 2).
   * @return Vector of CSP values per atom.
   */
  [[nodiscard]] static std::vector<real_t> calculatePerAtom(const correlation::core::Cell &cell,
                                                            CSPParams params = {});

  /**
   * @brief Computes CSP values and stores them as Float32 column "csp" in cell.properties().
   * @param[in,out] cell Periodic simulation cell.
   * @param[in] params CSP configuration.
   */
  static void writeToPropertyTable(correlation::core::Cell &cell, CSPParams params = {});

  /**
   * @brief Computes CSP distribution histogram across all atoms.
   * @param[in] cell Periodic simulation cell.
   * @param[in] params CSP configuration.
   * @return 1D Histogram of CSP values.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell, CSPParams params = {});
};

} // namespace correlation::calculators
