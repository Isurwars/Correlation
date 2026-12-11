/**
 * @file LocalEntropyCalculator.hpp
 * @brief Local Entropic Fingerprint order parameter calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

namespace correlation::calculators {

/**
 * @brief Parameters for the Local Entropic Fingerprint (LEF) calculation.
 */
struct LocalEntropyParams {
  real_t cutoff = static_cast<real_t>(5.0); ///< Integration cutoff radius Rc in Angstroms.
  real_t sigma = static_cast<real_t>(0.2);  ///< Gaussian kernel standard deviation in Angstroms.
};

/**
 * @class LocalEntropyCalculator
 * @brief Computes the Local Entropic Fingerprint (LEF) for all atoms.
 *
 * The local entropy measures the degree of local order around each atom
 * based on its local pair correlation function.
 */
class LocalEntropyCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Local Entropy Fingerprint"; }
  [[nodiscard]] std::string_view getShortName() const override { return "LEF"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kLocalOrder; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes the Local Entropic Fingerprint (LEF) distribution.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Computes the per-atom Local Entropic Fingerprint for all atoms in the cell.
   *
   * @param[in] cell The periodic cell.
   * @param[in] neighbors Optional structural analyzer (for backwards compatibility).
   * @param[in] params Integration cutoff and Gaussian smoothing parameters.
   * @return A vector of local entropy values per atom.
   */
  [[nodiscard]] static std::vector<real_t>
  calculatePerAtom(const correlation::core::Cell &cell,
                   const correlation::analysis::StructureAnalyzer *neighbors = nullptr,
                   LocalEntropyParams params = {});

  /**
   * @brief Computes the Local Entropic Fingerprint for all atoms in the cell.
   *
   * @param[in] cell The periodic cell.
   * @param[in] neighbors Optional structural analyzer (for backwards compatibility).
   * @param[in] params Integration cutoff and Gaussian smoothing parameters.
   * @return A histogram of local entropy values.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell,
            const correlation::analysis::StructureAnalyzer *neighbors = nullptr,
            LocalEntropyParams params = {});
};

} // namespace correlation::calculators
