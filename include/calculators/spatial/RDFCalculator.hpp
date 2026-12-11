/**
 * @file RDFCalculator.hpp
 * @brief Radial distribution function (RDF) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/contracts/ISpatialCalculator.hpp"
#include "math/Constants.hpp"

#include <map>
#include <string>

namespace correlation::calculators {

/**
 * @class RDFCalculator
 * @brief Computes the Radial Distribution Function (RDF), also known as the
 * pair correlation function `g(r)`.
 *
 * It calculates the local particle density around a reference atom as a
 * function of distance `r`. From `g(r)`, it also calculates:L
 * - `G(r)`: The reduced pair distribution function, `G(r) = 4 * \pi * r *
 * \rho_0 * (g(r) - 1)`.
 * - `J(r)`: The radial distribution function related to the coordination
 * number, `J(r) = 4 * \pi * r^2 * \rho_0 * g(r)`.
 */
class RDFCalculator : public ISpatialCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "Radial Distribution Function"; }
  [[nodiscard]] std::string_view getShortName() const override { return "RDF"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kDistributions; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes radial distribution functions g(r), J(r), and G(r).";
  }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Calculates the J(r), g(r), and G(r) histograms for the given cell
   * and pair distances.
   *
   * @param[in] cell The simulation correlation::core::Cell containing atoms and
   * lattice information.
   * @param[in] neighbors The StructureAnalyzer containing pre-computed pair
   * distances.
   * @param[in] ashcroft_weights The Ashcroft-Langreth scattering weights for
   * assembling the total `g(r)` from partials.
   * @param[in] r_max The maximum radius to calculate the RDF up to.
   * @param[in] r_bin_width The histogram bin width in Angstroms.
   * @param[in] max_radius The maximum allowable cutoff radius ceiling (default: 50.0 Angstroms).
   * @return A map containing the `J(r)`, `g(r)`, and `G(r)` histograms, both
   * partial and total.
   * @throws std::invalid_argument If r_bin_width or r_max is non-positive, or if r_max >
   * max_radius.
   * @throws std::logic_error If cell volume is non-positive.
   */
  [[nodiscard]] static std::map<std::string, correlation::analysis::Histogram>
  calculate(const correlation::core::Cell &cell,
            const correlation::analysis::StructureAnalyzer *neighbors,
            const std::map<std::string, real_t> &ashcroft_weights, real_t r_max, real_t r_bin_width,
            real_t max_radius = correlation::math::MAX_CUTOFF_RADIUS);
};

} // namespace correlation::calculators
