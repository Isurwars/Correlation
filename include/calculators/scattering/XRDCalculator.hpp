/**
 * @file XRDCalculator.hpp
 * @brief X-ray diffraction (XRD) pattern calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/BaseCalculator.hpp"

#include "analysis/DistributionFunctions.hpp"
#include "math/Precision.hpp"

#include <map>
#include <string>

namespace correlation::calculators {

/**
 * @brief Strong type wrapper for X-ray incident radiation wavelength in Angstroms.
 */
struct Wavelength {
  real_t value; ///< Wavelength value in Angstroms (e.g. 1.5406 for Cu K-alpha).
};

/**
 * @brief Strong type wrapper for minimum 2-theta angle in degrees.
 */
struct MinTheta {
  real_t value; ///< Minimum 2-theta scattering angle in degrees.
};

/**
 * @brief Strong type wrapper for maximum 2-theta angle in degrees.
 */
struct MaxTheta {
  real_t value; ///< Maximum 2-theta scattering angle in degrees.
};

/**
 * @brief Strong type wrapper for angular bin width in degrees.
 */
struct BinWidth {
  real_t value; ///< Angular bin resolution in degrees.
};

/**
 * @class XRDCalculator
 * @brief Computes the X-Ray Diffraction (XRD) pattern from g(r).
 */
class XRDCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "X-Ray Diffraction"; }
  [[nodiscard]] std::string_view getShortName() const override { return "XRD"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kScattering; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes the X-Ray Diffraction Pattern (XRD).";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Computes the X-ray diffraction pattern for a single frame.
   * @param[in,out] dists Distribution functions container receiving XRD histogram.
   * @param[in] settings Calculation settings including XRD angular bounds and wavelength.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief High-performance computation of the X-Ray Diffraction (XRD) pattern from g(r).
   *
   * @param[in] g_r_hist Input Radial Distribution Function g(r).
   * @param[in] cell The periodic cell.
   * @param[in] ashcroft_weights Composition-dependent scattering weights.
   * @param[in] lambda X-ray wavelength (Angstrom).
   * @param[in] theta_min Minimum 2-theta angle (degrees).
   * @param[in] theta_max Maximum 2-theta angle (degrees).
   * @param[in] bin_width Angular resolution (degrees).
   * @return A histogram representing intensity vs 2-theta.
   */
  static correlation::analysis::Histogram
  calculate(const correlation::analysis::Histogram &g_r_hist, const correlation::core::Cell &cell,
            const std::map<std::string, real_t> &ashcroft_weights, Wavelength lambda,
            MinTheta theta_min, MaxTheta theta_max, BinWidth bin_width,
            bool use_lorch_modification = false);

  /**
   * @brief Direct reciprocal-space calculation of XRD pattern from partial structure factors S(Q).
   *
   * @param[in] s_q_hist Input Structure Factor histogram S(Q).
   * @param[in] cell The periodic cell.
   * @param[in] ashcroft_weights Composition-dependent scattering weights.
   * @param[in] lambda X-ray wavelength (Angstrom).
   * @param[in] theta_min Minimum 2-theta angle (degrees).
   * @param[in] theta_max Maximum 2-theta angle (degrees).
   * @param[in] bin_width Angular resolution (degrees).
   * @return A histogram representing intensity vs 2-theta.
   */
  static correlation::analysis::Histogram
  calculateFromSq(const correlation::analysis::Histogram &s_q_hist,
                  const correlation::core::Cell &cell,
                  const std::map<std::string, real_t> &ashcroft_weights, Wavelength lambda,
                  MinTheta theta_min, MaxTheta theta_max, BinWidth bin_width);

  /**
   * @brief Calculate the atomic form factor f(Q) for a given element symbol and scattering vector
   * Q.
   * @param[in] symbol Element symbol (e.g. "Ar").
   * @param[in] q_value Magnitude of scattering vector Q in 1/Angstrom.
   * @return Atomic form factor value.
   */
  [[nodiscard]] static real_t getAtomicFormFactor(const std::string &symbol, real_t q_value);

private:
  static std::map<std::string, real_t> calculateConcentrations(const correlation::core::Cell &cell);

  static std::map<std::string, std::vector<real_t>>
  calculatePartialIntegrands(const correlation::analysis::Histogram &g_r_hist,
                             const std::map<std::string, real_t> &ashcroft_weights, real_t delta_r);
};

} // namespace correlation::calculators
