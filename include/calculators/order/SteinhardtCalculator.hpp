/**
 * @file SteinhardtCalculator.hpp
 * @brief Steinhardt bond-order parameter calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

#include <complex>

namespace correlation::calculators {

/**
 * @struct SteinhardtOptions
 * @brief Fine-grained execution options for Steinhardt parameter evaluations.
 */
struct SteinhardtOptions {
  bool keep_q6m{false}; ///< Retain normalized q6m vectors (size N * 13) for TWF and g6(r).
};

/**
 * @class SteinhardtCalculator
 * @brief Computes Steinhardt Bond-Orientational Parameters (Q4, Q6, W6).
 */
class SteinhardtCalculator : public BaseCalculator {
public:
  using SteinhardtOptions = correlation::calculators::SteinhardtOptions;

  [[nodiscard]] std::string_view getName() const override { return "Steinhardt Order Parameters"; }
  [[nodiscard]] std::string_view getShortName() const override { return "Steinhardt"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kLocalOrder; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes Steinhardt Bond-Orientational Parameters (Q4, Q6, W6).";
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
   * @brief High-performance computation of Steinhardt parameters (Q4, Q6, W6).
   *
   * @param[in] cell The periodic cell.
   * @param[in] neighbors Structural analyzer containing the neighbor graph.
   * @return A map of histograms for each requested parameter.
   * @throws std::logic_error If @p neighbors is nullptr.
   */
  static std::map<std::string, correlation::analysis::Histogram>
  calculate(const correlation::core::Cell &cell,
            const correlation::analysis::StructureAnalyzer *neighbors);

  /**
   * @struct SphericalAngles
   * @brief Spherical polar coordinates (theta, phi) for angular calculations.
   */
  struct SphericalAngles {
    real_t theta{0.0};
    real_t phi{0.0};
  };

  /**
   * @struct SingleAtomSteinhardt
   * @brief Holds calculated Steinhardt order parameters for an individual atom.
   */
  struct SingleAtomSteinhardt {
    real_t Q4{0.0};     ///< Q4 bond-orientational order parameter.
    real_t Q6{0.0};     ///< Q6 bond-orientational order parameter.
    real_t W4_hat{0.0}; ///< Normalized W4 bond-orientational order parameter.
    real_t W6_hat{0.0}; ///< Normalized W6 bond-orientational order parameter.
    real_t Q4_bar{0.0}; ///< Lechner-Dellago averaged Q4 order parameter.
    real_t Q6_bar{0.0}; ///< Lechner-Dellago averaged Q6 order parameter.
  };

  /**
   * @struct SteinhardtParams
   * @brief Per-atom arrays of Steinhardt order parameters across an atomic configuration frame.
   */
  struct SteinhardtParams {
    std::vector<real_t> Q4;     ///< Per-atom Q4 values.
    std::vector<real_t> Q6;     ///< Per-atom Q6 values.
    std::vector<real_t> W4_hat; ///< Per-atom W4_hat values.
    std::vector<real_t> W6_hat; ///< Per-atom W6_hat values.
    std::vector<real_t> Q4_bar; ///< Per-atom Q4_bar values.
    std::vector<real_t> Q6_bar; ///< Per-atom Q6_bar values.
    std::optional<std::vector<std::complex<real_t>>>
        q6m_normalized; ///< Flattened N * 13 unit vectors.
  };

  /**
   * @brief High-performance computation of per-atom Steinhardt parameters.
   *
   * @param[in] cell The periodic cell.
   * @param[in] neighbors Structural analyzer containing the neighbor graph.
   * @param[in] options Options specifying optional vector retention.
   * @return SteinhardtParams containing arrays of per-atom order parameters.
   * @throws std::logic_error If @p neighbors is nullptr.
   */
  [[nodiscard]] static SteinhardtParams
  calculatePerAtom(const correlation::core::Cell &cell,
                   const correlation::analysis::StructureAnalyzer *neighbors,
                   SteinhardtOptions options = {});

  /**
   * @brief Computes the complex spherical harmonic @f$ Y_l^m(\theta, \phi) @f$.
   *
   * @param degree Degree of the harmonic.
   * @param order Order of the harmonic.
   * @param angles Structure containing the theta and phi angles.
   * @return The complex value of the spherical harmonic.
   */
  [[nodiscard]] static std::complex<real_t> sphericalHarmonic(int degree, int order,
                                                              SphericalAngles angles);

  /**
   * @struct Wigner3jParams
   * @brief Bundles angular momentum indices for the Wigner 3-j symbol calculation.
   */
  struct Wigner3jParams {
    int j_one{0};   ///< First angular momentum quantum number.
    int j_two{0};   ///< Second angular momentum quantum number.
    int j_three{0}; ///< Third angular momentum quantum number.
    int m_one{0};   ///< First magnetic projection quantum number.
    int m_two{0};   ///< Second magnetic projection quantum number.
    int m_three{0}; ///< Third magnetic projection quantum number.
  };

  /**
   * @brief Computes the Wigner 3-j symbol using the Racah formula.
   *
   * @param params Wigner 3-j symbol quantum numbers.
   * @return The scalar value of the 3-j symbol.
   */
  [[nodiscard]] static real_t wigner3j(Wigner3jParams params);
};

} // namespace correlation::calculators
