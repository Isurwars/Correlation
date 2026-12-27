/**
 * @file TransportCalculator.hpp
 * @brief Green-Kubo autocorrelation transport integration (viscosity, thermal conductivity)
 *        and Einstein ionic conductivity / Haven ratio analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief Result of a Green-Kubo autocorrelation and running-integral calculation.
 */
struct GreenKuboResult {
  std::vector<double> lags;                ///< Lag times (same units as dt).
  std::vector<double> acf;                 ///< Unbiased autocorrelation <J(0) J(t)>.
  std::vector<double> cumulative_integral; ///< Running integral: prefactor * int_0^t acf(tau) dtau.
  double plateau_value{0.0};               ///< Mean of the final 20% of cumulative_integral.
};

/**
 * @brief Result of Nernst-Einstein and collective Einstein ionic conductivity analysis.
 */
struct IonicConductivityResult {
  double nernst_einstein_s_m{0.0};     ///< Uncorrelated Nernst-Einstein conductivity (S/m).
  double collective_einstein_s_m{0.0}; ///< Collective (correlated) ionic conductivity (S/m).
  double haven_ratio{1.0};             ///< Haven ratio H_R = sigma_NE / sigma_collective.
  double tracer_diffusivity_m2_s{0.0}; ///< Tracer diffusion coefficient D = slope / 6 (m^2/s).
};

/**
 * @brief Stateless calculator for Green-Kubo and Einstein transport properties.
 */
class TransportCalculator {
public:
  /**
   * @brief Computes Green-Kubo autocorrelation and running trapezoidal integral for 1 flux series.
   * @param[in] flux Time-ordered flux observations J(t).
   * @param[in] step_dt Timestep between consecutive samples (> 0).
   * @param[in] prefactor Physical prefactor (e.g. V / (k_B T) for viscosity).
   * @param[in] max_lag Maximum lag steps (0 = automatic N / 2).
   * @return GreenKuboResult or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<GreenKuboResult, std::string>
  greenKubo(std::span<const double> flux, double step_dt, double prefactor = 1.0,
            size_t max_lag = 0);

  /**
   * @brief Averages Green-Kubo autocorrelation across multiple independent flux components
   *        (e.g. Pxy, Pxz, Pyz for shear viscosity or Jx, Jy, Jz for thermal conductivity).
   * @param[in] components Vector of equal-length flux time series.
   * @param[in] step_dt Timestep between consecutive samples (> 0).
   * @param[in] prefactor Physical prefactor.
   * @param[in] max_lag Maximum lag steps (0 = automatic N / 2).
   * @return GreenKuboResult or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<GreenKuboResult, std::string>
  greenKuboMultiComponent(const std::vector<std::vector<double>> &components, double step_dt,
                          double prefactor = 1.0, size_t max_lag = 0);

  /**
   * @brief Computes Nernst-Einstein conductivity, collective conductivity, and Haven ratio.
   * @param[in] volume_a3 Simulation cell volume in cubic Angstroms (> 0).
   * @param[in] temperature_k Temperature in Kelvin (> 0).
   * @param[in] times_ps Lag times in picoseconds (length >= 4).
   * @param[in] tracer_msd_a2 Mean-squared displacement <|r_i(t) - r_i(0)|^2> in A^2.
   * @param[in] collective_charge_msd_e2a2 Collective charge MSD <|sum_i q_i dr_i(t)|^2> in e^2*A^2.
   * @param[in] sum_q2_e2 Sum of squared ionic charges sum_i q_i^2 in e^2 (> 0).
   * @return IonicConductivityResult or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<IonicConductivityResult, std::string>
  ionicConductivity(double volume_a3, double temperature_k, std::span<const double> times_ps,
                    std::span<const double> tracer_msd_a2,
                    std::span<const double> collective_charge_msd_e2a2, double sum_q2_e2);
};

} // namespace correlation::analysis::thermo
