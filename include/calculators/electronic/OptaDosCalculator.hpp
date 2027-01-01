/**
 * @file OptaDosCalculator.hpp
 * @brief OptaDOS-parity adaptive broadening DOS, Joint Density of States (JDOS), and
 *        Spectroscopic Limited Maximum Efficiency (SLME) photovoltaic calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

/**
 * @brief Settings for Yates et al. (2007) adaptive-broadening DOS.
 */
struct AdaptiveDosSettings {
  double energy_min_ev{-10.0};
  double energy_max_ev{10.0};
  double energy_step_ev{0.02};
  double adaptive_factor{0.4}; ///< Prefactor scaling |grad_k E| * dk.
  double sigma_min_ev{0.02};   ///< Lower clamp on per-state Gaussian width (eV).
  double sigma_max_ev{0.50};   ///< Upper clamp on per-state Gaussian width (eV).
  bool align_fermi{true};
};

/**
 * @brief Adaptive-broadened DOS result with integrated state count verification.
 */
struct AdaptiveDosResult {
  std::vector<double> energies_ev;
  std::vector<double> total_dos;
  double integrated_states{0.0}; ///< Trapezoidal integral of total_dos over energy grid.
  double mean_sigma_ev{0.0};     ///< Mean adaptive Gaussian width used (eV).
};

/**
 * @brief Settings for optical Joint Density of States (JDOS) calculation.
 */
struct JdosSettings {
  double energy_max_ev{10.0};
  double energy_step_ev{0.05};
  double sigma_ev{0.10};
};

/**
 * @brief Joint Density of States JDOS(hw) for direct interband optical transitions.
 */
struct JdosResult {
  std::vector<double> photon_energies_ev;
  std::vector<double> jdos;
};

/**
 * @brief Input specification for Yu & Zunger (2012) SLME calculation.
 */
struct SlmeInput {
  double band_gap_ev{1.1};        ///< Fundamental band gap E_g (eV).
  double direct_gap_ev{1.1};      ///< Direct-allowed band gap E_g^da (eV).
  double thickness_um{0.5};       ///< Absorber film thickness in micrometers.
  double temperature_k{300.0};    ///< Operating cell temperature in Kelvin.
};

/**
 * @brief Computed photovoltaic SLME metrics.
 */
struct SlmeResult {
  double efficiency_percent{0.0}; ///< Maximum power conversion efficiency (%).
  double j_sc_ma_cm2{0.0};        ///< Short-circuit current density (mA/cm^2).
  double v_oc_v{0.0};             ///< Open-circuit voltage (V).
  double fill_factor{0.0};        ///< Fill factor in [0, 1].
  double radiative_fraction{1.0}; ///< Fraction f_r = exp(-(E_g^da - E_g)/(k_B T)).
};

/**
 * @class OptaDosCalculator
 * @brief Stateless calculator for adaptive DOS, optical JDOS, and photovoltaic SLME.
 */
class OptaDosCalculator {
public:
  /**
   * @brief Computes adaptive-broadening electronic DOS from ElectronicBands.
   * @param[in] bands Parsed Kohn-Sham eigenvalues and k-point weights.
   * @param[in] settings Energy grid and adaptive broadening bounds.
   * @return AdaptiveDosResult on success, or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<AdaptiveDosResult, std::string>
  calculateAdaptiveDos(const results::ElectronicBands &bands,
                       const AdaptiveDosSettings &settings = {});

  /**
   * @brief Computes direct interband Joint Density of States JDOS(hw).
   * @param[in] bands Parsed Kohn-Sham eigenvalues and Fermi level.
   * @param[in] settings Photon energy grid and Gaussian broadening width.
   * @return JdosResult on success, or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<JdosResult, std::string>
  calculateJdos(const results::ElectronicBands &bands, const JdosSettings &settings = {});

  /**
   * @brief Computes photovoltaic SLME from photon energies (eV) and absorption alpha (cm^-1).
   * @param[in] energies_ev Photon energy grid in eV.
   * @param[in] absorption_cm1 Linear absorption coefficient alpha(E) in cm^-1.
   * @param[in] input Band gaps, film thickness, and operating temperature.
   * @return SlmeResult on success, or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<SlmeResult, std::string>
  calculateSlme(std::span<const double> energies_ev, std::span<const double> absorption_cm1,
                const SlmeInput &input = {});
};

} // namespace correlation::calculators::electronic
