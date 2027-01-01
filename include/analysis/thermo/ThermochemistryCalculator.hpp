/**
 * @file ThermochemistryCalculator.hpp
 * @brief Harmonic adsorbate and ideal-gas thermochemistry calculator (ZPE, H, S, G)
 *        with Grimme quasi-RRHO low-frequency entropy damping.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstdint>
#include <expected>
#include <span>
#include <string>

namespace correlation::analysis::thermo {

/**
 * @brief Statistical mechanics regime for thermochemistry evaluation.
 */
enum class ThermoRegime : std::uint8_t {
  HarmonicAdsorbate, ///< Surface adsorbate (all 3N modes treated harmonically, no trans/rot).
  IdealGas,          ///< Gas-phase molecule (translational + rotational + vibrational).
};

/**
 * @brief Input options for ThermochemistryCalculator.
 */
struct ThermochemistryOptions {
  ThermoRegime regime{ThermoRegime::HarmonicAdsorbate};
  double temperature_k{298.15};
  double pressure_bar{1.0};
  double molecular_mass_amu{0.0}; ///< Required (> 0) for IdealGas translational entropy.
  int symmetry_number{1};
  bool is_linear{false};
  double quasi_rrho_cutoff_cm1{100.0}; ///< Grimme damping cutoff (<= 0 disables damping).
};

/**
 * @brief Computed thermochemical potentials in eV and eV/K.
 */
struct ThermochemistryResult {
  double electronic_energy_ev{0.0};
  double zpe_ev{0.0};
  double thermal_enthalpy_ev{0.0};
  double entropy_ev_per_k{0.0};
  double t_delta_s_ev{0.0};
  double enthalpy_ev{0.0};
  double gibbs_free_energy_ev{0.0};
  int real_mode_count{0};
  int imaginary_mode_count{0};
};

/**
 * @brief Computes ZPE, enthalpy H(T), entropy S(T), and Gibbs free energy G(T) from frequencies.
 */
class ThermochemistryCalculator {
public:
  /**
   * @brief Evaluates thermochemical corrections from vibrational frequencies (cm^-1).
   * @param[in] electronic_energy_ev Raw DFT electronic energy in eV.
   * @param[in] freqs_cm1 Vibrational mode frequencies in cm^-1 (negative = imaginary).
   * @param[in] opts Regime, temperature, pressure, and quasi-RRHO options.
   * @return ThermochemistryResult or error message if parameters are invalid.
   */
  [[nodiscard]] static std::expected<ThermochemistryResult, std::string>
  compute(double electronic_energy_ev, std::span<const double> freqs_cm1,
          const ThermochemistryOptions &opts = {});
};

} // namespace correlation::analysis::thermo
