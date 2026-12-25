/**
 * @file PhononThermodynamics.hpp
 * @brief Harmonic phonon thermodynamics (ZPE, Helmholtz free energy F, entropy S, heat capacity Cv).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <expected>
#include <string>
#include <vector>

namespace correlation::calculators::phonon {

/**
 * @brief Harmonic thermodynamic properties at a single temperature T (in K).
 */
struct ThermoPoint {
  double temperature_k{0.0};
  /// Helmholtz free energy F(T) in eV per simulation cell.
  double free_energy_ev{0.0};
  /// Vibrational entropy S(T) in eV / K per simulation cell.
  double entropy_ev_per_k{0.0};
  /// Constant-volume heat capacity Cv(T) in eV / K per simulation cell.
  double heat_capacity_ev_per_k{0.0};
  /// Constant-volume heat capacity Cv(T) in J / (mol * K) per formula/cell unit.
  double heat_capacity_j_per_mol_k{0.0};
};

/**
 * @brief Full harmonic thermodynamic curve across a temperature grid.
 */
struct PhononThermoResult {
  /// Zero-point vibrational energy E_ZPE = 0.5 * sum(w_q * hbar * omega) in eV/cell.
  double zero_point_energy_ev{0.0};
  /// Number of skipped non-positive / acoustic-zero modes (frequency <= cutoff_cm1).
  int skipped_modes{0};
  std::vector<ThermoPoint> points;
};

/**
 * @brief Evaluates harmonic Bose-Einstein phonon thermodynamics from PhononData.
 */
class PhononThermodynamics {
public:
  /**
   * @brief Computes ZPE, F(T), S(T), and Cv(T) over a list of temperatures (in Kelvin).
   * @param[in] phonons Parsed phonon modes and q-point weights.
   * @param[in] temperatures_k Temperatures in K (must be >= 0).
   * @param[in] freq_cutoff_cm1 Minimum positive frequency in cm^-1 to include (default 1.0).
   * @return PhononThermoResult on success, or an error string if phonons are empty/invalid.
   */
  [[nodiscard]] static std::expected<PhononThermoResult, std::string>
  calculate(const results::PhononData &phonons, const std::vector<double> &temperatures_k,
            double freq_cutoff_cm1 = 1.0);
};

} // namespace correlation::calculators::phonon
