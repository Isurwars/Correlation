/**
 * @file NeutronScatteringCalculator.hpp
 * @brief Euphonic-parity powder-averaged Inelastic Neutron Scattering (INS) S(Q, w) calculator
 *        from harmonic phonon eigenmodes.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <cstddef>
#include <expected>
#include <span>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::calculators::phonon {

/**
 * @brief Settings for powder-averaged INS S(Q, w) computation.
 */
struct InsSettings {
  double q_min_a1{0.5};           ///< Minimum momentum transfer Q (A^-1).
  double q_max_a1{10.0};          ///< Maximum momentum transfer Q (A^-1).
  size_t num_q_bins{20U};
  double omega_min_mev{0.0};      ///< Minimum energy transfer (meV).
  double omega_max_mev{100.0};    ///< Maximum energy transfer (meV).
  size_t num_omega_bins{100U};
  double sigma_mev{2.0};          ///< Instrumental Gaussian energy resolution FWHM/2.355 (meV).
  double temperature_k{300.0};    ///< Sample temperature (K) for Bose-Einstein population factor.
  double debye_waller_u2{0.005};  ///< Isotropic mean-square displacement <u^2> (A^2).
};

/**
 * @brief 2D powder-averaged INS dynamic structure factor S(Q, w).
 */
struct InsResult {
  std::vector<double> q_grid_a1;
  std::vector<double> omega_grid_mev;
  /// Row-major intensity map: layout [iq * num_omega_bins + iw].
  std::vector<double> sqw_intensity;

  [[nodiscard]] double at(size_t q_bin, size_t w_bin) const {
    if (q_bin >= q_grid_a1.size() || w_bin >= omega_grid_mev.size()) {
      throw std::out_of_range("InsResult::at: (q_bin, w_bin) index out of range.");
    }
    return sqw_intensity.at(q_bin * omega_grid_mev.size() + w_bin);
  }
};

/**
 * @class NeutronScatteringCalculator
 * @brief Computes powder-averaged one-phonon INS S(Q, w) in the incoherent approximation.
 */
class NeutronScatteringCalculator {
public:
  /**
   * @brief Computes S(Q, w) from harmonic PhononData, per-atom masses (amu), and coherent/total
   *        neutron scattering lengths (fm).
   * @param[in] phonons Harmonic phonon frequencies and eigenvectors across q-points.
   * @param[in] masses_amu Atomic masses in amu (size = num_atoms).
   * @param[in] scattering_lengths_fm Neutron scattering lengths in fm (size = num_atoms).
   * @param[in] settings Q/omega grid, resolution, temperature, and Debye-Waller factor.
   * @return InsResult on success, or an error string on invalid inputs.
   */
  [[nodiscard]] static std::expected<InsResult, std::string>
  calculatePowderIns(const results::PhononData &phonons, std::span<const double> masses_amu,
                     std::span<const double> scattering_lengths_fm,
                     const InsSettings &settings = {});
};

} // namespace correlation::calculators::phonon
