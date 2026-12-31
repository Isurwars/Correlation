/**
 * @file OpticalPropertiesCalculator.hpp
 * @brief Frequency-dependent optical dielectric calculator: Kramers-Kronig epsilon1(w),
 *        refractive index n(w), extinction k(w), absorption alpha(w), reflectivity R(w),
 *        and EELS loss function L(w).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

/**
 * @brief Frequency-dependent optical spectra derived from the complex dielectric function.
 */
struct OpticalPropertiesResult {
  std::vector<double> energies_ev;      ///< Photon energy grid (eV).
  std::vector<double> epsilon1;         ///< Real dielectric function Re[eps(w)].
  std::vector<double> epsilon2;         ///< Imaginary dielectric function Im[eps(w)].
  std::vector<double> refractive_index; ///< Refractive index n(w).
  std::vector<double> extinction_k;     ///< Extinction coefficient k(w).
  std::vector<double> absorption_cm1;   ///< Linear absorption coefficient alpha(w) (cm^-1).
  std::vector<double> reflectivity;     ///< Normal-incidence reflectivity R(w) in [0, 1].
  std::vector<double> eels_loss;        ///< Electron energy-loss function Im[-1/eps(w)].
  double static_dielectric_eps0{1.0};   ///< Static limit eps1(w -> 0).
  double f_sum_integral_ev2{0.0};       ///< Integral int_0^inf w * eps2(w) dw (eV^2).
};

/**
 * @class OpticalPropertiesCalculator
 * @brief Computes linear optical constants and Kramers-Kronig transforms from eps(w).
 */
class OpticalPropertiesCalculator {
public:
  /**
   * @brief Computes n, k, alpha, R, and EELS loss from paired (epsilon1, epsilon2) spectra.
   */
  [[nodiscard]] static std::expected<OpticalPropertiesResult, std::string>
  fromDielectric(std::span<const double> energies_ev, std::span<const double> epsilon1,
                 std::span<const double> epsilon2);

  /**
   * @brief Reconstructs epsilon1(w) from epsilon2(w) via Kramers-Kronig transform and computes
   *        all derived optical spectra.
   * @param[in] energies_ev Strictly increasing non-negative photon energy grid (eV).
   * @param[in] epsilon2 Imaginary dielectric function Im[eps(w)] >= 0.
   * @param[in] broadening_ev Regularization width eta (eV) for principal-value quadrature.
   */
  [[nodiscard]] static std::expected<OpticalPropertiesResult, std::string>
  fromImaginaryDielectric(std::span<const double> energies_ev, std::span<const double> epsilon2,
                          double broadening_ev = 0.01);
};

} // namespace correlation::calculators::electronic
