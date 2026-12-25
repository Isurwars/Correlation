/**
 * @file PhononSpectrumAnalyzer.hpp
 * @brief Broadened phonon DOS, IR absorption, and Raman scattering spectra from PhononData.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/electronic/DosAnalyzer.hpp"
#include "results/CalculationResult.hpp"

#include <expected>
#include <string>
#include <vector>

namespace correlation::calculators::phonon {

/**
 * @brief Parameters controlling vibrational spectrum grid and broadening (in cm^-1).
 */
struct PhononSpectrumSettings {
  double freq_min_cm1{0.0};
  double freq_max_cm1{1200.0};
  double freq_step_cm1{1.0};
  /// Gaussian sigma or Lorentzian HWHM in cm^-1.
  double sigma_cm1{10.0};
  electronic::BroadeningKind kernel{electronic::BroadeningKind::Lorentzian};
};

/**
 * @brief Broadened phonon DOS, IR absorption, and Raman intensity curves.
 */
struct PhononSpectrumResult {
  std::vector<double> frequencies_cm1;
  std::vector<double> phonon_dos;
  std::vector<double> ir_spectrum;
  std::vector<double> raman_spectrum;
};

/**
 * @brief Computes broadened phonon DOS, IR, and Raman spectra from harmonic PhononData.
 */
class PhononSpectrumAnalyzer {
public:
  /**
   * @brief Generates broadened vibrational spectra on a uniform wavenumber grid (cm^-1).
   */
  [[nodiscard]] static std::expected<PhononSpectrumResult, std::string>
  calculate(const results::PhononData &phonons, const PhononSpectrumSettings &settings = {});
};

} // namespace correlation::calculators::phonon
