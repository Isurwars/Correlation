/**
 * @file InfraredRamanCalculator.hpp
 * @brief Infrared (IR) intensity calculator from Born effective charges and phonon eigenvectors,
 *        plus Lorentzian/Gaussian broadened IR and Raman spectra.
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

namespace correlation::calculators::phonon {

/**
 * @brief Broadening options for IR / Raman vibrational spectra.
 */
struct VibrationalSpectrumOptions {
  double fwhm_cm1{10.0};    ///< Lorentzian full-width at half-maximum (cm^-1).
  double freq_min_cm1{0.0}; ///< Minimum frequency (cm^-1).
  double freq_max_cm1{2000.0};
  std::size_t num_points{1001U};
  bool enforce_acoustic_sum_rule{true}; ///< Subtract mean Born charge so sum_i Z*_i = 0.
};

/**
 * @brief Mode-resolved IR/Raman intensities and broadened vibrational spectra.
 */
struct VibrationalSpectrumResult {
  std::vector<double> mode_frequencies_cm1;
  std::vector<double> ir_intensities; ///< IR intensity per Gamma mode (e^2 / Da).
  std::vector<double>
      raman_activities; ///< Raman activity per Gamma mode (if present in PhononData).
  std::vector<double> frequencies_cm1; ///< Broadened spectrum frequency grid (cm^-1).
  std::vector<double> ir_spectrum;     ///< Lorentzian-broadened IR spectrum.
  std::vector<double> raman_spectrum;  ///< Lorentzian-broadened Raman spectrum.
};

/**
 * @class InfraredRamanCalculator
 * @brief Computes harmonic IR intensities from Born effective charges and Gamma phonon modes.
 */
class InfraredRamanCalculator {
public:
  /**
   * @brief Computes mode-resolved IR intensities and broadened IR/Raman spectra.
   * @param[in] phonons PhononData containing Gamma-point modes and eigenvectors.
   * @param[in] dielectric DielectricData containing per-atom Born effective charges Z*.
   * @param[in] atomic_masses_da Atomic masses in Daltons (size = num_atoms).
   * @param[in] options Broadening and frequency-grid options.
   */
  [[nodiscard]] static std::expected<VibrationalSpectrumResult, std::string>
  calculate(const results::PhononData &phonons, const results::DielectricData &dielectric,
            std::span<const double> atomic_masses_da,
            const VibrationalSpectrumOptions &options = {});
};

} // namespace correlation::calculators::phonon
