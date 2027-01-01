/**
 * @file NmrSpectrumAnalyzer.hpp
 * @brief Soprano-parity solid-state NMR tensor analysis (Haeberlen & Herzfeld-Berger conventions,
 *        chemical shift referencing) and 1D MAS-NMR spectrum simulation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <array>
#include <expected>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

/**
 * @brief Analyzed solid-state NMR tensor invariants for a single atomic site.
 */
struct NmrSiteAnalysis {
  std::string species;
  int atom_index{0};
  double shielding_iso_ppm{0.0};
  double chemical_shift_iso_ppm{0.0}; ///< delta_iso = sigma_ref - sigma_iso.
  /// Principal eigenvalues of the symmetric shielding tensor (ascending: s11 <= s22 <= s33).
  std::array<double, 3> principal_values{0.0, 0.0, 0.0};
  double haeberlen_aniso_ppm{0.0};    ///< Reduced anisotropy delta = s_zz - s_iso.
  double haeberlen_asymmetry{0.0};    ///< Asymmetry eta = (s_yy - s_xx) / delta in [0, 1].
  double hb_span_ppm{0.0};            ///< Herzfeld-Berger span Omega = s33 - s11 >= 0.
  double hb_skew{0.0};                ///< Herzfeld-Berger skew kappa = 3*(s_iso - s22)/Omega.
};

/**
 * @brief Configuration for 1D MAS-NMR Lorentzian spectrum simulation.
 */
struct MasNmrSettings {
  std::string species_filter;      ///< Empty includes all species; otherwise matches element symbol.
  double reference_shielding_ppm{0.0}; ///< Reference sigma_ref (ppm); shift = sigma_ref - sigma_iso.
  double ppm_min{-200.0};
  double ppm_max{200.0};
  double ppm_step{0.5};
  double hwhm_ppm{2.0};            ///< Lorentzian half-width at half-maximum (ppm).
};

/**
 * @brief Simulated 1D MAS-NMR spectrum and per-site tensor diagnostics.
 */
struct MasNmrSpectrumResult {
  std::vector<double> shift_ppm;
  std::vector<double> intensity;
  std::vector<NmrSiteAnalysis> sites;
};

/**
 * @class NmrSpectrumAnalyzer
 * @brief Stateless Soprano-parity NMR tensor analyzer and 1D MAS spectrum simulator.
 */
class NmrSpectrumAnalyzer {
public:
  /**
   * @brief Computes Haeberlen and Herzfeld-Berger invariants for a single NmrAtomData site.
   * @param[in] site Parsed NMR site containing a shielding tensor or isotropic shielding.
   * @param[in] reference_shielding_ppm Reference shielding sigma_ref in ppm.
   * @return NmrSiteAnalysis on success, or an error string if shielding data is absent.
   */
  [[nodiscard]] static std::expected<NmrSiteAnalysis, std::string>
  analyzeSite(const results::NmrAtomData &site, double reference_shielding_ppm = 0.0);

  /**
   * @brief Simulates a 1D MAS-NMR Lorentzian spectrum from parsed CASTEP `.magres` NmrData.
   * @param[in] nmr Parsed solid-state NMR dataset.
   * @param[in] settings Species filter, chemical-shift reference, and ppm grid parameters.
   * @return MasNmrSpectrumResult on success, or an error string on invalid inputs.
   */
  [[nodiscard]] static std::expected<MasNmrSpectrumResult, std::string>
  simulateMasSpectrum(const results::NmrData &nmr, const MasNmrSettings &settings = {});
};

} // namespace correlation::calculators::electronic
