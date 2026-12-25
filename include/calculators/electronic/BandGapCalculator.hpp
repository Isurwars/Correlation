/**
 * @file BandGapCalculator.hpp
 * @brief Direct/indirect electronic band gap, VBM/CBM extrema, and metal classification.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <array>
#include <expected>
#include <optional>
#include <string>

namespace correlation::calculators::electronic {

/**
 * @brief Location and energy of a valence band maximum (VBM) or conduction band minimum (CBM).
 */
struct BandExtremum {
  double energy_ev{0.0};
  int spin{0};
  int kpoint_index{0};
  int band_index{0};
  std::array<double, 3> kpoint_coords{};
};

/**
 * @brief Electronic band gap analysis result.
 */
struct BandGapResult {
  bool is_metal{false};
  bool is_direct{false};
  /// Fundamental (indirect or direct) band gap in eV (0.0 for metals).
  double band_gap_ev{0.0};
  /// Minimum vertical (direct) band gap at any single k-point in eV (0.0 for metals).
  double direct_gap_ev{0.0};
  double fermi_energy_ev{0.0};
  std::optional<BandExtremum> vbm;
  std::optional<BandExtremum> cbm;
  int direct_gap_kpoint_index{-1};
};

/**
 * @brief Computes direct/indirect band gaps and VBM/CBM extrema from ElectronicBands.
 */
class BandGapCalculator {
public:
  /**
   * @brief Analyzes electronic bands to determine metallicity, VBM, CBM, and band gaps.
   * @param[in] bands Parsed Kohn-Sham eigenvalues and Fermi energy.
   * @param[in] fermi_tol_ev Tolerance around Fermi energy in eV for crossing detection.
   * @return BandGapResult on success, or an error string if bands are empty/malformed.
   */
  [[nodiscard]] static std::expected<BandGapResult, std::string>
  calculate(const results::ElectronicBands &bands, double fermi_tol_ev = 1e-4);
};

} // namespace correlation::calculators::electronic
