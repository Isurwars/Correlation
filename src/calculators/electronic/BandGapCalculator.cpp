/**
 * @file BandGapCalculator.cpp
 * @brief Implementation of electronic band gap and VBM/CBM extremum analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/BandGapCalculator.hpp"

#include <algorithm>
#include <limits>

namespace correlation::calculators::electronic {

namespace {

[[nodiscard]] bool hasBandCrossingFermi(const results::ElectronicBands &bands, double fermi_ev,
                                        double tol) {
  for (int s = 0; s < bands.num_spins; ++s) {
    for (int b = 0; b < bands.num_bands; ++b) {
      double min_e = std::numeric_limits<double>::infinity();
      double max_e = -std::numeric_limits<double>::infinity();
      for (int k = 0; k < bands.num_kpoints; ++k) {
        const double e = bands.eigenvalue(s, k, b);
        min_e = std::min(min_e, e);
        max_e = std::max(max_e, e);
      }
      if (min_e < fermi_ev - tol && max_e > fermi_ev + tol) {
        return true;
      }
    }
  }
  return false;
}

void updateExtremaForPoint(const results::ElectronicBands &bands, int spin, int kpt,
                           double fermi_ev, double tol, BandGapResult &out,
                           double &min_direct_gap) {
  double local_vbm = -std::numeric_limits<double>::infinity();
  double local_cbm = std::numeric_limits<double>::infinity();

  for (int b = 0; b < bands.num_bands; ++b) {
    const double e = bands.eigenvalue(spin, kpt, b);
    if (e <= fermi_ev + tol) {
      local_vbm = std::max(local_vbm, e);
      if (!out.vbm.has_value() || e > out.vbm->energy_ev) {
        out.vbm = BandExtremum{e, spin, kpt, b, bands.kpoints[static_cast<size_t>(kpt)]};
      }
    } else {
      local_cbm = std::min(local_cbm, e);
      if (!out.cbm.has_value() || e < out.cbm->energy_ev) {
        out.cbm = BandExtremum{e, spin, kpt, b, bands.kpoints[static_cast<size_t>(kpt)]};
      }
    }
  }

  if (local_vbm > -std::numeric_limits<double>::infinity() &&
      local_cbm < std::numeric_limits<double>::infinity()) {
    const double dgap = std::max(0.0, local_cbm - local_vbm);
    if (dgap < min_direct_gap) {
      min_direct_gap = dgap;
      out.direct_gap_kpoint_index = kpt;
    }
  }
}

} // namespace

std::expected<BandGapResult, std::string>
BandGapCalculator::calculate(const results::ElectronicBands &bands, double fermi_tol_ev) {
  if (bands.num_kpoints <= 0 || bands.num_bands <= 0 || bands.num_spins <= 0) {
    return std::unexpected("BandGapCalculator: ElectronicBands has zero dimensions.");
  }
  const size_t expected = static_cast<size_t>(bands.num_spins) *
                          static_cast<size_t>(bands.num_kpoints) *
                          static_cast<size_t>(bands.num_bands);
  if (bands.eigenvalues_ev.size() < expected ||
      bands.kpoints.size() < static_cast<size_t>(bands.num_kpoints)) {
    return std::unexpected("BandGapCalculator: eigenvalue or k-point buffer size mismatch.");
  }

  BandGapResult out;
  out.fermi_energy_ev = bands.fermi_energy_ev;

  if (hasBandCrossingFermi(bands, bands.fermi_energy_ev, fermi_tol_ev)) {
    out.is_metal = true;
    out.band_gap_ev = 0.0;
    out.direct_gap_ev = 0.0;
    return out;
  }

  double min_direct_gap = std::numeric_limits<double>::infinity();
  for (int s = 0; s < bands.num_spins; ++s) {
    for (int k = 0; k < bands.num_kpoints; ++k) {
      updateExtremaForPoint(bands, s, k, bands.fermi_energy_ev, fermi_tol_ev, out, min_direct_gap);
    }
  }

  if (!out.vbm.has_value() || !out.cbm.has_value()) {
    out.is_metal = true;
    return out;
  }

  out.band_gap_ev = std::max(0.0, out.cbm->energy_ev - out.vbm->energy_ev);
  out.is_metal = (out.band_gap_ev <= fermi_tol_ev);
  if (!out.is_metal) {
    out.is_direct = (out.vbm->kpoint_index == out.cbm->kpoint_index);
    out.direct_gap_ev =
        (min_direct_gap < std::numeric_limits<double>::infinity()) ? min_direct_gap : out.band_gap_ev;
  }
  return out;
}

} // namespace correlation::calculators::electronic
