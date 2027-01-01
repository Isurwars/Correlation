/**
 * @file NmrSpectrumAnalyzer.cpp
 * @brief Implementation of Soprano-parity NMR tensor analysis and 1D MAS-NMR simulation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/NmrSpectrumAnalyzer.hpp"
#include "math/Constants.hpp"
#include "math/Eigensolver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace correlation::calculators::electronic {

std::expected<NmrSiteAnalysis, std::string>
NmrSpectrumAnalyzer::analyzeSite(const results::NmrAtomData &site, double reference_shielding_ppm) {
  NmrSiteAnalysis out{};
  out.species = site.species;
  out.atom_index = site.atom_index;

  if (site.shielding_tensor.has_value()) {
    const auto &raw = *site.shielding_tensor;
    std::array<double, 9> sym{};
    for (size_t row = 0U; row < 3U; ++row) {
      for (size_t col = 0U; col < 3U; ++col) {
        sym.at(row * 3U + col) = 0.5 * (raw.at(row).at(col) + raw.at(col).at(row));
      }
    }
    const auto eig = math::solveRealSymmetric(sym, 3U, false);
    const double s11 = eig.eigenvalues[0];
    const double s22 = eig.eigenvalues[1];
    const double s33 = eig.eigenvalues[2];
    const double iso = (s11 + s22 + s33) / 3.0;

    out.principal_values = {s11, s22, s33};
    out.shielding_iso_ppm = iso;
    out.chemical_shift_iso_ppm = reference_shielding_ppm - iso;

    // Haeberlen ordering: |s_zz - iso| >= |s_xx - iso| >= |s_yy - iso|
    std::array<double, 3> haeb = {s11, s22, s33};
    std::ranges::sort(haeb, [iso](double lhs, double rhs) {
      return std::abs(lhs - iso) < std::abs(rhs - iso);
    });
    const double s_yy = haeb[0];
    const double s_xx = haeb[1];
    const double s_zz = haeb[2];
    out.haeberlen_aniso_ppm = s_zz - iso;
    out.haeberlen_asymmetry =
        std::abs(out.haeberlen_aniso_ppm) > 1e-12
            ? std::clamp(std::abs((s_yy - s_xx) / out.haeberlen_aniso_ppm), 0.0, 1.0)
            : 0.0;

    // Herzfeld-Berger convention for shielding (s11 <= s22 <= s33):
    // Omega = s33 - s11, kappa = 3 * (iso - s22) / Omega
    out.hb_span_ppm = std::max(0.0, s33 - s11);
    out.hb_skew = out.hb_span_ppm > 1e-12
                      ? std::clamp(3.0 * (iso - s22) / out.hb_span_ppm, -1.0, 1.0)
                      : 0.0;
    return out;
  }

  if (site.shielding_iso.has_value()) {
    out.shielding_iso_ppm = *site.shielding_iso;
    out.chemical_shift_iso_ppm = reference_shielding_ppm - *site.shielding_iso;
    out.principal_values = {out.shielding_iso_ppm, out.shielding_iso_ppm, out.shielding_iso_ppm};
    return out;
  }

  return std::unexpected("NmrSpectrumAnalyzer: site has neither shielding tensor nor isotropic value.");
}

std::expected<MasNmrSpectrumResult, std::string>
NmrSpectrumAnalyzer::simulateMasSpectrum(const results::NmrData &nmr,
                                         const MasNmrSettings &settings) {
  if (nmr.atoms.empty() || settings.ppm_step <= 0.0 || settings.ppm_max <= settings.ppm_min ||
      settings.hwhm_ppm <= 0.0) {
    return std::unexpected("NmrSpectrumAnalyzer: invalid NmrData or spectrum grid settings.");
  }

  MasNmrSpectrumResult res{};
  for (const auto &site : nmr.atoms) {
    if (!settings.species_filter.empty() && site.species != settings.species_filter) {
      continue;
    }
    auto analyzed = analyzeSite(site, settings.reference_shielding_ppm);
    if (analyzed.has_value()) {
      res.sites.push_back(std::move(*analyzed));
    }
  }
  if (res.sites.empty()) {
    return std::unexpected("NmrSpectrumAnalyzer: no matching NMR sites found.");
  }

  const auto npts =
      static_cast<size_t>(std::floor((settings.ppm_max - settings.ppm_min) / settings.ppm_step)) +
      1U;
  res.shift_ppm.resize(npts, 0.0);
  res.intensity.assign(npts, 0.0);
  const double gamma = settings.hwhm_ppm;
  const double gamma2 = gamma * gamma;
  const double norm = gamma / math::PI;

  for (size_t idx = 0U; idx < npts; ++idx) {
    const double ppm = settings.ppm_min + static_cast<double>(idx) * settings.ppm_step;
    res.shift_ppm[idx] = ppm;
    double val = 0.0;
    for (const auto &site : res.sites) {
      const double diff = ppm - site.chemical_shift_iso_ppm;
      val += norm / (diff * diff + gamma2);
    }
    res.intensity[idx] = val;
  }
  return res;
}

} // namespace correlation::calculators::electronic
