/**
 * @file MechanicalAndCatalysisAnalyzer.cpp
 * @brief Implementation of VRH elastic anisotropy, Born stability, and catalysis free energy.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/MechanicalAndCatalysisAnalyzer.hpp"
#include "math/Eigensolver.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <expected>
#include <string>

namespace correlation::analysis::thermo {

namespace {

[[nodiscard]] std::expected<std::array<std::array<double, 6>, 6>, std::string>
invert6x6(std::array<std::array<double, 6>, 6> mat) {
  std::array<std::array<double, 6>, 6> inv{};
  for (size_t idx = 0U; idx < 6U; ++idx) {
    inv.at(idx).at(idx) = 1.0;
  }

  for (size_t col = 0U; col < 6U; ++col) {
    size_t pivot = col;
    double best = std::abs(mat.at(col).at(col));
    for (size_t row = col + 1U; row < 6U; ++row) {
      if (const double cand = std::abs(mat.at(row).at(col)); cand > best) {
        best = cand;
        pivot = row;
      }
    }
    if (best < 1e-12) {
      return std::unexpected("Singular 6x6 stiffness tensor; cannot compute compliance S_ij.");
    }
    if (pivot != col) {
      std::swap(mat.at(col), mat.at(pivot));
      std::swap(inv.at(col), inv.at(pivot));
    }
    const double diag = mat.at(col).at(col);
    for (size_t k_idx = 0U; k_idx < 6U; ++k_idx) {
      mat.at(col).at(k_idx) /= diag;
      inv.at(col).at(k_idx) /= diag;
    }
    for (size_t row = 0U; row < 6U; ++row) {
      if (row == col) {
        continue;
      }
      const double factor = mat.at(row).at(col);
      for (size_t k_idx = 0U; k_idx < 6U; ++k_idx) {
        mat.at(row).at(k_idx) -= factor * mat.at(col).at(k_idx);
        inv.at(row).at(k_idx) -= factor * inv.at(col).at(k_idx);
      }
    }
  }
  return inv;
}

} // namespace

std::expected<ElasticPropertiesResult, std::string>
MechanicalAndCatalysisAnalyzer::analyzeElasticTensor(
    const std::array<std::array<double, 6>, 6> &stiffness_gpa) {
  std::array<std::array<double, 6>, 6> sym{};
  std::array<double, 36> flat{};
  for (size_t row = 0U; row < 6U; ++row) {
    for (size_t col = 0U; col < 6U; ++col) {
      const double val = 0.5 * (stiffness_gpa.at(row).at(col) + stiffness_gpa.at(col).at(row));
      if (!std::isfinite(val)) {
        return std::unexpected("MechanicalAndCatalysisAnalyzer: non-finite stiffness tensor entry.");
      }
      sym.at(row).at(col) = val;
      flat.at(row * 6U + col) = val;
    }
  }

  const auto eig = math::solveRealSymmetric(flat, 6U, false);
  ElasticPropertiesResult res{};
  res.min_eigenvalue_gpa = eig.eigenvalues.front();
  res.born_stable = (res.min_eigenvalue_gpa > 1e-9);

  // Voigt averages directly from C_ij
  const double c_diag = sym[0][0] + sym[1][1] + sym[2][2];
  const double c_off = sym[0][1] + sym[1][2] + sym[2][0];
  const double c_shear = sym[3][3] + sym[4][4] + sym[5][5];
  res.bulk_voigt_gpa = (c_diag + 2.0 * c_off) / 9.0;
  res.shear_voigt_gpa = (c_diag - c_off + 3.0 * c_shear) / 15.0;

  // Reuss averages from compliance tensor S = C^-1; only compute Hill/derived moduli if invertible
  if (const auto comp = invert6x6(sym); comp.has_value()) {
    const auto &s_mat = *comp;
    const double s_diag = s_mat[0][0] + s_mat[1][1] + s_mat[2][2];
    const double s_off = s_mat[0][1] + s_mat[1][2] + s_mat[2][0];
    const double s_shear = s_mat[3][3] + s_mat[4][4] + s_mat[5][5];
    const double denom_b = s_diag + 2.0 * s_off;
    const double denom_g = 4.0 * (s_diag - s_off) + 3.0 * s_shear;
    res.bulk_reuss_gpa = std::abs(denom_b) > 1e-12 ? (1.0 / denom_b) : 0.0;
    res.shear_reuss_gpa = std::abs(denom_g) > 1e-12 ? (15.0 / denom_g) : 0.0;

    res.bulk_hill_gpa = 0.5 * (res.bulk_voigt_gpa + res.bulk_reuss_gpa);
    res.shear_hill_gpa = 0.5 * (res.shear_voigt_gpa + res.shear_reuss_gpa);

    const double denom_e = 3.0 * res.bulk_hill_gpa + res.shear_hill_gpa;
    if (std::abs(denom_e) > 1e-12) {
      res.young_modulus_gpa = (9.0 * res.bulk_hill_gpa * res.shear_hill_gpa) / denom_e;
      res.poisson_ratio = (3.0 * res.bulk_hill_gpa - 2.0 * res.shear_hill_gpa) / (2.0 * denom_e);
    }
    if (std::abs(res.shear_hill_gpa) > 1e-12) {
      res.pugh_ratio = res.bulk_hill_gpa / res.shear_hill_gpa;
    }
    if (res.bulk_reuss_gpa > 1e-12 && res.shear_reuss_gpa > 1e-12) {
      res.universal_anisotropy =
          5.0 * (res.shear_voigt_gpa / res.shear_reuss_gpa) +
          (res.bulk_voigt_gpa / res.bulk_reuss_gpa) - 6.0;
    }
  }
  return res;
}

std::expected<CatalysisThermoResult, std::string>
MechanicalAndCatalysisAnalyzer::computeAdsorbateThermo(std::span<const double> frequencies_cm1,
                                                       double temperature_k,
                                                       double freq_cutoff_cm1) {
  if (!std::isfinite(temperature_k) || temperature_k <= 0.0) {
    return std::unexpected("MechanicalAndCatalysisAnalyzer: temperature_k must be finite and > 0.");
  }

  constexpr double CM1_TO_EV = 1.2398419843320026e-4;
  constexpr double KB_EV_K = 8.617333262e-5;
  const double kt_ev = KB_EV_K * temperature_k;
  const double effective_cutoff = std::isfinite(freq_cutoff_cm1) ? std::max(0.0, freq_cutoff_cm1) : 0.0;

  CatalysisThermoResult res{};
  res.temperature_k = temperature_k;

  for (const double freq : frequencies_cm1) {
    if (!std::isfinite(freq) || freq <= effective_cutoff) {
      continue;
    }
    const double hbar_w = freq * CM1_TO_EV;
    const double x_val = hbar_w / kt_ev;
    res.zpe_ev += 0.5 * hbar_w;
    if (x_val < 500.0) {
      const double expm1_x = std::expm1(x_val);
      res.thermal_enthalpy_ev += hbar_w / expm1_x;
      res.entropy_ts_ev += kt_ev * (x_val / expm1_x - std::log1p(-std::exp(-x_val)));
    }
    ++res.active_modes;
  }

  res.gibbs_correction_ev = res.zpe_ev + res.thermal_enthalpy_ev - res.entropy_ts_ev;
  return res;
}

} // namespace correlation::analysis::thermo
