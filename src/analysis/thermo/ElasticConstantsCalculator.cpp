/**
 * @file ElasticConstantsCalculator.cpp
 * @brief Implementation of 6x6 Voigt elastic stiffness fitting, VRH moduli, and Born stability.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ElasticConstantsCalculator.hpp"

#include <algorithm>
#include <cmath>
#include <optional>

namespace correlation::analysis::thermo {

namespace {

using Mat6 = std::array<std::array<double, 6>, 6>;

[[nodiscard]] std::optional<Mat6> invertMatrix6x6(Mat6 mat) noexcept {
  Mat6 inv{};
  for (size_t idx = 0U; idx < 6U; ++idx) {
    inv.at(idx).at(idx) = 1.0;
  }

  for (size_t col = 0U; col < 6U; ++col) {
    size_t pivot_row = col;
    double best_val = std::abs(mat.at(col).at(col));
    for (size_t row = col + 1U; row < 6U; ++row) {
      const double cand = std::abs(mat.at(row).at(col));
      if (cand > best_val) {
        best_val = cand;
        pivot_row = row;
      }
    }
    if (best_val < 1e-12) {
      return std::nullopt;
    }
    if (pivot_row != col) {
      std::swap(mat.at(col), mat.at(pivot_row));
      std::swap(inv.at(col), inv.at(pivot_row));
    }

    const double inv_piv = 1.0 / mat.at(col).at(col);
    for (size_t jdx = 0U; jdx < 6U; ++jdx) {
      mat.at(col).at(jdx) *= inv_piv;
      inv.at(col).at(jdx) *= inv_piv;
    }

    for (size_t row = 0U; row < 6U; ++row) {
      if (row == col) {
        continue;
      }
      const double factor = mat.at(row).at(col);
      for (size_t jdx = 0U; jdx < 6U; ++jdx) {
        mat.at(row).at(jdx) -= factor * mat.at(col).at(jdx);
        inv.at(row).at(jdx) -= factor * inv.at(col).at(jdx);
      }
    }
  }
  return inv;
}

[[nodiscard]] bool isPositiveDefiniteCholesky(const Mat6 &sym) noexcept {
  Mat6 lower{};
  for (size_t row = 0U; row < 6U; ++row) {
    for (size_t col = 0U; col <= row; ++col) {
      double sum = sym.at(row).at(col);
      for (size_t kdx = 0U; kdx < col; ++kdx) {
        sum -= lower.at(row).at(kdx) * lower.at(col).at(kdx);
      }
      if (row == col) {
        if (sum <= 1e-12) {
          return false;
        }
        lower.at(row).at(col) = std::sqrt(sum);
      } else {
        lower.at(row).at(col) = sum / lower.at(col).at(col);
      }
    }
  }
  return true;
}

} // namespace

std::expected<ElasticConstantsResult, std::string>
ElasticConstantsCalculator::analyzeStiffness(const Mat6 &stiffness_gpa) {
  Mat6 sym{};
  for (size_t row = 0U; row < 6U; ++row) {
    for (size_t col = 0U; col < 6U; ++col) {
      sym.at(row).at(col) = 0.5 * (stiffness_gpa.at(row).at(col) + stiffness_gpa.at(col).at(row));
    }
  }

  const auto inv_opt = invertMatrix6x6(sym);
  if (!inv_opt.has_value()) {
    return std::unexpected("ElasticConstantsCalculator: stiffness matrix is singular.");
  }
  const Mat6 &comp = inv_opt.value();

  ElasticConstantsResult result;
  result.stiffness_gpa = sym;
  result.compliance_inv_gpa = comp;
  result.born_stable = isPositiveDefiniteCholesky(sym);

  const double c_diag = sym[0][0] + sym[1][1] + sym[2][2];
  const double c_off = sym[0][1] + sym[1][2] + sym[2][0];
  const double c_shear = sym[3][3] + sym[4][4] + sym[5][5];

  result.bulk_voigt_gpa = (c_diag + 2.0 * c_off) / 9.0;
  result.shear_voigt_gpa = (c_diag - c_off + 3.0 * c_shear) / 15.0;

  const double s_diag = comp[0][0] + comp[1][1] + comp[2][2];
  const double s_off = comp[0][1] + comp[1][2] + comp[2][0];
  const double s_shear = comp[3][3] + comp[4][4] + comp[5][5];

  const double reuss_k_denom = s_diag + 2.0 * s_off;
  const double reuss_g_denom = 4.0 * s_diag - 4.0 * s_off + 3.0 * s_shear;
  result.bulk_reuss_gpa = (std::abs(reuss_k_denom) > 1e-15) ? (1.0 / reuss_k_denom) : 0.0;
  result.shear_reuss_gpa = (std::abs(reuss_g_denom) > 1e-15) ? (15.0 / reuss_g_denom) : 0.0;

  result.bulk_hill_gpa = 0.5 * (result.bulk_voigt_gpa + result.bulk_reuss_gpa);
  result.shear_hill_gpa = 0.5 * (result.shear_voigt_gpa + result.shear_reuss_gpa);

  const double denom_eg = 3.0 * result.bulk_hill_gpa + result.shear_hill_gpa;
  if (std::abs(denom_eg) > 1e-15) {
    result.young_hill_gpa = (9.0 * result.bulk_hill_gpa * result.shear_hill_gpa) / denom_eg;
    result.poisson_ratio = (3.0 * result.bulk_hill_gpa - 2.0 * result.shear_hill_gpa) /
                           (2.0 * denom_eg);
  }
  return result;
}

std::expected<ElasticConstantsResult, std::string>
ElasticConstantsCalculator::fitFromStressStrain(std::span<const StressStrainSample> samples) {
  if (samples.size() < 6U) {
    return std::unexpected(
        "ElasticConstantsCalculator: at least 6 strain-stress samples are required.");
  }

  // Normal equations: (E^T E) * C^T = E^T S
  Mat6 ete{};
  Mat6 ets{};
  for (const auto &sample : samples) {
    for (size_t row = 0U; row < 6U; ++row) {
      const double eps_r = sample.strain_voigt.at(row);
      for (size_t col = 0U; col < 6U; ++col) {
        ete.at(row).at(col) += eps_r * sample.strain_voigt.at(col);
        ets.at(row).at(col) += eps_r * sample.stress_voigt_gpa.at(col);
      }
    }
  }

  const auto inv_ete = invertMatrix6x6(ete);
  if (!inv_ete.has_value()) {
    return std::unexpected(
        "ElasticConstantsCalculator: strain samples are linearly dependent (singular E^T E).");
  }

  // C^T = (E^T E)^-1 * (E^T S) => C[i][j] = (C^T)[j][i].
  Mat6 stiffness{};
  for (size_t row = 0U; row < 6U; ++row) {
    for (size_t col = 0U; col < 6U; ++col) {
      double val = 0.0;
      for (size_t kdx = 0U; kdx < 6U; ++kdx) {
        val += inv_ete->at(col).at(kdx) * ets.at(kdx).at(row);
      }
      stiffness.at(row).at(col) = val;
    }
  }

  return analyzeStiffness(stiffness);
}

} // namespace correlation::analysis::thermo
