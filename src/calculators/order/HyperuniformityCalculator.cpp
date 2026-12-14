/**
 * @file HyperuniformityCalculator.cpp
 * @brief Implementation of the hyperuniformity (local number variance) calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/HyperuniformityCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/spatial/DistanceCalculator.hpp"
#include "math/Constants.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/Precision.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tbb/enumerable_thread_specific.h>
#include <vector>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED =
    CalculatorFactory::registerTypeSafe<HyperuniformityCalculator>("HyperuniformityCalculator");

struct alignas(64) PairMomentAccum {
  std::vector<double> sum_c0;
  std::vector<double> sum_r1;
  std::vector<double> sum_r3;
};

[[nodiscard]] std::map<std::string, correlation::analysis::Histogram>
buildExactPairHyperuniformityHistograms(
    std::span<const real_t> radii, double volume, size_t num_atoms,
    const tbb::enumerable_thread_specific<PairMomentAccum> &ets) {
  const size_t num_bins = radii.size();
  std::vector<double> total_c0(num_bins, 0.0);
  std::vector<double> total_r1(num_bins, 0.0);
  std::vector<double> total_r3(num_bins, 0.0);

  for (const auto &local : ets) {
    for (size_t k = 0; k < num_bins; ++k) {
      total_c0[k] += local.sum_c0[k];
      total_r1[k] += local.sum_r1[k];
      total_r3[k] += local.sum_r3[k];
    }
  }

  correlation::analysis::Histogram sigma2_hist;
  sigma2_hist.bins.assign(radii.begin(), radii.end());
  sigma2_hist.x_label = "R";
  sigma2_hist.title = "σ²_N(R) — Local Number Variance";
  sigma2_hist.y_label = "σ²_N(R)";
  sigma2_hist.x_unit = "Å";
  sigma2_hist.y_unit = "";
  sigma2_hist.description = "Local Number Variance (Exact Torquato-Stillinger Pair Estimator)";
  sigma2_hist.file_suffix = "_sigma2_N";

  auto &sigma2_total = sigma2_hist.partials["Total"];
  sigma2_total.resize(num_bins);

  correlation::analysis::Histogram chi_hist;
  chi_hist.bins.assign(radii.begin(), radii.end());
  chi_hist.x_label = "R";
  chi_hist.title = "χ_H(R) — Hyperuniformity Index";
  chi_hist.y_label = "χ_H(R)";
  chi_hist.x_unit = "Å";
  chi_hist.y_unit = "";
  chi_hist.description = "Hyperuniformity Index";
  chi_hist.file_suffix = "_chi_H";

  auto &chi_total = chi_hist.partials["Total"];
  chi_total.resize(num_bins);

  const double rho = static_cast<double>(num_atoms) / volume;
  const double two_over_vol = 2.0 / volume;
  constexpr double PI_D = correlation::math::PI;
  constexpr double FOUR_THIRDS_PI = (4.0 / 3.0) * PI_D;
  constexpr double PI_OVER_12 = PI_D / 12.0;

  double pref_c0 = 0.0;
  double pref_r1 = 0.0;
  double pref_r3 = 0.0;
  for (size_t k = 0; k < num_bins; ++k) {
    pref_c0 += total_c0[k];
    pref_r1 += total_r1[k];
    pref_r3 += total_r3[k];

    const auto radius = static_cast<double>(radii[k]);
    const double r_sq = radius * radius;
    const double r_cu = r_sq * radius;
    const double v1_r = FOUR_THIRDS_PI * r_cu;
    const double mean_n = rho * v1_r;

    // Exact Torquato-Stillinger variance:
    // sigma_N^2(R) = <N> + (2/V) * sum_{r < 2R} v2_int(r; R) - <N>^2
    // where v2_int(r; R) = (4/3)*pi*R^3 - pi*R^2*r + (pi/12)*r^3
    const double pair_contrib =
        two_over_vol * (v1_r * pref_c0 - (PI_D * r_sq) * pref_r1 + PI_OVER_12 * pref_r3);
    const double raw_var = mean_n + pair_contrib - (mean_n * mean_n);
    const auto variance =
        (raw_var > 1e-12) ? static_cast<real_t>(raw_var) : static_cast<real_t>(0.0);

    sigma2_total[k] = variance;
    chi_total[k] = (mean_n > 0.0) ? static_cast<real_t>(static_cast<double>(variance) / mean_n)
                                  : static_cast<real_t>(0.0);
  }

  std::map<std::string, correlation::analysis::Histogram> results;
  results["sigma2_N"] = std::move(sigma2_hist);
  results["chi_H"] = std::move(chi_hist);
  return results;
}
} // namespace

void HyperuniformityCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {
  auto results = calculate(dists.cell(), {
                                             .num_samples = settings.hyperuniformity_samples,
                                             .r_bin_width = settings.r_bin_width,
                                         });
  for (auto &[name, histogram] : results) {
    dists.addHistogram(name, std::move(histogram));
  }
}

std::map<std::string, correlation::analysis::Histogram>
HyperuniformityCalculator::calculate(const correlation::core::Cell &cell,
                                     const HyperuniformityParams &params) {
  const auto num_samples = params.num_samples;
  const auto r_bin_width = params.r_bin_width;

  if (r_bin_width <= 0) {
    throw std::invalid_argument("Bin width must be positive, got: " + std::to_string(r_bin_width));
  }
  if (num_samples == 0) {
    throw std::invalid_argument("Number of samples must be positive.");
  }

  const auto widths = cell.perpendicularWidths();
  const real_t l_min = std::min({widths[0], widths[1], widths[2]});
  const double volume = std::abs(static_cast<double>(cell.volume()));
  if (l_min <= static_cast<real_t>(0.0) || volume <= 1e-12) {
    return {};
  }
  // Cap at L_min / 4 (v_1/V <= pi/48 ~ 6.5%) to avoid finite-size fixed-N variance suppression.
  const auto r_max = (l_min / static_cast<real_t>(4.0));
  constexpr auto R_MIN = static_cast<real_t>(2.0); // Minimum window radius in Angstroms

  if (r_max <= R_MIN) {
    return {}; // Box too small for meaningful hyperuniformity analysis
  }

  const auto num_bins = static_cast<size_t>(std::floor((r_max - R_MIN) / r_bin_width));
  if (num_bins == 0) {
    return {};
  }

  const auto &atoms = cell.atoms();
  if (atoms.empty()) {
    return {};
  }

  std::vector<real_t> radii(num_bins);
  for (size_t k = 0; k < num_bins; ++k) {
    radii[k] = (R_MIN + static_cast<real_t>(k + 1) * r_bin_width);
  }

  const real_t max_radius = radii.back();
  const real_t pair_cutoff = static_cast<real_t>(2.0) * max_radius;
  const auto r_min_d = static_cast<double>(R_MIN);
  const double inv_dr_d = 1.0 / static_cast<double>(r_bin_width);

  tbb::enumerable_thread_specific<PairMomentAccum> ets([num_bins] {
    return PairMomentAccum{
        .sum_c0 = std::vector<double>(num_bins, 0.0),
        .sum_r1 = std::vector<double>(num_bins, 0.0),
        .sum_r3 = std::vector<double>(num_bins, 0.0),
    };
  });

  // Exact Torquato-Stillinger O(N_pairs + N_R) prefix-sum pair accumulation via cell list.
  DistanceCalculator::forEachPairWithin(cell, pair_cutoff, false,
                                        [&](size_t /*atom_a*/, size_t /*atom_b*/, real_t d_sq,
                                            const math::Vector3<real_t> & /*r_ij*/) {
                                          if (d_sq <= static_cast<real_t>(0.0)) {
                                            return;
                                          }
                                          const double dist = std::sqrt(static_cast<double>(d_sq));
                                          const double half_r = 0.5 * dist;
                                          if (half_r >= static_cast<double>(max_radius)) {
                                            return;
                                          }
                                          size_t bin_idx = 0U;
                                          if (half_r > r_min_d) {
                                            bin_idx = static_cast<size_t>(
                                                std::floor((half_r - r_min_d) * inv_dr_d));
                                          }
                                          if (bin_idx < num_bins) {
                                            auto &local = ets.local();
                                            local.sum_c0[bin_idx] += 1.0;
                                            local.sum_r1[bin_idx] += dist;
                                            local.sum_r3[bin_idx] += dist * dist * dist;
                                          }
                                        });

  return buildExactPairHyperuniformityHistograms(radii, volume, atoms.size(), ets);
}

namespace {

[[nodiscard]] double fitLogLogSlope(std::span<const double> x_vals,
                                    std::span<const double> y_vals) noexcept {
  const size_t count = std::min(x_vals.size(), y_vals.size());
  if (count < 2U) {
    return 0.0;
  }

  double sum_x = 0.0;
  double sum_y = 0.0;
  for (size_t i = 0; i < count; ++i) {
    sum_x += x_vals[i];
    sum_y += y_vals[i];
  }
  const double mean_x = sum_x / static_cast<double>(count);
  const double mean_y = sum_y / static_cast<double>(count);

  double cov_xy = 0.0;
  double var_x = 0.0;
  for (size_t i = 0; i < count; ++i) {
    const double delta_x = x_vals[i] - mean_x;
    cov_xy += delta_x * (y_vals[i] - mean_y);
    var_x += delta_x * delta_x;
  }
  return (var_x > 1e-18) ? (cov_xy / var_x) : 0.0;
}

[[nodiscard]] double extrapolateZeroIntercept(std::span<const double> x_vals,
                                              std::span<const double> y_vals) noexcept {
  const size_t count = std::min(x_vals.size(), y_vals.size());
  if (count == 0U) {
    return 0.0;
  }
  if (count == 1U) {
    return std::max(0.0, y_vals[0]);
  }

  double sum_x = 0.0;
  double sum_y = 0.0;
  for (size_t i = 0; i < count; ++i) {
    sum_x += x_vals[i];
    sum_y += y_vals[i];
  }
  const double mean_x = sum_x / static_cast<double>(count);
  const double mean_y = sum_y / static_cast<double>(count);

  double cov_xy = 0.0;
  double var_x = 0.0;
  for (size_t i = 0; i < count; ++i) {
    const double delta_x = x_vals[i] - mean_x;
    cov_xy += delta_x * (y_vals[i] - mean_y);
    var_x += delta_x * delta_x;
  }
  const double slope = (var_x > 1e-18) ? (cov_xy / var_x) : 0.0;
  const double intercept = mean_y - slope * mean_x;
  return std::max(0.0, intercept);
}

} // namespace

correlation::analysis::HyperuniformityDiagnostics
HyperuniformityCalculator::computeRealSpaceDiagnostics(std::span<const real_t> radii,
                                                       std::span<const real_t> sigma2_n,
                                                       std::span<const real_t> chi_h) noexcept {
  correlation::analysis::HyperuniformityDiagnostics diag{};
  const size_t bin_count = std::min(radii.size(), sigma2_n.size());
  if (bin_count < 3U) {
    return diag;
  }

  // Skip the smallest 30% of radii when enough bins exist to avoid short-range discreteness noise.
  const size_t fit_start = (bin_count >= 6U) ? (bin_count * 3U / 10U) : 0U;
  std::vector<double> log_r;
  std::vector<double> log_var;
  log_r.reserve(bin_count - fit_start);
  log_var.reserve(bin_count - fit_start);

  for (size_t i = fit_start; i < bin_count; ++i) {
    const auto r_val = static_cast<double>(radii[i]);
    const auto v_val = static_cast<double>(sigma2_n[i]);
    if (r_val > 0.0 && v_val > 1e-12) {
      log_r.push_back(std::log(r_val));
      log_var.push_back(std::log(v_val));
    }
  }

  if (log_r.size() >= 3U) {
    diag.variance_exponent_beta = static_cast<real_t>(fitLogLogSlope(log_r, log_var));
    diag.has_real_space = true;
  }

  const size_t chi_n = std::min(radii.size(), chi_h.size());
  if (chi_n > 0U) {
    const size_t tail_start = (chi_n >= 4U) ? (chi_n * 3U / 4U) : 0U;
    double chi_sum = 0.0;
    size_t chi_count = 0U;
    for (size_t i = tail_start; i < chi_n; ++i) {
      const auto c_val = static_cast<double>(chi_h[i]);
      if (std::isfinite(c_val) && c_val >= 0.0) {
        chi_sum += c_val;
        ++chi_count;
      }
    }
    if (chi_count > 0U) {
      diag.asymptotic_chi_h = static_cast<real_t>(chi_sum / static_cast<double>(chi_count));
      diag.has_real_space = true;
    }
  }

  return diag;
}

correlation::analysis::HyperuniformityDiagnostics
HyperuniformityCalculator::computeReciprocalDiagnostics(std::span<const real_t> q_bins,
                                                        std::span<const real_t> sq_total) noexcept {
  correlation::analysis::HyperuniformityDiagnostics diag{};
  const size_t bin_count = std::min(q_bins.size(), sq_total.size());
  if (bin_count < 4U) {
    return diag;
  }

  // Locate primary diffraction peak S(q_peak) for positive q.
  double s_peak = 0.0;
  double q_peak = 0.0;
  size_t peak_idx = 0U;
  for (size_t i = 0; i < bin_count; ++i) {
    const auto q_val = static_cast<double>(q_bins[i]);
    const auto s_val = static_cast<double>(sq_total[i]);
    if (q_val > 0.0 && std::isfinite(s_val) && s_val > s_peak) {
      s_peak = s_val;
      q_peak = q_val;
      peak_idx = i;
    }
  }
  if (s_peak <= 1e-12 || peak_idx == 0U) {
    return diag;
  }

  // Gather non-negative low-q points below 0.5 * q_peak (with fallback to lowest pre-peak points).
  const double q_cutoff = 0.5 * q_peak;
  std::vector<double> low_q_sq;
  std::vector<double> low_s;
  std::vector<double> log_q;
  std::vector<double> log_s;
  for (size_t i = 0; i < peak_idx; ++i) {
    const auto q_val = static_cast<double>(q_bins[i]);
    const auto s_val = static_cast<double>(sq_total[i]);
    if (q_val <= 0.0 || !std::isfinite(s_val) || s_val < 0.0) {
      continue;
    }
    if (q_val <= q_cutoff || low_q_sq.size() < 4U) {
      low_q_sq.push_back(q_val * q_val);
      low_s.push_back(s_val);
      if (s_val > 0.0) {
        log_q.push_back(std::log(q_val));
        log_s.push_back(std::log(s_val));
      }
    }
  }

  if (low_q_sq.empty()) {
    return diag;
  }

  // Isotropic Ornstein-Zernike low-q expansion: S(q) = S(0+) + c_2 * q^2 + ...
  const size_t extrap_n = std::min<size_t>(low_q_sq.size(), 5U);
  const double s_zero = extrapolateZeroIntercept(std::span<const double>(low_q_sq).first(extrap_n),
                                                 std::span<const double>(low_s).first(extrap_n));
  diag.torquato_h_index = static_cast<real_t>(s_zero / s_peak);
  if (log_q.size() >= 3U) {
    diag.low_q_exponent_alpha = static_cast<real_t>(fitLogLogSlope(log_q, log_s));
  }
  diag.has_reciprocal_space = true;
  return diag;
}

HyperuniformityVerdict HyperuniformityCalculator::classifyHyperuniformity(
    const correlation::analysis::HyperuniformityDiagnostics &diag) noexcept {
  if (!diag.has_real_space && !diag.has_reciprocal_space) {
    return {.label = "", .severity_level = -1};
  }

  const bool strong_h =
      diag.has_reciprocal_space && diag.torquato_h_index <= static_cast<real_t>(1e-4);
  if (strong_h) {
    return {.label = "Strongly Hyperuniform", .severity_level = 1};
  }

  const bool eff_hu_h =
      diag.has_reciprocal_space && diag.torquato_h_index <= static_cast<real_t>(1e-3);
  const bool eff_hu_beta = diag.has_real_space &&
                           diag.variance_exponent_beta > static_cast<real_t>(0.0) &&
                           diag.variance_exponent_beta <= static_cast<real_t>(2.35);
  if (eff_hu_h || eff_hu_beta) {
    return {.label = "Effectively Hyperuniform", .severity_level = 1};
  }

  const bool near_hu_h =
      diag.has_reciprocal_space && diag.torquato_h_index <= static_cast<real_t>(1e-2);
  const bool near_hu_beta = diag.has_real_space &&
                            diag.variance_exponent_beta > static_cast<real_t>(0.0) &&
                            diag.variance_exponent_beta <= static_cast<real_t>(2.70);
  if (near_hu_h || near_hu_beta) {
    return {.label = "Near-Hyperuniform", .severity_level = 2};
  }

  return {.label = "Non-Hyperuniform Liquid", .severity_level = 0};
}

} // namespace correlation::calculators
