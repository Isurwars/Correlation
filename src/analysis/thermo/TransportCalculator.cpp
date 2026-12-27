/**
 * @file TransportCalculator.cpp
 * @brief Implementation of Green-Kubo transport integration and Einstein ionic conductivity.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/TransportCalculator.hpp"

#include <algorithm>
#include <cmath>

namespace correlation::analysis::thermo {

namespace {

constexpr double ELEMENTARY_CHARGE_C = 1.602176634e-19;
constexpr double BOLTZMANN_J_K = 1.380649e-23;
constexpr double ANG2_PER_PS_TO_M2_PER_S = 1e-8;  // 1e-20 m^2 / 1e-12 s
constexpr double ANG3_TO_M3 = 1e-30;

[[nodiscard]] std::vector<double> computeUnbiasedAcf(std::span<const double> flux, size_t max_lag) {
  const size_t npts = flux.size();
  std::vector<double> acf(max_lag + 1U, 0.0);
  for (size_t lag = 0U; lag <= max_lag; ++lag) {
    const size_t pairs = npts - lag;
    double accum = 0.0;
    for (size_t idx = 0U; idx < pairs; ++idx) {
      accum += flux[idx] * flux[idx + lag];
    }
    acf[lag] = accum / static_cast<double>(pairs);
  }
  return acf;
}

[[nodiscard]] GreenKuboResult integrateAcf(std::vector<double> acf, double step_dt,
                                           double prefactor) {
  const size_t count = acf.size();
  GreenKuboResult result;
  result.lags.resize(count, 0.0);
  result.cumulative_integral.resize(count, 0.0);

  for (size_t idx = 0U; idx < count; ++idx) {
    result.lags[idx] = static_cast<double>(idx) * step_dt;
    if (idx > 0U) {
      const double trap = 0.5 * (acf[idx - 1U] + acf[idx]) * step_dt;
      result.cumulative_integral[idx] = result.cumulative_integral[idx - 1U] + prefactor * trap;
    }
  }

  const size_t tail_start = (count * 4U) / 5U;
  double tail_sum = 0.0;
  for (size_t idx = tail_start; idx < count; ++idx) {
    tail_sum += result.cumulative_integral[idx];
  }
  result.plateau_value = tail_sum / static_cast<double>(count - tail_start);
  result.acf = std::move(acf);
  return result;
}

[[nodiscard]] double fitLinearSlope(std::span<const double> x_vals,
                                    std::span<const double> y_vals) noexcept {
  const size_t total = x_vals.size();
  const size_t start = total / 2U;
  const size_t count = total - start;
  if (count < 2U) {
    return 0.0;
  }

  double sum_x = 0.0;
  double sum_y = 0.0;
  for (size_t idx = start; idx < total; ++idx) {
    sum_x += x_vals[idx];
    sum_y += y_vals[idx];
  }
  const auto count_d = static_cast<double>(count);
  const double mean_x = sum_x / count_d;
  const double mean_y = sum_y / count_d;

  double cov_xy = 0.0;
  double var_x = 0.0;
  for (size_t idx = start; idx < total; ++idx) {
    const double delta_x = x_vals[idx] - mean_x;
    cov_xy += delta_x * (y_vals[idx] - mean_y);
    var_x += delta_x * delta_x;
  }
  return (var_x > 1e-18) ? (cov_xy / var_x) : 0.0;
}

} // namespace

std::expected<GreenKuboResult, std::string>
TransportCalculator::greenKubo(std::span<const double> flux, double step_dt, double prefactor,
                               size_t max_lag) {
  if (flux.size() < 4U) {
    return std::unexpected("TransportCalculator::greenKubo: at least 4 samples required.");
  }
  if (step_dt <= 0.0) {
    return std::unexpected("TransportCalculator::greenKubo: step_dt must be > 0.");
  }

  const size_t eff_lag =
      (max_lag == 0U || max_lag >= flux.size()) ? (flux.size() / 2U) : max_lag;
  auto acf = computeUnbiasedAcf(flux, eff_lag);
  return integrateAcf(std::move(acf), step_dt, prefactor);
}

std::expected<GreenKuboResult, std::string>
TransportCalculator::greenKuboMultiComponent(const std::vector<std::vector<double>> &components,
                                             double step_dt, double prefactor, size_t max_lag) {
  if (components.empty()) {
    return std::unexpected("TransportCalculator::greenKuboMultiComponent: no components provided.");
  }
  const size_t npts = components.front().size();
  if (npts < 4U || step_dt <= 0.0) {
    return std::unexpected(
        "TransportCalculator::greenKuboMultiComponent: invalid length or step_dt.");
  }
  for (const auto &comp : components) {
    if (comp.size() != npts) {
      return std::unexpected(
          "TransportCalculator::greenKuboMultiComponent: component lengths mismatch.");
    }
  }

  const size_t eff_lag = (max_lag == 0U || max_lag >= npts) ? (npts / 2U) : max_lag;
  std::vector<double> mean_acf(eff_lag + 1U, 0.0);
  for (const auto &comp : components) {
    const auto acf = computeUnbiasedAcf(comp, eff_lag);
    for (size_t idx = 0U; idx <= eff_lag; ++idx) {
      mean_acf[idx] += acf[idx];
    }
  }
  const double inv_comp = 1.0 / static_cast<double>(components.size());
  for (double &val : mean_acf) {
    val *= inv_comp;
  }
  return integrateAcf(std::move(mean_acf), step_dt, prefactor);
}

std::expected<IonicConductivityResult, std::string> TransportCalculator::ionicConductivity(
    double volume_a3, double temperature_k, std::span<const double> times_ps,
    std::span<const double> tracer_msd_a2, std::span<const double> collective_charge_msd_e2a2,
    double sum_q2_e2) {
  if (volume_a3 <= 0.0 || temperature_k <= 0.0 || sum_q2_e2 <= 0.0) {
    return std::unexpected(
        "TransportCalculator::ionicConductivity: volume, temperature, and sum_q2 must be > 0.");
  }
  if (times_ps.size() < 4U || tracer_msd_a2.size() != times_ps.size() ||
      collective_charge_msd_e2a2.size() != times_ps.size()) {
    return std::unexpected(
        "TransportCalculator::ionicConductivity: time and MSD arrays must match and have >= 4 pts.");
  }

  const double tracer_slope_a2_ps = fitLinearSlope(times_ps, tracer_msd_a2);
  const double collective_slope_e2a2_ps = fitLinearSlope(times_ps, collective_charge_msd_e2a2);

  const double tracer_diff_m2_s = (tracer_slope_a2_ps / 6.0) * ANG2_PER_PS_TO_M2_PER_S;
  const double collective_diff_e2m2_s = (collective_slope_e2a2_ps / 6.0) * ANG2_PER_PS_TO_M2_PER_S;

  const double vol_m3 = volume_a3 * ANG3_TO_M3;
  const double prefactor = (ELEMENTARY_CHARGE_C * ELEMENTARY_CHARGE_C) /
                           (vol_m3 * BOLTZMANN_J_K * temperature_k);

  IonicConductivityResult result;
  result.tracer_diffusivity_m2_s = tracer_diff_m2_s;
  result.nernst_einstein_s_m = prefactor * sum_q2_e2 * tracer_diff_m2_s;
  result.collective_einstein_s_m = prefactor * collective_diff_e2m2_s;
  result.haven_ratio = (std::abs(result.collective_einstein_s_m) > 1e-18)
                           ? (result.nernst_einstein_s_m / result.collective_einstein_s_m)
                           : 0.0;
  return result;
}

} // namespace correlation::analysis::thermo
