/**
 * @file OpticalPropertiesCalculator.cpp
 * @brief Implementation of Kramers-Kronig optical dielectric properties calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/OpticalPropertiesCalculator.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace correlation::calculators::electronic {

namespace {

// hbar * c in eV * cm: 1.973269804e-5 eV*cm
constexpr double K_HBAR_C_EV_CM = 1.973269804e-5;

[[nodiscard]] bool validateEnergyGrid(std::span<const double> energies) noexcept {
  if (energies.size() < 2U) {
    return false;
  }
  for (std::size_t idx = 0U; idx < energies.size(); ++idx) {
    if (!std::isfinite(energies[idx]) || energies[idx] < 0.0) {
      return false;
    }
    if (idx > 0U && energies[idx] <= energies[idx - 1U]) {
      return false;
    }
  }
  return true;
}

} // namespace

std::expected<OpticalPropertiesResult, std::string>
OpticalPropertiesCalculator::fromDielectric(std::span<const double> energies_ev,
                                            std::span<const double> epsilon1,
                                            std::span<const double> epsilon2) {
  if (!validateEnergyGrid(energies_ev)) {
    return std::unexpected(
        "OpticalPropertiesCalculator: energies_ev must be strictly increasing and >= 0.");
  }
  if (epsilon1.size() != energies_ev.size() || epsilon2.size() != energies_ev.size()) {
    return std::unexpected("OpticalPropertiesCalculator: spectrum array sizes must match.");
  }
  for (std::size_t idx = 0U; idx < energies_ev.size(); ++idx) {
    if (!std::isfinite(epsilon1[idx]) || !std::isfinite(epsilon2[idx])) {
      return std::unexpected("OpticalPropertiesCalculator: dielectric inputs must be finite.");
    }
  }

  const std::size_t count = energies_ev.size();
  OpticalPropertiesResult out{};
  out.energies_ev.assign(energies_ev.begin(), energies_ev.end());
  out.epsilon1.assign(epsilon1.begin(), epsilon1.end());
  out.epsilon2.assign(epsilon2.begin(), epsilon2.end());
  out.refractive_index.resize(count, 0.0);
  out.extinction_k.resize(count, 0.0);
  out.absorption_cm1.resize(count, 0.0);
  out.reflectivity.resize(count, 0.0);
  out.eels_loss.resize(count, 0.0);

  double f_sum = 0.0;
  for (std::size_t idx = 0U; idx < count; ++idx) {
    const double eps1 = epsilon1[idx];
    const double eps2 = std::max(0.0, epsilon2[idx]);
    const double eps_abs = std::hypot(eps1, eps2);
    double ref_n = 0.0;
    double ext_k = 0.0;
    if (eps1 >= 0.0) {
      ref_n = std::sqrt(std::max(0.0, 0.5 * (eps_abs + eps1)));
      ext_k = (ref_n > 1e-15) ? (eps2 / (2.0 * ref_n)) : 0.0;
    } else {
      ext_k = std::sqrt(std::max(0.0, 0.5 * (eps_abs - eps1)));
      ref_n = (ext_k > 1e-15) ? (eps2 / (2.0 * ext_k)) : 0.0;
    }

    out.refractive_index[idx] = ref_n;
    out.extinction_k[idx] = ext_k;
    out.absorption_cm1[idx] = (2.0 * energies_ev[idx] * ext_k) / K_HBAR_C_EV_CM;

    const double r_num = (ref_n - 1.0) * (ref_n - 1.0) + ext_k * ext_k;
    const double r_den = (ref_n + 1.0) * (ref_n + 1.0) + ext_k * ext_k;
    out.reflectivity[idx] = r_den > 1e-18 ? (r_num / r_den) : 0.0;

    out.eels_loss[idx] = (eps_abs > 1e-18) ? ((eps2 / eps_abs) / eps_abs) : 0.0;

    if (idx > 0U) {
      const double step = energies_ev[idx] - energies_ev[idx - 1U];
      const double left = energies_ev[idx - 1U] * std::max(0.0, epsilon2[idx - 1U]);
      const double right = energies_ev[idx] * eps2;
      f_sum += 0.5 * (left + right) * step;
    }
  }
  out.static_dielectric_eps0 = epsilon1.front();
  out.f_sum_integral_ev2 = f_sum;
  return out;
}

std::expected<OpticalPropertiesResult, std::string>
OpticalPropertiesCalculator::fromImaginaryDielectric(std::span<const double> energies_ev,
                                                     std::span<const double> epsilon2,
                                                     double broadening_ev) {
  if (!validateEnergyGrid(energies_ev)) {
    return std::unexpected(
        "OpticalPropertiesCalculator: energies_ev must be strictly increasing and >= 0.");
  }
  if (epsilon2.size() != energies_ev.size()) {
    return std::unexpected("OpticalPropertiesCalculator: epsilon2 size must match energies_ev.");
  }
  if (!std::isfinite(broadening_ev) || broadening_ev <= 0.0) {
    return std::unexpected("OpticalPropertiesCalculator: broadening_ev must be > 0.");
  }
  for (const double val : epsilon2) {
    if (!std::isfinite(val)) {
      return std::unexpected("OpticalPropertiesCalculator: epsilon2 contains non-finite values.");
    }
  }

  const std::size_t count = energies_ev.size();
  std::vector<double> weights(count, 0.0);
  weights[0] = 0.5 * (energies_ev[1] - energies_ev[0]);
  weights[count - 1U] = 0.5 * (energies_ev[count - 1U] - energies_ev[count - 2U]);
  for (std::size_t idx = 1U; idx + 1U < count; ++idx) {
    weights[idx] = 0.5 * (energies_ev[idx + 1U] - energies_ev[idx - 1U]);
  }

  const double pref = 2.0 / std::numbers::pi;
  const double eta2 = broadening_ev * broadening_ev;
  std::vector<double> eps1(count, 1.0);
  for (std::size_t out_i = 0U; out_i < count; ++out_i) {
    const double omega2 = energies_ev[out_i] * energies_ev[out_i];
    double integral = 0.0;
    for (std::size_t in_j = 0U; in_j < count; ++in_j) {
      const double omega_p = energies_ev[in_j];
      const double wp2 = omega_p * omega_p;
      const double shifted = wp2 - omega2 + eta2;
      // Exact causal complex-shift KK kernel: Re[1 / (wp^2 - (w + i*eta)^2)]
      const double denom = shifted * shifted + 4.0 * omega2 * eta2;
      integral += weights[in_j] * omega_p * std::max(0.0, epsilon2[in_j]) * (shifted / denom);
    }
    eps1[out_i] = 1.0 + pref * integral;
  }
  return fromDielectric(energies_ev, eps1, epsilon2);
}

} // namespace correlation::calculators::electronic
