/**
 * @file NeutronScatteringCalculator.cpp
 * @brief Implementation of Euphonic-parity powder-averaged one-phonon INS S(Q, w).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/NeutronScatteringCalculator.hpp"
#include "math/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <vector>

namespace correlation::calculators::phonon {

namespace {

[[nodiscard]] double modeIncoherentWeight(const results::PhononMode &mode,
                                          std::span<const double> masses_amu,
                                          std::span<const double> scattering_lengths_fm) noexcept {
  const size_t natoms = std::min(masses_amu.size(), scattering_lengths_fm.size());
  if (natoms == 0U) {
    return 0.0;
  }
  double total_weight = 0.0;
  const bool has_eigs = (mode.eigenvectors.size() == natoms);
  for (size_t idx = 0U; idx < natoms; ++idx) {
    const double mass = masses_amu[idx];
    if (mass <= 0.0) {
      continue;
    }
    const double sigma_coh = scattering_lengths_fm[idx] * scattering_lengths_fm[idx];
    double eig_sq = 1.0 / static_cast<double>(natoms);
    if (has_eigs) {
      eig_sq = std::norm(mode.eigenvectors[idx][0]) + std::norm(mode.eigenvectors[idx][1]) +
               std::norm(mode.eigenvectors[idx][2]);
    }
    total_weight += (sigma_coh / mass) * eig_sq;
  }
  return total_weight;
}

void accumulateInsMode(InsResult &res, double omega_mev, double mode_wt,
                       const InsSettings &settings) noexcept {
  const double inv_sqrt_2pi = 1.0 / (std::sqrt(2.0 * math::PI) * settings.sigma_mev);
  const double inv_2s2 = 0.5 / (settings.sigma_mev * settings.sigma_mev);
  const double cutoff = 5.0 * settings.sigma_mev;
  const size_t n_omega = res.omega_grid_mev.size();

  for (size_t q_bin = 0U; q_bin < res.q_grid_a1.size(); ++q_bin) {
    const double q_val = res.q_grid_a1[q_bin];
    const double q2_dw = q_val * q_val * std::exp(-q_val * q_val * settings.debye_waller_u2);
    const double amp = mode_wt * q2_dw * inv_sqrt_2pi;
    for (size_t w_bin = 0U; w_bin < n_omega; ++w_bin) {
      const double delta = res.omega_grid_mev[w_bin] - omega_mev;
      if (std::abs(delta) <= cutoff) {
        res.sqw_intensity[q_bin * n_omega + w_bin] += amp * std::exp(-delta * delta * inv_2s2);
      }
    }
  }
}

} // namespace

std::expected<InsResult, std::string> NeutronScatteringCalculator::calculatePowderIns(
    const results::PhononData &phonons, std::span<const double> masses_amu,
    std::span<const double> scattering_lengths_fm, const InsSettings &settings) {
  const bool valid_ranges =
      std::isfinite(settings.q_min_a1) && std::isfinite(settings.q_max_a1) &&
      settings.q_max_a1 >= settings.q_min_a1 && std::isfinite(settings.omega_min_mev) &&
      std::isfinite(settings.omega_max_mev) && settings.omega_max_mev >= settings.omega_min_mev &&
      std::isfinite(settings.sigma_mev) && settings.sigma_mev > 0.0 &&
      std::isfinite(settings.temperature_k) && settings.temperature_k > 0.0 &&
      std::isfinite(settings.debye_waller_u2) && settings.debye_waller_u2 >= 0.0;
  if (phonons.modes_by_qpoint.empty() || masses_amu.empty() ||
      masses_amu.size() != scattering_lengths_fm.size() || settings.num_q_bins == 0U ||
      settings.num_omega_bins == 0U || !valid_ranges) {
    return std::unexpected("NeutronScatteringCalculator: invalid phonon data or INS settings.");
  }

  constexpr double CM1_TO_MEV = 0.12398419843320026;
  constexpr double KB_MEV_K = 8.617333262e-2;
  const double kt_mev = KB_MEV_K * settings.temperature_k;

  InsResult res{};
  res.q_grid_a1.resize(settings.num_q_bins, 0.0);
  res.omega_grid_mev.resize(settings.num_omega_bins, 0.0);
  res.sqw_intensity.assign(settings.num_q_bins * settings.num_omega_bins, 0.0);

  const double q_step = settings.num_q_bins > 1U
                            ? (settings.q_max_a1 - settings.q_min_a1) /
                                  static_cast<double>(settings.num_q_bins - 1U)
                            : 0.0;
  for (size_t q_bin = 0U; q_bin < settings.num_q_bins; ++q_bin) {
    res.q_grid_a1[q_bin] = settings.q_min_a1 + static_cast<double>(q_bin) * q_step;
  }

  const double w_step = settings.num_omega_bins > 1U
                            ? (settings.omega_max_mev - settings.omega_min_mev) /
                                  static_cast<double>(settings.num_omega_bins - 1U)
                            : 0.0;
  for (size_t w_bin = 0U; w_bin < settings.num_omega_bins; ++w_bin) {
    res.omega_grid_mev[w_bin] = settings.omega_min_mev + static_cast<double>(w_bin) * w_step;
  }

  const double q_norm = 1.0 / static_cast<double>(phonons.modes_by_qpoint.size());
  for (size_t q_idx = 0U; q_idx < phonons.modes_by_qpoint.size(); ++q_idx) {
    const double q_wt =
        q_idx < phonons.qpoint_weights.size() ? phonons.qpoint_weights[q_idx] : q_norm;
    for (const auto &mode : phonons.modes_by_qpoint[q_idx]) {
      const double omega_mev = mode.frequency_cm1 * CM1_TO_MEV;
      if (omega_mev <= 0.5) {
        continue;
      }
      const double bose_n =
          (omega_mev / kt_mev < 500.0) ? (1.0 / std::expm1(omega_mev / kt_mev)) : 0.0;
      const double mode_wt =
          q_wt * modeIncoherentWeight(mode, masses_amu, scattering_lengths_fm) * (bose_n + 1.0) /
          omega_mev;
      accumulateInsMode(res, omega_mev, mode_wt, settings);
    }
  }
  return res;
}

} // namespace correlation::calculators::phonon
