/**
 * @file PhononThermodynamics.cpp
 * @brief Implementation of harmonic Bose-Einstein phonon thermodynamics.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/PhononThermodynamics.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace correlation::calculators::phonon {

namespace {

// CODATA 2018 exact constants
constexpr double K_CM1_TO_EV = 1.2398419843320026e-4;
constexpr double K_BOLTZMANN_EV_PER_K = 8.617333262145179e-5;
constexpr double K_EV_PER_K_TO_J_PER_MOL_K = 96485.332123310018;

void accumulateModeAtTemp(double hw_ev, double weight, double temp_k, ThermoPoint &point) noexcept {
  point.free_energy_ev += 0.5 * weight * hw_ev;
  if (temp_k <= 1e-9) {
    return;
  }

  const double ratio = hw_ev / (K_BOLTZMANN_EV_PER_K * temp_k);
  if (ratio > 700.0) {
    // Exponentially negligible thermal excitation at ultra-low T.
    return;
  }
  const double exp_neg_x = std::exp(-ratio);
  const double one_minus_e = -std::expm1(-ratio);
  const double log_term =
      (ratio < std::numbers::ln2) ? std::log(one_minus_e) : std::log1p(-exp_neg_x);

  point.free_energy_ev += weight * K_BOLTZMANN_EV_PER_K * temp_k * log_term;
  point.entropy_ev_per_k +=
      weight * K_BOLTZMANN_EV_PER_K * ((ratio * exp_neg_x / one_minus_e) - log_term);
  point.heat_capacity_ev_per_k +=
      weight * K_BOLTZMANN_EV_PER_K * (ratio * ratio * exp_neg_x / (one_minus_e * one_minus_e));
}

} // namespace

std::expected<PhononThermoResult, std::string>
PhononThermodynamics::calculate(const results::PhononData &phonons,
                                const std::vector<double> &temperatures_k,
                                double freq_cutoff_cm1) {
  if (phonons.modes_by_qpoint.empty()) {
    return std::unexpected("PhononThermodynamics: PhononData contains no q-point modes.");
  }
  if (temperatures_k.empty()) {
    return std::unexpected("PhononThermodynamics: temperature list is empty.");
  }

  const size_t n_q = phonons.modes_by_qpoint.size();
  std::vector<double> weights(n_q, 1.0 / static_cast<double>(n_q));
  if (phonons.qpoint_weights.size() == n_q) {
    const double wsum =
        std::accumulate(phonons.qpoint_weights.begin(), phonons.qpoint_weights.end(), 0.0);
    if (wsum > 0.0) {
      for (size_t q_idx = 0; q_idx < n_q; ++q_idx) {
        weights[q_idx] = phonons.qpoint_weights[q_idx] / wsum;
      }
    }
  }

  PhononThermoResult result;
  result.points.resize(temperatures_k.size());
  for (size_t t_idx = 0; t_idx < temperatures_k.size(); ++t_idx) {
    if (temperatures_k[t_idx] < 0.0) {
      return std::unexpected("PhononThermodynamics: temperature must be >= 0 K.");
    }
    result.points[t_idx].temperature_k = temperatures_k[t_idx];
  }

  const double effective_cutoff = std::max(0.0, freq_cutoff_cm1);
  for (size_t q_idx = 0; q_idx < n_q; ++q_idx) {
    const double q_weight = weights[q_idx];
    for (const auto &mode : phonons.modes_by_qpoint[q_idx]) {
      if (!std::isfinite(mode.frequency_cm1) || mode.frequency_cm1 <= effective_cutoff) {
        ++result.skipped_modes;
        continue;
      }
      const double hw_ev = mode.frequency_cm1 * K_CM1_TO_EV;
      result.zero_point_energy_ev += 0.5 * q_weight * hw_ev;
      for (auto &point : result.points) {
        accumulateModeAtTemp(hw_ev, q_weight, point.temperature_k, point);
      }
    }
  }

  for (auto &point : result.points) {
    point.heat_capacity_j_per_mol_k = point.heat_capacity_ev_per_k * K_EV_PER_K_TO_J_PER_MOL_K;
  }

  return result;
}

} // namespace correlation::calculators::phonon
