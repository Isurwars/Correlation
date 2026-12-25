/**
 * @file PhononThermodynamics.cpp
 * @brief Implementation of harmonic Bose-Einstein phonon thermodynamics.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/PhononThermodynamics.hpp"

#include <cmath>
#include <numeric>

namespace correlation::calculators::phonon {

namespace {

// CODATA 2018 exact constants
constexpr double kCm1ToEv = 1.2398419843320026e-4;
constexpr double kBoltzmannEvPerK = 8.617333262145179e-5;
constexpr double kEvPerKToJPerMolK = 96485.332123310018;

void accumulateModeAtTemp(double hw_ev, double weight, double temp_k, ThermoPoint &pt) noexcept {
  pt.free_energy_ev += 0.5 * weight * hw_ev;
  if (temp_k <= 1e-9) {
    return;
  }

  const double x = hw_ev / (kBoltzmannEvPerK * temp_k);
  if (x > 700.0) {
    // Exponentially negligible thermal excitation at ultra-low T.
    return;
  }
  const double exp_neg_x = std::exp(-x);
  const double one_minus_e = 1.0 - exp_neg_x;
  const double log_term = std::log1p(-exp_neg_x);

  pt.free_energy_ev += weight * kBoltzmannEvPerK * temp_k * log_term;
  pt.entropy_ev_per_k += weight * kBoltzmannEvPerK * ((x * exp_neg_x / one_minus_e) - log_term);
  pt.heat_capacity_ev_per_k +=
      weight * kBoltzmannEvPerK * (x * x * exp_neg_x / (one_minus_e * one_minus_e));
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
      for (size_t q = 0; q < n_q; ++q) {
        weights[q] = phonons.qpoint_weights[q] / wsum;
      }
    }
  }

  PhononThermoResult result;
  result.points.resize(temperatures_k.size());
  for (size_t t = 0; t < temperatures_k.size(); ++t) {
    if (temperatures_k[t] < 0.0) {
      return std::unexpected("PhononThermodynamics: temperature must be >= 0 K.");
    }
    result.points[t].temperature_k = temperatures_k[t];
  }

  for (size_t q = 0; q < n_q; ++q) {
    const double wq = weights[q];
    for (const auto &mode : phonons.modes_by_qpoint[q]) {
      if (mode.frequency_cm1 <= freq_cutoff_cm1) {
        ++result.skipped_modes;
        continue;
      }
      const double hw_ev = mode.frequency_cm1 * kCm1ToEv;
      result.zero_point_energy_ev += 0.5 * wq * hw_ev;
      for (auto &pt : result.points) {
        accumulateModeAtTemp(hw_ev, wq, pt.temperature_k, pt);
      }
    }
  }

  for (auto &pt : result.points) {
    pt.heat_capacity_j_per_mol_k = pt.heat_capacity_ev_per_k * kEvPerKToJPerMolK;
  }

  return result;
}

} // namespace correlation::calculators::phonon
