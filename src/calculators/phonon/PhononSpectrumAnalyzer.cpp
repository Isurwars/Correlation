/**
 * @file PhononSpectrumAnalyzer.cpp
 * @brief Implementation of broadened phonon DOS, IR, and Raman spectrum generator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/PhononSpectrumAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>

namespace correlation::calculators::phonon {

namespace {

[[nodiscard]] double evalLineshape(double df, double sigma,
                                   electronic::BroadeningKind kind) noexcept {
  if (kind == electronic::BroadeningKind::Lorentzian) {
    return (sigma / std::numbers::pi) / (df * df + sigma * sigma);
  }
  const double inv = 1.0 / (sigma * std::sqrt(2.0 * std::numbers::pi));
  const double u = df / sigma;
  return inv * std::exp(-0.5 * u * u);
}

void addBroadenedLine(std::vector<double> &curve, const std::vector<double> &grid, double center,
                      double amplitude, double sigma, electronic::BroadeningKind kind) {
  if (amplitude == 0.0 || grid.empty()) {
    return;
  }
  const double cutoff =
      (kind == electronic::BroadeningKind::Gaussian) ? (6.0 * sigma) : (15.0 * sigma);
  const auto it_lo = std::ranges::lower_bound(grid, center - cutoff);
  const auto it_hi = std::ranges::upper_bound(grid, center + cutoff);
  const auto i0 = static_cast<size_t>(std::distance(grid.begin(), it_lo));
  const auto i1 = static_cast<size_t>(std::distance(grid.begin(), it_hi));

  for (size_t i = i0; i < i1; ++i) {
    curve[i] += amplitude * evalLineshape(grid[i] - center, sigma, kind);
  }
}

} // namespace

std::expected<PhononSpectrumResult, std::string>
PhononSpectrumAnalyzer::calculate(const results::PhononData &phonons,
                                  const PhononSpectrumSettings &settings) {
  if (phonons.modes_by_qpoint.empty()) {
    return std::unexpected("PhononSpectrumAnalyzer: PhononData contains no modes.");
  }
  if (settings.freq_step_cm1 <= 0.0 || settings.sigma_cm1 <= 0.0 ||
      settings.freq_max_cm1 <= settings.freq_min_cm1) {
    return std::unexpected("PhononSpectrumAnalyzer: invalid frequency window or broadening.");
  }

  const auto n_pts = static_cast<size_t>(
                         std::floor((settings.freq_max_cm1 - settings.freq_min_cm1) /
                                    settings.freq_step_cm1)) +
                     1U;

  PhononSpectrumResult out;
  out.frequencies_cm1.resize(n_pts);
  for (size_t i = 0; i < n_pts; ++i) {
    out.frequencies_cm1[i] =
        settings.freq_min_cm1 + static_cast<double>(i) * settings.freq_step_cm1;
  }
  out.phonon_dos.assign(n_pts, 0.0);
  out.ir_spectrum.assign(n_pts, 0.0);
  out.raman_spectrum.assign(n_pts, 0.0);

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

  for (size_t q = 0; q < n_q; ++q) {
    const double wq = weights[q];
    for (const auto &mode : phonons.modes_by_qpoint[q]) {
      addBroadenedLine(out.phonon_dos, out.frequencies_cm1, mode.frequency_cm1, wq,
                       settings.sigma_cm1, settings.kernel);
      if (mode.ir_intensity.has_value() && *mode.ir_intensity > 0.0) {
        addBroadenedLine(out.ir_spectrum, out.frequencies_cm1, mode.frequency_cm1,
                         *mode.ir_intensity, settings.sigma_cm1, settings.kernel);
      }
      if (mode.raman_activity.has_value() && *mode.raman_activity > 0.0) {
        addBroadenedLine(out.raman_spectrum, out.frequencies_cm1, mode.frequency_cm1,
                         *mode.raman_activity, settings.sigma_cm1, settings.kernel);
      }
    }
  }

  return out;
}

} // namespace correlation::calculators::phonon
