/**
 * @file NebProfileAnalyzer.cpp
 * @brief Implementation of Catmull-Rom MEP spline interpolation and NEB activation barrier analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/NebProfileAnalyzer.hpp"

#include <algorithm>
#include <cmath>

namespace correlation::analysis::thermo {

namespace {

[[nodiscard]] double evaluateCatmullRomSegment(double val0, double val1, double val2, double val3,
                                               double tau) noexcept {
  constexpr double HALF_WEIGHT = 0.5;
  const double cubic_term = -val0 + (3.0 * val1) - (3.0 * val2) + val3;
  const double quad_term = (2.0 * val0) - (5.0 * val1) + (4.0 * val2) - val3;
  const double lin_term = -val0 + val2;
  const double horner_sum =
      (2.0 * val1) + (tau * (lin_term + (tau * (quad_term + (tau * cubic_term)))));
  return HALF_WEIGHT * horner_sum;
}

[[nodiscard]] double clampedValue(std::span<const double> values, std::size_t idx,
                                  int offset) noexcept {
  const auto signed_idx = static_cast<long long>(idx) + offset;
  const auto max_idx = static_cast<long long>(values.size()) - 1LL;
  const auto clamped = std::clamp(signed_idx, 0LL, max_idx);
  return values[static_cast<std::size_t>(clamped)];
}

} // namespace

std::expected<NebProfileResult, std::string>
NebProfileAnalyzer::analyze(std::span<const double> energies_ev, int samples_per_segment) {
  if (energies_ev.size() < 2U) {
    return std::unexpected("NebProfileAnalyzer: at least 2 images are required.");
  }
  std::vector<double> coords(energies_ev.size());
  const auto denom = static_cast<double>(energies_ev.size() - 1U);
  for (std::size_t idx = 0U; idx < energies_ev.size(); ++idx) {
    coords[idx] = static_cast<double>(idx) / denom;
  }
  return analyze(coords, energies_ev, samples_per_segment);
}

std::expected<NebProfileResult, std::string>
NebProfileAnalyzer::analyze(std::span<const double> reaction_coords,
                            std::span<const double> energies_ev, int samples_per_segment) {
  if (energies_ev.size() < 2U || reaction_coords.size() != energies_ev.size()) {
    return std::unexpected(
        "NebProfileAnalyzer: reaction_coords and energies_ev must have matching size >= 2.");
  }
  const int steps = std::max(2, samples_per_segment);
  const std::size_t num_images = energies_ev.size();

  NebProfileResult out{};
  out.image_coords.assign(reaction_coords.begin(), reaction_coords.end());
  out.image_energies_ev.assign(energies_ev.begin(), energies_ev.end());
  out.spline_coords.reserve(((num_images - 1U) * static_cast<std::size_t>(steps)) + 1U);
  out.spline_energies_ev.reserve(((num_images - 1U) * static_cast<std::size_t>(steps)) + 1U);

  double max_spline_e = energies_ev.front();
  double max_spline_s = reaction_coords.front();
  for (std::size_t seg = 0U; seg + 1U < num_images; ++seg) {
    const double e_p0 = clampedValue(energies_ev, seg, -1);
    const double e_p1 = energies_ev[seg];
    const double e_p2 = energies_ev[seg + 1U];
    const double e_p3 = clampedValue(energies_ev, seg + 1U, 1);
    const double s_start = reaction_coords[seg];
    const double s_end = reaction_coords[seg + 1U];
    const int last_step = (seg + 2U == num_images) ? steps : (steps - 1);

    for (int sub = 0; sub <= last_step; ++sub) {
      const double tau = static_cast<double>(sub) / static_cast<double>(steps);
      const double coord = s_start + (tau * (s_end - s_start));
      const double energy = evaluateCatmullRomSegment(e_p0, e_p1, e_p2, e_p3, tau);
      out.spline_coords.push_back(coord);
      out.spline_energies_ev.push_back(energy);
      if (energy > max_spline_e) {
        max_spline_e = energy;
        max_spline_s = coord;
      }
    }
  }

  const auto max_it = std::ranges::max_element(energies_ev);
  out.ts_image_index = static_cast<std::size_t>(std::distance(energies_ev.begin(), max_it));
  out.ts_coord = max_spline_s;
  out.ts_energy_ev = max_spline_e;
  out.reaction_energy_ev = energies_ev.back() - energies_ev.front();
  out.forward_barrier_ev = std::max(0.0, max_spline_e - energies_ev.front());
  out.reverse_barrier_ev = std::max(0.0, max_spline_e - energies_ev.back());
  return out;
}

} // namespace correlation::analysis::thermo
