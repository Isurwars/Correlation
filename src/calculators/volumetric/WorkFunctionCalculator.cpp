/**
 * @file WorkFunctionCalculator.cpp
 * @brief Implementation of slab work-function calculator with periodic vacuum plateau detection.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/WorkFunctionCalculator.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace correlation::calculators::volumetric {

namespace {

struct PlateauRun {
  size_t start{0U};
  size_t length{0U};
  double mean_ev{0.0};
  double std_ev{0.0};
};

struct FlatRunParams {
  double step_a{0.0};
  double grad_tol{0.05};
  size_t min_len{2U};
};

[[nodiscard]] PlateauRun summarizeRun(const std::vector<double> &profile, size_t start,
                                      size_t length) noexcept {
  const size_t num_pts = profile.size();
  double sum = 0.0;
  for (size_t offset = 0U; offset < length; ++offset) {
    sum += profile[(start + offset) % num_pts];
  }
  const double mean = sum / static_cast<double>(length);
  double var = 0.0;
  for (size_t offset = 0U; offset < length; ++offset) {
    const double diff = profile[(start + offset) % num_pts] - mean;
    var += diff * diff;
  }
  return {.start = start % num_pts,
          .length = length,
          .mean_ev = mean,
          .std_ev = std::sqrt(var / static_cast<double>(length))};
}

[[nodiscard]] std::vector<PlateauRun> findFlatRuns(const std::vector<double> &profile,
                                                   const FlatRunParams &params) {
  const size_t num_pts = profile.size();
  std::vector<bool> is_flat(num_pts, false);
  for (size_t idx = 0U; idx < num_pts; ++idx) {
    const double prev = profile[(idx + num_pts - 1U) % num_pts];
    const double next = profile[(idx + 1U) % num_pts];
    const double grad = std::abs(next - prev) / (2.0 * params.step_a);
    is_flat[idx] = (grad <= params.grad_tol);
  }

  size_t anchor = 0U;
  while (anchor < num_pts && is_flat[anchor]) {
    ++anchor;
  }
  if (anchor == num_pts) {
    return {summarizeRun(profile, 0U, num_pts)};
  }

  std::vector<PlateauRun> runs;
  size_t offset = 0U;
  while (offset < num_pts) {
    const size_t idx = (anchor + offset) % num_pts;
    if (!is_flat[idx]) {
      ++offset;
      continue;
    }
    size_t len = 0U;
    while (offset + len < num_pts && is_flat[(anchor + offset + len) % num_pts]) {
      ++len;
    }
    if (len >= params.min_len) {
      runs.push_back(summarizeRun(profile, idx, len));
    }
    offset += len;
  }
  return runs;
}

[[nodiscard]] std::expected<PlateauRun, std::string>
computeManualWindow(const std::vector<double> &positions, const std::vector<double> &profile,
                    std::pair<double, double> window) {
  std::vector<double> vals;
  size_t first_idx = 0U;
  bool found = false;
  const bool wraps = window.first > window.second;
  for (size_t idx = 0U; idx < positions.size(); ++idx) {
    const bool inside = wraps ? (positions[idx] >= window.first || positions[idx] <= window.second)
                              : (positions[idx] >= window.first && positions[idx] <= window.second);
    if (inside) {
      if (!found) {
        first_idx = idx;
        found = true;
      }
      vals.push_back(profile[idx]);
    }
  }
  if (vals.empty()) {
    return std::unexpected("WorkFunctionCalculator: manual vacuum window contains no grid points.");
  }
  double sum = 0.0;
  for (const double val : vals) {
    sum += val;
  }
  const double mean = sum / static_cast<double>(vals.size());
  double var = 0.0;
  for (const double val : vals) {
    var += (val - mean) * (val - mean);
  }
  return PlateauRun{.start = first_idx,
                    .length = vals.size(),
                    .mean_ev = mean,
                    .std_ev = std::sqrt(var / static_cast<double>(vals.size()))};
}

} // namespace

std::expected<WorkFunctionResult, std::string>
WorkFunctionCalculator::calculate(const core::VolumetricGrid &potential_grid,
                                  double fermi_energy_ev, const WorkFunctionOptions &options) {
  auto planar_res = PlanarAverageCalculator::compute(potential_grid, options.axis,
                                                     options.macro_window_a, fermi_energy_ev);
  if (!planar_res) {
    return std::unexpected(planar_res.error());
  }
  const auto &planar = *planar_res;
  const auto &profile =
      options.macro_window_a > 0.0 ? planar.macroscopic_average : planar.planar_average;
  const size_t num_pts = profile.size();
  if (num_pts < 4U || planar.axis_length_a <= 0.0) {
    return std::unexpected("WorkFunctionCalculator: potential grid too coarse along normal axis.");
  }
  const double step_a = planar.axis_length_a / static_cast<double>(num_pts);

  PlateauRun primary{};
  std::optional<PlateauRun> secondary;

  if (options.manual_window_a.has_value()) {
    auto win = computeManualWindow(planar.positions_a, profile, *options.manual_window_a);
    if (!win) {
      return std::unexpected(win.error());
    }
    primary = *win;
  } else {
    const double clamped_width = std::max(0.0, options.min_plateau_width_a);
    const size_t min_pts =
        std::max<size_t>(2U, static_cast<size_t>(std::ceil(clamped_width / step_a)));
    auto runs = findFlatRuns(
        profile,
        FlatRunParams{.step_a = step_a, .grad_tol = options.gradient_tol_ev_a, .min_len = min_pts});
    if (runs.empty()) {
      return std::unexpected(
          "WorkFunctionCalculator: no flat vacuum plateau found (increase vacuum thickness, "
          "relax gradient_tol_ev_a, or specify manual_window_a).");
    }
    std::ranges::sort(runs, [](const PlateauRun &lhs, const PlateauRun &rhs) {
      return lhs.mean_ev > rhs.mean_ev;
    });
    primary = runs.front();
    if (runs.size() >= 2U) {
      const double span = planar.vacuum_level - planar.bulk_level;
      if (runs[1].mean_ev >= planar.bulk_level + 0.5 * span) {
        secondary = runs[1];
      }
    }
  }

  WorkFunctionResult out{};
  out.planar = planar;
  out.fermi_energy_ev = fermi_energy_ev;
  out.vacuum_level_ev = primary.mean_ev;
  out.work_function_ev = primary.mean_ev - fermi_energy_ev;
  out.vacuum_window_start_a = planar.positions_a[primary.start];
  out.vacuum_window_end_a = planar.positions_a[(primary.start + primary.length - 1U) % num_pts];
  out.vacuum_std_ev = primary.std_ev;
  if (secondary.has_value()) {
    out.work_function_alt_ev = secondary->mean_ev - fermi_energy_ev;
    out.dipole_asymmetry_ev = std::abs(primary.mean_ev - secondary->mean_ev);
  }
  return out;
}

} // namespace correlation::calculators::volumetric
