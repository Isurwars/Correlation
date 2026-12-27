/**
 * @file ThermoAnalyzer.cpp
 * @brief Implementation of MSER equilibration detection and Flyvbjerg-Petersen block averaging.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ThermoAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <numeric>

namespace correlation::analysis::thermo {

namespace {

struct MeanVar {
  double mean{0.0};
  double variance{0.0};
};

[[nodiscard]] MeanVar computeMeanVar(std::span<const double> data) noexcept {
  const size_t count = data.size();
  if (count == 0U) {
    return {};
  }
  double sum = 0.0;
  for (const double val : data) {
    sum += val;
  }
  const double mean = sum / static_cast<double>(count);
  if (count < 2U) {
    return {.mean = mean, .variance = 0.0};
  }
  double sq_sum = 0.0;
  for (const double val : data) {
    const double diff = val - mean;
    sq_sum += diff * diff;
  }
  return {.mean = mean, .variance = sq_sum / static_cast<double>(count - 1U)};
}

} // namespace

size_t ThermoAnalyzer::detectEquilibration(std::span<const double> series,
                                           double max_discard_fraction) {
  const size_t total = series.size();
  if (total < 8U) {
    return 0U;
  }
  const double clamped_frac = std::clamp(max_discard_fraction, 0.0, 0.9);
  const auto max_discard = static_cast<size_t>(std::floor(clamped_frac * static_cast<double>(total)));
  if (max_discard == 0U || total - max_discard < 4U) {
    return 0U;
  }

  // Reverse cumulative sums for O(N) exact MSER evaluation:
  // MSER(d) = (1 / (N - d)^2) * sum_{i=d}^{N-1} (x_i - mean_{d:N})^2.
  std::vector<double> suffix_sum(total + 1U, 0.0);
  std::vector<double> suffix_sq(total + 1U, 0.0);
  for (size_t idx = total; idx-- > 0U;) {
    const double val = series[idx];
    suffix_sum[idx] = suffix_sum[idx + 1U] + val;
    suffix_sq[idx] = suffix_sq[idx + 1U] + val * val;
  }

  double best_mser = std::numeric_limits<double>::max();
  size_t best_idx = 0U;
  for (size_t discard = 0U; discard <= max_discard; ++discard) {
    const size_t rem = total - discard;
    const auto rem_d = static_cast<double>(rem);
    const double sum = suffix_sum[discard];
    const double mean = sum / rem_d;
    const double sse = std::max(0.0, suffix_sq[discard] - sum * mean);
    const double mser = sse / (rem_d * rem_d);
    if (mser < best_mser) {
      best_mser = mser;
      best_idx = discard;
    }
  }
  return best_idx;
}

std::expected<ThermoColumnStats, std::string>
ThermoAnalyzer::analyzeColumn(std::span<const double> series, std::string name,
                              bool auto_equilibrate) {
  if (series.size() < 2U) {
    return std::unexpected("ThermoAnalyzer: at least 2 samples are required.");
  }

  const size_t eq_idx = auto_equilibrate ? detectEquilibration(series) : 0U;
  const std::span<const double> prod = series.subspan(eq_idx);
  const auto [mean, variance] = computeMeanVar(prod);
  const auto [min_it, max_it] = std::ranges::minmax_element(prod);

  ThermoColumnStats stats;
  stats.name = std::move(name);
  stats.total_samples = series.size();
  stats.equilibration_index = eq_idx;
  stats.production_samples = prod.size();
  stats.mean = mean;
  stats.std_dev = std::sqrt(variance);
  stats.sem_naive = stats.std_dev / std::sqrt(static_cast<double>(prod.size()));
  stats.min_value = *min_it;
  stats.max_value = *max_it;

  // Flyvbjerg-Petersen iterative halving block averaging.
  std::vector<double> current(prod.begin(), prod.end());
  size_t block_size = 1U;
  while (current.size() >= 4U) {
    const auto [blk_mean, blk_var] = computeMeanVar(current);
    (void)blk_mean;
    const double blk_sem = std::sqrt(blk_var / static_cast<double>(current.size()));
    stats.block_sizes.push_back(block_size);
    stats.block_errors.push_back(blk_sem);

    const size_t next_len = current.size() / 2U;
    std::vector<double> next_blocks(next_len);
    for (size_t idx = 0U; idx < next_len; ++idx) {
      next_blocks[idx] = 0.5 * (current[2U * idx] + current[2U * idx + 1U]);
    }
    current = std::move(next_blocks);
    block_size *= 2U;
  }

  if (!stats.block_errors.empty()) {
    stats.sem_blocked = *std::ranges::max_element(stats.block_errors);
  } else {
    stats.sem_blocked = stats.sem_naive;
  }

  if (stats.sem_naive > 1e-15) {
    const double ratio = stats.sem_blocked / stats.sem_naive;
    stats.statistical_inefficiency = std::max(1.0, ratio * ratio);
  }
  return stats;
}

std::expected<std::vector<ThermoColumnStats>, std::string>
ThermoAnalyzer::analyzeSeries(const results::ThermoSeries &thermo, bool auto_equilibrate) {
  if (thermo.column_names.empty() || thermo.rowCount() < 2U) {
    return std::unexpected("ThermoAnalyzer: ThermoSeries is empty or has < 2 rows.");
  }

  std::vector<ThermoColumnStats> results;
  results.reserve(thermo.column_names.size());
  for (const auto &col_name : thermo.column_names) {
    const auto iter = thermo.columns.find(col_name);
    if (iter == thermo.columns.end() || iter->second.size() < 2U) {
      continue;
    }
    auto col_res = analyzeColumn(iter->second, col_name, auto_equilibrate);
    if (!col_res) {
      return std::unexpected(col_res.error());
    }
    results.push_back(std::move(col_res.value()));
  }
  return results;
}

} // namespace correlation::analysis::thermo
