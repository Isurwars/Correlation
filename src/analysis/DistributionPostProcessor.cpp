/**
 * @file DistributionPostProcessor.cpp
 * @brief Implementation of histogram smoothing and post-processing service.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/DistributionPostProcessor.hpp"
#include "analysis/DistributionFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <vector>

namespace correlation::analysis {

namespace {

[[nodiscard]] constexpr bool isAngularDistribution(std::string_view name) noexcept {
  return name == "BAD" || name == "PAD" || name == "PAD_raw" || name == "DAD" ||
         name == "DAD_raw" || name.contains("PAD") || name.contains("BAD") ||
         name.contains("DAD") || name.contains("Plane-Angle") || name.contains("Plane Angle");
}

[[nodiscard]] constexpr bool isStructureFactor(std::string_view name) noexcept {
  return name == "S_q" || name == "S_Q" || name == "S_Q_gpu" || name == "SQ" || name == "S(Q)" ||
         name.contains("S_q") || name.contains("S_Q") || name.contains("S(Q)") ||
         name.contains("Structure Factor") || name == "Static Structure Factor";
}

[[nodiscard]] constexpr bool isXrdPattern(std::string_view name) noexcept {
  return name == "XRD" || name == "XRD_gpu" || name.contains("XRD") || name.contains("X-Ray");
}

[[nodiscard]] real_t computeEffectiveSigma(std::string_view name, real_t sigma,
                                           real_t bin_dx) noexcept {
  real_t effective_sigma = sigma;
  if (isAngularDistribution(name)) {
    constexpr auto ANGULAR_DOMAIN_SCALE = static_cast<real_t>(14.0);
    effective_sigma = sigma * ANGULAR_DOMAIN_SCALE;
  } else if (isXrdPattern(name)) {
    constexpr auto XRD_DOMAIN_SCALE = static_cast<real_t>(9.0);
    effective_sigma = sigma * XRD_DOMAIN_SCALE;
  } else if (isStructureFactor(name)) {
    constexpr auto SQ_DOMAIN_SCALE = static_cast<real_t>(0.85);
    effective_sigma = sigma * SQ_DOMAIN_SCALE;
  }
  return std::max(bin_dx, effective_sigma);
}

void smoothPartialMap(const std::map<std::string, std::vector<real_t>> &source,
                      std::map<std::string, std::vector<real_t>> &target, real_t bin_dx,
                      real_t min_sigma, correlation::math::KernelType kernel) {
  if (source.empty()) {
    return;
  }
  using PartialEntry = std::pair<const std::string *, const std::vector<real_t> *>;
  std::vector<PartialEntry> entries;
  entries.reserve(source.size());
  for (const auto &[key, vals] : source) {
    entries.emplace_back(&key, &vals);
  }
  std::vector<std::vector<real_t>> results(entries.size());
  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, entries.size()), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t i = range.begin(); i != range.end(); ++i) {
          results[i] =
              correlation::math::kernelSmoothing(*entries[i].second, {
                                                                         .bin_width = bin_dx,
                                                                         .sigma = min_sigma,
                                                                         .type = kernel,
                                                                     });
        }
      });
  for (size_t i = 0; i < entries.size(); ++i) {
    target[*entries[i].first] = std::move(results[i]);
  }
}

} // namespace

void DistributionPostProcessor::smooth(Histogram &hist, std::string_view name, real_t sigma,
                                       correlation::math::KernelType kernel) {
  hist.smoothed_partials.clear();
  hist.smoothed_variances.clear();
  hist.smoothed_percentiles_low.clear();
  hist.smoothed_percentiles_high.clear();

  if (hist.bins.size() < 2) {
    return;
  }

  const real_t bin_dx = hist.bins[1] - hist.bins[0];
  if (bin_dx <= static_cast<real_t>(0.0)) {
    return;
  }

  const real_t min_sigma = computeEffectiveSigma(name, sigma, bin_dx);

  smoothPartialMap(hist.partials, hist.smoothed_partials, bin_dx, min_sigma, kernel);
  smoothPartialMap(hist.percentiles_low, hist.smoothed_percentiles_low, bin_dx, min_sigma, kernel);
  smoothPartialMap(hist.percentiles_high, hist.smoothed_percentiles_high, bin_dx, min_sigma,
                   kernel);

  if (hist.variances.empty()) {
    return;
  }

  using PartialEntry = std::pair<const std::string *, const std::vector<real_t> *>;
  std::vector<PartialEntry> var_entries;
  var_entries.reserve(hist.variances.size());
  for (const auto &[key, vals] : hist.variances) {
    var_entries.emplace_back(&key, &vals);
  }

  std::vector<std::vector<real_t>> var_results(var_entries.size());
  tbb::parallel_for(tbb::blocked_range<size_t>(0, var_entries.size()),
                    [&](const tbb::blocked_range<size_t> &range) {
                      for (size_t i = range.begin(); i != range.end(); ++i) {
                        const auto &var_vals = *var_entries[i].second;
                        std::vector<real_t> std_vals(var_vals.size());
                        for (size_t j = 0; j < var_vals.size(); ++j) {
                          std_vals[j] = std::sqrt(std::max(static_cast<real_t>(0.0), var_vals[j]));
                        }
                        auto smoothed_std =
                            correlation::math::kernelSmoothing(std_vals, {
                                                                             .bin_width = bin_dx,
                                                                             .sigma = min_sigma,
                                                                             .type = kernel,
                                                                         });
                        for (real_t &val : smoothed_std) {
                          const real_t clamped = std::max(static_cast<real_t>(0.0), val);
                          val = clamped * clamped;
                        }
                        var_results[i] = std::move(smoothed_std);
                      }
                    });

  for (size_t i = 0; i < var_entries.size(); ++i) {
    hist.smoothed_variances[*var_entries[i].first] = std::move(var_results[i]);
  }
}

void DistributionPostProcessor::smoothAll(std::map<std::string, Histogram> &histograms,
                                          real_t sigma, correlation::math::KernelType kernel) {
  for (auto &[name, histogram] : histograms) {
    smooth(histogram, name, sigma, kernel);
  }
}

void DistributionPostProcessor::smooth(DistributionFunctions &dists, const std::string &name,
                                       real_t sigma, correlation::math::KernelType kernel) {
  if (!dists.hasHistogram(name)) {
    throw std::runtime_error("Histogram '" + name + "' not found for smoothing.");
  }
  smooth(dists.getMutableHistogram(name), name, sigma, kernel);
}

void DistributionPostProcessor::smoothAll(DistributionFunctions &dists, real_t sigma,
                                          correlation::math::KernelType kernel) {
  for (auto &[name, histogram] : dists.getAllHistograms()) {
    smooth(histogram, name, sigma, kernel);
  }
}

} // namespace correlation::analysis
