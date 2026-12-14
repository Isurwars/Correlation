/**
 * @file TargetCurveLoader.cpp
 * @brief Implementation of RMC target curve loading and linear grid resampling.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/io/TargetCurveLoader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <utility>

namespace correlation::inverse {

namespace {

[[nodiscard]] bool parseNumericRow(const std::string &line, double &x_val, double &y_val,
                                   double &sigma_val, bool &has_sigma) {
  std::string cleaned = line;
  std::ranges::replace(cleaned, ',', ' ');
  std::ranges::replace(cleaned, '\t', ' ');

  const auto first_non_space = std::ranges::find_if(
      cleaned, [](unsigned char byte_val) { return std::isspace(byte_val) == 0; });
  if (first_non_space == cleaned.end() || *first_non_space == '#') {
    return false;
  }

  std::istringstream iss(cleaned);
  if (!(iss >> x_val >> y_val)) {
    return false;
  }
  if (!std::isfinite(x_val) || !std::isfinite(y_val)) {
    return false;
  }
  if (iss >> sigma_val) {
    has_sigma = std::isfinite(sigma_val) && sigma_val > 0.0;
  } else {
    has_sigma = false;
  }
  return true;
}

[[nodiscard]] double interpAt(std::span<const double> src_x, std::span<const double> src_y,
                              double query_x) noexcept {
  if (query_x <= src_x.front()) {
    return src_y.front();
  }
  if (query_x >= src_x.back()) {
    return src_y.back();
  }
  const auto upper = std::ranges::upper_bound(src_x, query_x);
  const auto idx_hi = static_cast<std::size_t>(std::distance(src_x.begin(), upper));
  const std::size_t idx_lo = idx_hi - 1;
  const double span = src_x[idx_hi] - src_x[idx_lo];
  if (span <= 1e-15) {
    return src_y[idx_lo];
  }
  const double frac = (query_x - src_x[idx_lo]) / span;
  return src_y[idx_lo] + (frac * (src_y[idx_hi] - src_y[idx_lo]));
}

} // namespace

std::expected<std::vector<TargetCurve>, InverseError>
loadTargetsFromHistogram(const analysis::Histogram &histogram,
                         std::span<const std::string> selected_labels, double weight,
                         bool prefer_smoothed) {
  const auto &source_map = (prefer_smoothed && !histogram.smoothed_partials.empty())
                               ? histogram.smoothed_partials
                               : histogram.partials;
  if (histogram.bins.empty() || source_map.empty()) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "Histogram has no bins or partial curves.",
    });
  }

  std::vector<double> bins_d(histogram.bins.size());
  for (std::size_t i = 0; i < histogram.bins.size(); ++i) {
    bins_d[i] = static_cast<double>(histogram.bins[i]);
  }

  const auto make_curve = [&](const std::string &label,
                              const std::vector<real_t> &vals) -> TargetCurve {
    TargetCurve curve;
    curve.label = label;
    curve.x = bins_d;
    curve.y.resize(vals.size());
    for (std::size_t i = 0; i < vals.size(); ++i) {
      curve.y[i] = static_cast<double>(vals[i]);
    }
    curve.weight = weight;
    return curve;
  };

  std::vector<TargetCurve> out;
  if (selected_labels.empty()) {
    out.reserve(source_map.size());
    for (const auto &[key, vals] : source_map) {
      out.push_back(make_curve(key, vals));
    }
    return out;
  }

  out.reserve(selected_labels.size());
  for (const auto &label : selected_labels) {
    auto iter = source_map.find(label);
    if (iter == source_map.end() && prefer_smoothed) {
      iter = histogram.partials.find(label);
      if (iter == histogram.partials.end()) {
        return std::unexpected(InverseError{
            .code = InverseErrorCode::InvalidConfiguration,
            .message = "Requested partial '" + label + "' not found in Histogram.",
        });
      }
      out.push_back(make_curve(label, iter->second));
      continue;
    }
    if (iter == source_map.end()) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "Requested partial '" + label + "' not found in Histogram.",
      });
    }
    out.push_back(make_curve(label, iter->second));
  }
  return out;
}

std::expected<TargetCurve, InverseError> loadTargetFromFile(const std::filesystem::path &file_path,
                                                            const std::string &label,
                                                            double weight) {
  std::ifstream input(file_path);
  if (!input.is_open()) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::IoFailure,
        .message = "Failed to open target curve file: " + file_path.string(),
    });
  }

  TargetCurve curve;
  curve.label = label;
  curve.weight = weight;

  std::string line;
  bool any_sigma = false;
  while (std::getline(input, line)) {
    double x_val = 0.0;
    double y_val = 0.0;
    double sigma_val = 1.0;
    bool has_sigma = false;
    if (!parseNumericRow(line, x_val, y_val, sigma_val, has_sigma)) {
      continue;
    }
    curve.x.push_back(x_val);
    curve.y.push_back(y_val);
    if (has_sigma) {
      any_sigma = true;
    }
    curve.sigma.push_back(has_sigma ? sigma_val : 1.0);
  }

  if (curve.x.size() < 2) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::IoFailure,
        .message = "Target curve file contains fewer than 2 valid data rows.",
    });
  }
  if (!any_sigma) {
    curve.sigma.clear();
  }
  return curve;
}

std::expected<TargetCurve, InverseError> resampleTargetCurve(const TargetCurve &curve,
                                                             std::span<const double> target_bins) {
  if (curve.x.size() < 2 || curve.x.size() != curve.y.size()) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::IncompatibleTargetGrid,
        .message = "Source TargetCurve must have at least 2 matching (x, y) points.",
    });
  }
  if (target_bins.empty()) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::IncompatibleTargetGrid,
        .message = "Target bin grid must not be empty.",
    });
  }

  TargetCurve out;
  out.label = curve.label;
  out.weight = curve.weight;
  out.x.assign(target_bins.begin(), target_bins.end());
  out.y.resize(target_bins.size());

  const bool has_sigma = (curve.sigma.size() == curve.x.size());
  if (has_sigma) {
    out.sigma.resize(target_bins.size());
  }

  for (std::size_t i = 0; i < target_bins.size(); ++i) {
    out.y[i] = interpAt(curve.x, curve.y, target_bins[i]);
    if (has_sigma) {
      out.sigma[i] = interpAt(curve.x, curve.sigma, target_bins[i]);
    }
  }
  return out;
}

} // namespace correlation::inverse
