/**
 * @file PlotInternalHelpers.hpp
 * @brief Internal parsing helpers shared across PlotController translation units.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "analysis/PerFrameDistributionStore.hpp"
#include "app/viewmodel/PlotViewportNavigator.hpp"
#include <optional>
#include <slint.h>
#include <span>
#include <utility>

#include <charconv>
#include <string>
#include <string_view>

namespace correlation::app::plot_detail {

template <typename T> T safeParse(const slint::SharedString &str, T default_value) {
  const std::string_view raw_str_view(
      str.data(), str.data() != nullptr ? std::char_traits<char>::length(str.data()) : 0);
  if (raw_str_view.empty()) {
    return default_value;
  }
  try {
    if constexpr (std::is_floating_point_v<T>) {
      return static_cast<T>(std::stod(std::string(raw_str_view)));
    } else if constexpr (std::is_integral_v<T>) {
      return static_cast<T>(std::stoi(std::string(raw_str_view)));
    } else {
      return default_value;
    }
  } catch (...) {
    return default_value;
  }
}

inline correlation::plotters::detail::NiceScale
computeXScale(const correlation::analysis::Histogram &hist,
              const correlation::plotters::PlotConfig &config) {
  return PlotViewportNavigator::computeXScale(hist, config);
}

inline correlation::plotters::detail::NiceScale
computeYScale(const correlation::analysis::Histogram &hist,
              const correlation::plotters::PlotConfig &config) {
  return PlotViewportNavigator::computeYScale(hist, config);
}

[[nodiscard]] inline std::optional<correlation::analysis::DistributionMetric>
histogramKeyToMetric(std::string_view name) noexcept {
  if (name == "g_r" || name == "RDF" || name == "g(r)" || name == "Radial Distribution Function" ||
      name == "J_r" || name == "G_r") {
    return correlation::analysis::DistributionMetric::RDF;
  }
  if (name == "PAD" || name == "Plane Angle Distribution" || name == "Planar Angle Distribution" ||
      name == "theta") {
    return correlation::analysis::DistributionMetric::PAD;
  }
  if (name == "S_q" || name == "SQ" || name == "S(Q)" || name == "Static Structure Factor") {
    return correlation::analysis::DistributionMetric::SQ;
  }
  if (name == "XRD" || name.starts_with("XRD_") || name == "X-Ray Diffraction" ||
      name == "X-Ray Diffraction Pattern") {
    return correlation::analysis::DistributionMetric::XRD;
  }
  return std::nullopt;
}

[[nodiscard]] inline std::pair<std::string, std::span<const real_t>>
getActiveCurveData(const correlation::analysis::Histogram &hist) {
  if (hist.partials.contains("Total")) {
    return {"Total", hist.partials.at("Total")};
  }
  if (hist.partials.contains("total")) {
    return {"Total", hist.partials.at("total")};
  }
  if (!hist.partials.empty()) {
    const auto &first = *hist.partials.begin();
    return {first.first, first.second};
  }
  return {"", {}};
}

} // namespace correlation::app::plot_detail
