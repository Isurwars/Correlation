/**
 * @file SvgSeriesAnalytics.cpp
 * @brief Series filtering, nice-scale bounds, peak detection, and hover hit-testing for SVG plots.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "plotters/svg/SvgRenderTypes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <iterator>
#include <map>
#include <optional>
#include <ranges>
#include <span>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::plotters::svg_detail {

namespace {

class SeriesFilter {
public:
  [[nodiscard]] static bool isCurveVisible(const std::string &key,
                                           const std::map<std::string, bool> *visibility) noexcept {
    if (visibility == nullptr) {
      return true;
    }
    const auto found_it = visibility->find(key);
    if (found_it != visibility->end()) {
      return found_it->second;
    }
    if (key.starts_with("Frame ") || key == "Frame" || key == "RMC") {
      const auto frame_it = visibility->find("Frame");
      if (frame_it != visibility->end()) {
        return frame_it->second;
      }
    }
    return true;
  }

  [[nodiscard]] static real_t
  calculateScore(const std::string &key, const std::vector<real_t> &values,
                 const std::map<std::string, real_t> *weights) noexcept {
    if (weights != nullptr && !weights->empty()) {
      const auto wit = weights->find(key);
      if (wit != weights->end()) {
        return wit->second;
      }
    }
    real_t score = 0.0;
    for (const real_t val : values) {
      score += std::abs(val);
    }
    return score;
  }

  [[nodiscard]] static std::string
  resolveColor(const std::string &key, std::size_t partial_idx, std::size_t num_partials,
               const std::map<std::string, std::string> *custom_colors, const PlotConfig &config) {
    if (custom_colors != nullptr) {
      const auto itx = custom_colors->find(key);
      if (itx != custom_colors->end() && !itx->second.empty()) {
        return itx->second;
      }
      if (key.starts_with("Frame ") || key == "Frame" || key == "RMC") {
        const auto it_frame = custom_colors->find("Frame");
        if (it_frame != custom_colors->end() && !it_frame->second.empty()) {
          return it_frame->second;
        }
      }
    }
    if (key == "Total") {
      return (config.theme == PlotConfig::Theme::Light) ? "#000000" : "#FFFFFF";
    }
    if (key == "Ensemble Mean") {
      return color(0, 2, config.palette);
    }
    if (key.starts_with("Frame ") || key == "Frame" || key == "RMC") {
      return color(1, 2, config.palette);
    }
    return color(partial_idx, num_partials, config.palette);
  }

  [[nodiscard]] static std::vector<std::pair<std::string, real_t>>
  collectDualCandidates(const std::map<std::string, std::vector<real_t>> &raw_partials,
                        const std::map<std::string, bool> *visibility) {
    std::vector<std::pair<std::string, real_t>> candidates;
    if (isCurveVisible("Ensemble Mean", visibility)) {
      candidates.emplace_back("Ensemble Mean", static_cast<real_t>(1.0));
    }
    for (const auto &[key, value] : raw_partials) {
      if (key != "Ensemble Mean" && (key.starts_with("Frame ") || key == "Frame" || key == "RMC") &&
          isCurveVisible(key, visibility)) {
        candidates.emplace_back(key, static_cast<real_t>(0.5));
      }
    }
    return candidates;
  }

  [[nodiscard]] static std::vector<std::pair<std::string, real_t>>
  collectStandardCandidates(const std::map<std::string, std::vector<real_t>> &raw_partials,
                            const RenderContext &ctx) {
    std::vector<std::pair<std::string, real_t>> candidates;
    for (const auto &[key, value] : raw_partials) {
      if (key == "Total" || key.starts_with("Frequency_")) {
        continue;
      }
      if (!isCurveVisible(key, ctx.curve_visibility)) {
        continue;
      }
      candidates.emplace_back(key, calculateScore(key, value, ctx.weights));
    }

    std::ranges::sort(candidates, [](const auto &lhs, const auto &rhs) {
      if (std::abs(lhs.second - rhs.second) > layout::SCORE_EPSILON) {
        return lhs.second > rhs.second;
      }
      return lhs.first < rhs.first;
    });
    return candidates;
  }

  [[nodiscard]] static std::vector<RenderSeries> filterSeries(const RenderContext &ctx) {
    if (ctx.hist == nullptr || ctx.config == nullptr) {
      return {};
    }
    const auto &raw_partials =
        ctx.hist->smoothed_partials.empty() ? ctx.hist->partials : ctx.hist->smoothed_partials;
    std::vector<std::pair<std::string, std::vector<real_t>>> selected;

    const auto total_it = raw_partials.find("Total");
    if (total_it != raw_partials.end() && isCurveVisible("Total", ctx.curve_visibility)) {
      selected.emplace_back("Total", total_it->second);
    }

    std::size_t non_total_count = 0;
    for (const auto &[key, ignored_val] : raw_partials) {
      if (key != "Total" && !key.starts_with("Frequency_")) {
        ++non_total_count;
      }
    }

    // Single partial dataset with Total renders only Total
    if (total_it != raw_partials.end() && non_total_count == 1) {
      return buildStyledSeries(selected, ctx);
    }

    const auto candidates = raw_partials.contains("Ensemble Mean")
                                ? collectDualCandidates(raw_partials, ctx.curve_visibility)
                                : collectStandardCandidates(raw_partials, ctx);

    const bool has_custom_vis = ctx.curve_visibility != nullptr && !ctx.curve_visibility->empty();
    const std::size_t limit = has_custom_vis
                                  ? candidates.size()
                                  : std::min(candidates.size(), layout::DEFAULT_PARTIALS_LIMIT);

    for (std::size_t i = 0; i < limit; ++i) {
      const std::string &key = candidates[i].first;
      const auto iter = raw_partials.find(key);
      if (iter != raw_partials.end()) {
        selected.emplace_back(key, iter->second);
      }
    }

    return buildStyledSeries(selected, ctx);
  }

private:
  static void populateSeriesBand(const correlation::analysis::Histogram &hist, const std::string &key,
                                 const std::vector<real_t> &vals, RenderSeries &out) {
    const bool use_smoothed = !hist.smoothed_partials.empty();
    const auto &p_low_map = (use_smoothed && !hist.smoothed_percentiles_low.empty())
                                ? hist.smoothed_percentiles_low
                                : hist.percentiles_low;
    const auto &p_high_map = (use_smoothed && !hist.smoothed_percentiles_high.empty())
                                 ? hist.smoothed_percentiles_high
                                 : hist.percentiles_high;

    const auto low_it = p_low_map.find(key);
    const auto high_it = p_high_map.find(key);
    if (low_it != p_low_map.end() && high_it != p_high_map.end() && !low_it->second.empty() &&
        !high_it->second.empty()) {
      out.lower_band = low_it->second;
      out.upper_band = high_it->second;
      return;
    }

    const auto &var_map = (use_smoothed && !hist.smoothed_variances.empty())
                              ? hist.smoothed_variances
                              : hist.variances;
    const auto var_it = var_map.find(key);
    if (var_it == var_map.end()) {
      return;
    }
    const bool non_negative =
        std::ranges::all_of(vals, [](real_t val) { return val >= static_cast<real_t>(0.0); });
    const std::size_t count = std::min(vals.size(), var_it->second.size());
    out.std_devs.resize(count);
    out.lower_band.resize(count);
    out.upper_band.resize(count);
    for (std::size_t j = 0; j < count; ++j) {
      const real_t sig = std::sqrt(std::max(static_cast<real_t>(0.0), var_it->second[j]));
      out.std_devs[j] = sig;
      const real_t lower = vals[j] - sig;
      out.lower_band[j] = non_negative ? std::max(static_cast<real_t>(0.0), lower) : lower;
      out.upper_band[j] = vals[j] + sig;
    }
  }

  [[nodiscard]] static std::vector<RenderSeries>
  buildStyledSeries(const std::vector<std::pair<std::string, std::vector<real_t>>> &raw,
                    const RenderContext &ctx) {
    std::size_t non_total_count = 0;
    for (const auto &[key, ignored_val] : raw) {
      if (key != "Total") {
        ++non_total_count;
      }
    }
    const std::size_t num_partials = (non_total_count > 0) ? non_total_count : 1;

    std::vector<RenderSeries> styled;
    styled.reserve(raw.size());
    std::size_t partial_idx = 0;
    for (const auto &[key, vals] : raw) {
      const std::size_t idx = (key == "Total") ? 0 : partial_idx++;
      const std::string color_str =
          resolveColor(key, idx, num_partials, ctx.custom_colors, *ctx.config);

      real_t stroke_w = 0.0;
      auto opacity = static_cast<real_t>(1.0);
      bool is_faded = false;
      bool is_accented = false;

      if (key == "Ensemble Mean") {
        is_accented = true;
        stroke_w = ctx.config->line_width * static_cast<real_t>(1.35);
      } else if (key.starts_with("Frame ") || key == "Frame" || key == "RMC") {
        is_faded = true;
        stroke_w =
            std::max(static_cast<real_t>(1.5), ctx.config->line_width * static_cast<real_t>(0.75));
        opacity = static_cast<real_t>(0.35);
      }

      RenderSeries entry{
          .key = key,
          .values = vals,
          .std_devs = {},
          .lower_band = {},
          .upper_band = {},
          .color = color_str,
          .stroke_width = stroke_w,
          .opacity = opacity,
          .is_faded = is_faded,
          .is_accented = is_accented,
      };
      populateSeriesBand(*ctx.hist, key, vals, entry);
      styled.push_back(std::move(entry));
    }
    return styled;
  }
};

// ============================================================================
// Stage 2: Analytics & Peak Detection (PlotAnalytics)
// ============================================================================
class PlotAnalytics {
public:
  [[nodiscard]] static std::pair<real_t, real_t>
  computeRawYRange(std::span<const RenderSeries> series, bool is_vdos, bool show_variance_band) {
    auto raw_y_min = static_cast<real_t>(0.0);
    auto raw_y_max = static_cast<real_t>(0.0);
    const bool has_ensemble_mean = std::ranges::any_of(
        series, [](const auto &series_entry) { return series_entry.key == "Ensemble Mean"; });

    for (const auto &series_item : series) {
      if (has_ensemble_mean && (series_item.key.starts_with("Frame ") ||
                                series_item.key == "Frame" || series_item.key == "RMC")) {
        continue;
      }
      const bool use_band = show_variance_band && !series_item.is_faded &&
                            !series_item.lower_band.empty() && !series_item.upper_band.empty();
      for (std::size_t i = 0; i < series_item.values.size(); ++i) {
        const real_t val = series_item.values[i];
        const real_t upper = (use_band && i < series_item.upper_band.size())
                                 ? std::max(val, series_item.upper_band[i])
                                 : val;
        const real_t lower = (use_band && i < series_item.lower_band.size())
                                 ? std::min(val, series_item.lower_band[i])
                                 : val;
        raw_y_max = std::max(raw_y_max, upper);
        raw_y_min = std::min(raw_y_min, lower);
      }
    }

    if (is_vdos) {
      raw_y_min = static_cast<real_t>(0.0);
    }
    const real_t y_padding = (raw_y_max - raw_y_min) * static_cast<real_t>(0.05);
    return {raw_y_min, raw_y_max + y_padding};
  }

  static void applyVdosYScale(detail::NiceScale &y_scale, const PlotConfig &config) {
    if (!config.manual_y_min.has_value()) {
      y_scale.min = static_cast<real_t>(0.0);
    }
    if (!config.manual_ticks && !config.y_log_scale) {
      y_scale.ticks = {y_scale.min, y_scale.max};
    }
  }

  static void applyLogYScale(detail::NiceScale &y_scale, real_t raw_y_min, real_t raw_y_max) {
    y_scale.ticks.clear();
    const int min_exp =
        static_cast<int>(std::floor(std::log10(std::max(raw_y_min, static_cast<real_t>(1e-6)))));
    const int max_exp =
        static_cast<int>(std::ceil(std::log10(std::max(raw_y_max, static_cast<real_t>(1e-6)))));
    for (int exp = min_exp; exp <= max_exp; ++exp) {
      y_scale.ticks.push_back(static_cast<real_t>(std::pow(10.0, exp)));
    }
  }

  [[nodiscard]] static std::pair<detail::NiceScale, detail::NiceScale>
  computeScales(std::span<const real_t> x_coords, std::span<const RenderSeries> series,
                const PlotConfig &config, bool is_vdos = false) {
    real_t raw_x_min = x_coords.empty() ? static_cast<real_t>(0.0) : x_coords.front();
    real_t raw_x_max = x_coords.empty() ? static_cast<real_t>(1.0) : x_coords.back();
    auto [raw_y_min, raw_y_max] = computeRawYRange(series, is_vdos, config.show_variance_band);

    const bool strict_x = config.manual_x_min.has_value() || config.manual_x_max.has_value();
    const bool strict_y = config.manual_y_min.has_value() || config.manual_y_max.has_value();
    raw_x_min = config.manual_x_min.value_or(raw_x_min);
    raw_x_max = config.manual_x_max.value_or(raw_x_max);
    raw_y_min = config.manual_y_min.value_or(raw_y_min);
    raw_y_max = config.manual_y_max.value_or(raw_y_max);

    if (config.y_log_scale) {
      raw_y_min = std::max(raw_y_min, static_cast<real_t>(1e-4));
      raw_y_max = std::max(raw_y_max, raw_y_min * static_cast<real_t>(100.0));
    }

    const real_t x_step = (config.manual_ticks && config.x_major_step > static_cast<real_t>(0.0))
                              ? config.x_major_step
                              : static_cast<real_t>(0.0);
    const real_t y_step = (config.manual_ticks && config.y_major_step > static_cast<real_t>(0.0))
                              ? config.y_major_step
                              : static_cast<real_t>(0.0);

    detail::NiceScale y_scale(detail::DataRange{.min = raw_y_min, .max = raw_y_max}, 8, strict_y,
                              y_step);
    if (config.y_log_scale && !config.manual_ticks) {
      applyLogYScale(y_scale, raw_y_min, raw_y_max);
    }

    if (is_vdos) {
      applyVdosYScale(y_scale, config);
    }
    detail::collapseWideYTicksToMinMax(y_scale, config.manual_ticks, config.y_log_scale);

    return {
        detail::NiceScale(detail::DataRange{.min = raw_x_min, .max = raw_x_max}, 11, strict_x,
                          x_step),
        std::move(y_scale),
    };
  }

  [[nodiscard]] static std::vector<PeakCallout> detectPeaks(std::span<const real_t> x_coords,
                                                            std::span<const RenderSeries> series,
                                                            std::string_view x_label = "") {
    if (series.empty()) {
      return {};
    }
    const auto total_it = std::ranges::find_if(series, [](const auto &item) {
      return item.key == "Total" || item.key == "total" || item.is_accented;
    });
    const auto &target_series = (total_it != series.end()) ? *total_it : series.front();
    const auto &y_values = target_series.values;
    const std::size_t num_pts = std::min(x_coords.size(), y_values.size());
    if (num_pts < 3) {
      return {};
    }

    const std::span<const real_t> y_span(y_values.data(), num_pts);
    const auto max_it = std::ranges::max_element(y_span);
    if (max_it == y_span.end() || *max_it <= static_cast<real_t>(0.0)) {
      return {};
    }
    const real_t max_val = *max_it;
    const real_t threshold = max_val * static_cast<real_t>(0.05);

    std::vector<std::pair<real_t, real_t>> candidates;
    for (std::size_t i = 1; i < num_pts - 1; ++i) {
      if (y_values[i] > y_values[i - 1] && y_values[i] >= y_values[i + 1] &&
          y_values[i] > threshold) {
        candidates.emplace_back(x_coords[i], y_values[i]);
      }
    }

    if (candidates.empty()) {
      const auto idx = static_cast<std::size_t>(std::distance(y_span.begin(), max_it));
      candidates.emplace_back(x_coords[idx], max_val);
    }

    std::ranges::sort(candidates,
                      [](const auto &lhs, const auto &rhs) { return lhs.second > rhs.second; });

    return {
        PeakCallout{
            .label = (x_label == "r") ? "r₁" : "Peak",
            .x = candidates[0].first,
            .y = candidates[0].second,
        },
    };
  }
  [[nodiscard]] static std::optional<NearestPointHit>
  findNearestPoint(real_t mouse_sx, real_t mouse_sy, const CanvasViewport &viewport,
                   std::span<const real_t> x_coords, std::span<const RenderSeries> series,
                   const detail::NiceScale &x_scale, const detail::NiceScale &y_scale) {
    if (x_coords.empty() || series.empty()) {
      return std::nullopt;
    }
    auto min_dist_sq = static_cast<real_t>(1e30);
    NearestPointHit best;

    for (const auto &series_item : series) {
      const std::size_t num_points = std::min(x_coords.size(), series_item.values.size());
      for (std::size_t i = 0; i < num_points; ++i) {
        const real_t sx_i = viewport.mapX(x_coords[i], x_scale);
        const real_t sy_i = viewport.mapY(series_item.values[i], y_scale);
        const real_t dx_i = sx_i - mouse_sx;
        const real_t dy_i = sy_i - mouse_sy;
        const real_t dist_sq = dx_i * dx_i + dy_i * dy_i;
        if (dist_sq < min_dist_sq) {
          min_dist_sq = dist_sq;
          best.index = i;
          best.key = series_item.key;
        }
      }
    }
    return best;
  }
};

} // namespace

std::vector<RenderSeries> filterSeries(const RenderContext &ctx) {
  return SeriesFilter::filterSeries(ctx);
}

std::pair<detail::NiceScale, detail::NiceScale> computeScales(std::span<const real_t> x_coords,
                                                              std::span<const RenderSeries> series,
                                                              const PlotConfig &config,
                                                              bool is_vdos) {
  return PlotAnalytics::computeScales(x_coords, series, config, is_vdos);
}

std::vector<PeakCallout> detectPeaks(std::span<const real_t> x_coords,
                                     std::span<const RenderSeries> series,
                                     const std::string &x_label) {
  return PlotAnalytics::detectPeaks(x_coords, series, x_label);
}

std::optional<NearestPointHit>
findNearestPoint(real_t mouse_sx, real_t mouse_sy, const CanvasViewport &viewport,
                 std::span<const real_t> x_coords, std::span<const RenderSeries> series,
                 const detail::NiceScale &x_scale, const detail::NiceScale &y_scale) {
  return PlotAnalytics::findNearestPoint(mouse_sx, mouse_sy, viewport, x_coords, series, x_scale,
                                         y_scale);
}

} // namespace correlation::plotters::svg_detail
