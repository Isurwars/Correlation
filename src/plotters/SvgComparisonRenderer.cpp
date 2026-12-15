/**
 * @file SvgComparisonRenderer.cpp
 * @brief Implementation of multi-histogram comparison vector rendering for the SVG plotter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "plotters/SvgComparisonRenderer.hpp"

#include "analysis/DistributionFunctions.hpp"
#include "plotters/PathFont.hpp"
#include "plotters/PlotTypes.hpp"

#include <algorithm>
#include <cstddef>
#include <format>
#include <ranges>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

namespace correlation::plotters {

namespace {

using namespace detail;

/**
 * @struct SvgComparisonRenderer
 * @brief Internal state and rendering logic for multi-dataset comparison SVG generation.
 */
struct SvgComparisonRenderer {
  const std::vector<LabeledHistogram> *datasets = nullptr;
  const std::string *partial_key = nullptr;
  const PlotConfig *config = nullptr;
  const HoverInfo *hover = nullptr;

  real_t kWidth = static_cast<real_t>(0.0);
  real_t kHeight = static_cast<real_t>(0.0);
  real_t px0 = static_cast<real_t>(0.0);
  real_t px1 = static_cast<real_t>(0.0);
  real_t py0 = static_cast<real_t>(0.0);
  real_t py1 = static_cast<real_t>(0.0);

  real_t raw_x_min = static_cast<real_t>(1e30);
  real_t raw_x_max = static_cast<real_t>(-1e30);
  real_t raw_y_min = static_cast<real_t>(0.0);
  real_t raw_y_max = static_cast<real_t>(-1e30);

  detail::NiceScale xScale;
  detail::NiceScale yScale;

  std::string x_label;
  std::string y_label;

  std::ostringstream svg;
  std::vector<std::pair<std::string, std::string>> legend;

  SvgComparisonRenderer(const std::vector<LabeledHistogram> &datasets_ref,
                        const std::string &partial_key_ref, const PlotConfig &config_ref,
                        const HoverInfo &hover_ref)
      : datasets(&datasets_ref), partial_key(&partial_key_ref), config(&config_ref),
        hover(&hover_ref) {}

  void initializeLabelsAndLayout() {
    const auto &ref = *datasets->front().hist;
    x_label = ref.x_label.empty() ? "x" : ref.x_label;
    y_label = ref.y_label.empty() ? "y" : ref.y_label;

    if (!ref.x_unit.empty()) {
      x_label += std::format(" ({})", ref.x_unit);
    }
    if (!ref.y_unit.empty() && ref.y_unit != y_label) {
      std::string y_unit = ref.y_unit;
      if (y_unit == "Å^-1") {
        y_unit = "Å⁻¹";
      }
      y_label += std::format(" ({})", y_unit);
    }

    kWidth = config->effectiveWidth();
    kHeight = config->effectiveHeight();
    const auto margin_left = static_cast<real_t>(100.0);
    const auto margin_right = static_cast<real_t>(40.0);
    const auto margin_top = static_cast<real_t>(50.0);
    const auto margin_bot = static_cast<real_t>(90.0);

    px0 = margin_left;
    px1 = kWidth - margin_right;
    py0 = margin_top;
    py1 = kHeight - margin_bot;
  }

  void computeGlobalRanges() {
    for (const auto &dataset : *datasets) {
      const auto &partials = dataset.hist->smoothed_partials.empty()
                                 ? dataset.hist->partials
                                 : dataset.hist->smoothed_partials;
      auto const iterator = partials.find(*partial_key);
      if (iterator == partials.end()) {
        continue;
      }
      const auto &x_values = dataset.hist->bins;
      const auto &y_values = iterator->second;
      if (!x_values.empty()) {
        raw_x_min = std::min(raw_x_min, x_values.front());
        raw_x_max = std::max(raw_x_max, x_values.back());
      }
      for (real_t const y_value : y_values) {
        raw_y_max = std::max(raw_y_max, y_value);
        raw_y_min = std::min(raw_y_min, y_value);
      }
    }
  }

  [[nodiscard]] bool hasValidRanges() const {
    return raw_x_max > raw_x_min && raw_y_max > raw_y_min;
  }

  std::string renderNoComparisonData() const {
    if (config->use_native_text) {
      return std::format(
          "<svg width='{0:.0f}' height='{1:.0f}' xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {0:.0f} {1:.0f}\">"
          "<rect width=\"100%\" height=\"100%\" fill=\"{2}\"/>"
          "<text x=\"{3:.1f}\" y=\"{4:.1f}\" font-family=\"'Outfit', 'Plus Jakarta Sans', 'Inter', 'Roboto', 'Helvetica Neue', "
          "sans-serif\" font-size=\"{5:.1f}\" text-anchor=\"middle\" fill=\"{6}\">No comparison data</text></svg>",
          kWidth, kHeight, config->bgColor(), kWidth / static_cast<real_t>(2.0),
          kHeight / static_cast<real_t>(2.0) + static_cast<real_t>(8.0),
          static_cast<real_t>(24.0) * config->font_scale, config->textColor());
    }
    std::string no_data_path = Roboto::instance().render(TextRenderParameters{
        .text = "No comparison data",
        .start_x = kWidth / static_cast<real_t>(2.0),
        .start_y = kHeight / static_cast<real_t>(2.0) + static_cast<real_t>(8.0),
        .font_size = static_cast<real_t>(24.0) * config->font_scale,
        .anchor = "middle",
    });
    return std::format(
        "<svg width='{0:.0f}' height='{1:.0f}' xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {0:.0f} {1:.0f}\">"
        "<rect width=\"100%\" height=\"100%\" fill=\"{2}\"/>"
        "<path d=\"{3}\" fill=\"{4}\" fill-rule=\"evenodd\" stroke=\"none\"/></svg>",
        kWidth, kHeight, config->bgColor(), no_data_path, config->textColor());
  }

  void computeScales() {
    real_t const y_padding = (raw_y_max - raw_y_min) * static_cast<real_t>(0.05);
    raw_y_max += y_padding;

    bool strict_x = false;
    bool strict_y = false;
    if (config->manual_x_min.has_value()) {
      raw_x_min = *config->manual_x_min;
      strict_x = true;
    }
    if (config->manual_x_max.has_value()) {
      raw_x_max = *config->manual_x_max;
      strict_x = true;
    }
    if (config->manual_y_min.has_value()) {
      raw_y_min = *config->manual_y_min;
      strict_y = true;
    }
    if (config->manual_y_max.has_value()) {
      raw_y_max = *config->manual_y_max;
      strict_y = true;
    }

    const real_t x_step = (config->manual_ticks && config->x_major_step > static_cast<real_t>(0.0))
                              ? config->x_major_step
                              : static_cast<real_t>(0.0);
    const real_t y_step = (config->manual_ticks && config->y_major_step > static_cast<real_t>(0.0))
                              ? config->y_major_step
                              : static_cast<real_t>(0.0);

    if (config->y_log_scale) {
      raw_y_min = std::max(raw_y_min, static_cast<real_t>(1e-4));
      if (raw_y_max <= raw_y_min) {
        raw_y_max = raw_y_min * static_cast<real_t>(100.0);
      }
    }

    xScale = detail::NiceScale(
        detail::DataRange{
            .min = raw_x_min,
            .max = raw_x_max,
        },
        11, strict_x, x_step);
    yScale = detail::NiceScale(
        detail::DataRange{
            .min = raw_y_min,
            .max = raw_y_max,
        },
        8, strict_y, y_step);
    if (config->y_log_scale && !config->manual_ticks) {
      yScale.ticks.clear();
      const int min_exp =
          static_cast<int>(std::floor(std::log10(std::max(raw_y_min, static_cast<real_t>(1e-6)))));
      const int max_exp =
          static_cast<int>(std::ceil(std::log10(std::max(raw_y_max, static_cast<real_t>(1e-6)))));
      for (int exp = min_exp; exp <= max_exp; ++exp) {
        yScale.ticks.push_back(static_cast<real_t>(std::pow(10.0, exp)));
      }
    }
    detail::collapseWideYTicksToMinMax(yScale, config->manual_ticks, config->y_log_scale);
  }

  [[nodiscard]] real_t mapY(real_t val) const noexcept {
    if (config->y_log_scale) {
      constexpr auto K_FLOOR = static_cast<real_t>(1e-4);
      const real_t log_val = std::log10(std::max(val, K_FLOOR));
      const real_t log_min = std::log10(std::max(yScale.min, K_FLOOR));
      const real_t log_max = std::log10(std::max(yScale.max, K_FLOOR));
      const real_t denom = (log_max > log_min) ? (log_max - log_min) : static_cast<real_t>(1.0);
      return py1 - ((log_val - log_min) / denom) * (py1 - py0);
    }
    return detail::mapValue(val, yScale.min, yScale.max, py1, py0);
  }

  void writeHeaderAndDefs() {
    svg << std::format(
        "<svg width='{:.0f}' height='{:.0f}' xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" "
        "shape-rendering=\"geometricPrecision\" text-rendering=\"geometricPrecision\">\n",
        kWidth, kHeight, kWidth, kHeight);
    svg << "  <defs>\n"
        << "    <filter id=\"tooltip-shadow\" x=\"-10%\" y=\"-10%\" width=\"120%\" height=\"120%\">\n"
        << "      <feDropShadow dx=\"2\" dy=\"4\" stdDeviation=\"4\" flood-color=\"#000000\" flood-opacity=\"0.15\"/>\n"
        << "    </filter>\n";

    for (std::size_t color_idx = 0; color_idx < datasets->size(); ++color_idx) {
      std::string col = detail::color(color_idx, config->palette);
      std::string grad_id = std::format("area-grad-{}", color_idx);
      svg << std::format(
          "    <linearGradient id=\"{}\" x1=\"0%\" y1=\"0%\" x2=\"0%\" y2=\"100%\">\n"
          "      <stop offset=\"0%\" stop-color=\"{}\" stop-opacity=\"0.35\"/>\n"
          "      <stop offset=\"100%\" stop-color=\"{}\" stop-opacity=\"0.0\"/>\n"
          "    </linearGradient>\n",
          grad_id, col, col);
    }
    svg << std::format(
        "    <clipPath id=\"comparison-plot-clip\"><rect x=\"{:.1f}\" y=\"{:.1f}\" width=\"{:.1f}\" "
        "height=\"{:.1f}\"/></clipPath>\n",
        px0, py0, px1 - px0, py1 - py0);
    svg << "  </defs>\n";
    svg << std::format("  <rect width=\"100%\" height=\"100%\" fill=\"{}\" rx=\"6\"/>\n",
                       config->bgColor());
  }

  void drawGridAndAxes() {
    for (real_t const y_value : yScale.ticks) {
      real_t spy = mapY(y_value);
      if (config->show_grid) {
        svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                           "stroke=\"{}\" stroke-width=\"0.8\" stroke-dasharray=\"3,3\"/>\n",
                           px0, spy, px1, spy, config->gridColor());
      }
      svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                         "stroke=\"{}\" stroke-width=\"1.5\"/>\n",
                         px0 - static_cast<real_t>(8.0), spy, px0, spy, config->axisColor());
      svg << renderTextAsPath(detail::fmtScientific(y_value), px0 - static_cast<real_t>(15.0),
                              spy + static_cast<real_t>(8.0),
                              static_cast<real_t>(23.0) * config->font_scale, TextAnchor::End,
                              config->textColor(), config->use_native_text);
    }

    for (real_t const x_value : xScale.ticks) {
      real_t spx = detail::mapValue(x_value, xScale.min, xScale.max, px0, px1);
      if (config->show_grid) {
        svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                           "stroke=\"{}\" stroke-width=\"0.8\" stroke-dasharray=\"3,3\"/>\n",
                           spx, py0, spx, py1, config->gridColor());
      }
      svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                         "stroke=\"{}\" stroke-width=\"1.5\"/>\n",
                         spx, py1, spx, py1 + static_cast<real_t>(8.0), config->axisColor());
      svg << renderTextAsPath(detail::fmtScientific(x_value), spx, py1 + static_cast<real_t>(26.0),
                              static_cast<real_t>(23.0) * config->font_scale, TextAnchor::Middle,
                              config->textColor(), config->use_native_text);
    }

    svg << std::format("  <rect x=\"{:.1f}\" y=\"{:.1f}\" width=\"{:.1f}\" height=\"{:.1f}\" "
                       "fill=\"none\" stroke=\"{}\" stroke-width=\"1.5\"/>\n",
                       px0, py0, px1 - px0, py1 - py0, config->axisColor());
  }

  void drawAreaFills() {
    if (config->fill_area) {
      std::size_t fill_ci = 0;
      for (const auto &dataset : *datasets) {
        const auto &partials = dataset.hist->smoothed_partials.empty()
                                   ? dataset.hist->partials
                                   : dataset.hist->smoothed_partials;
        auto const iterator = partials.find(*partial_key);
        if (iterator != partials.end()) {
          const auto &x_values = dataset.hist->bins;
          const auto &y_values = iterator->second;
          std::string grad_id = std::format("area-grad-{}", fill_ci);
          std::size_t const n_points = std::min(x_values.size(), y_values.size());
          if (n_points > 1) {
            svg << std::format("  <polygon fill=\"url(#{})\" stroke=\"none\" points=\"", grad_id);
            real_t sp_x_start = detail::mapValue(x_values[0], xScale.min, xScale.max, px0, px1);
            svg << std::format("{:.2f},{:.2f} ", sp_x_start, py1);
            for (std::size_t i = 0; i < n_points; ++i) {
              real_t sp_x = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
              real_t const sp_y = mapY(y_values[i]);
              real_t sp_y_clamped = std::min(sp_y, py1);
              svg << std::format("{:.2f},{:.2f} ", sp_x, sp_y_clamped);
            }
            real_t sp_x_end =
                detail::mapValue(x_values[n_points - 1], xScale.min, xScale.max, px0, px1);
            svg << std::format("{:.2f},{:.2f}", sp_x_end, py1);
            svg << "\" />\n";
          }
        }
        fill_ci++;
      }
    }
  }

  [[nodiscard]] bool computeDifferenceCurve(std::vector<real_t> &diff_x,
                                            std::vector<real_t> &diff_y) const {
    if (!config->show_difference_curve || datasets->size() < 2) {
      return false;
    }
    const auto &ref_ds = datasets->at(0);
    const auto &tgt_ds = datasets->at(1);
    const auto &ref_partials = ref_ds.hist->smoothed_partials.empty()
                                   ? ref_ds.hist->partials
                                   : ref_ds.hist->smoothed_partials;
    const auto &tgt_partials = tgt_ds.hist->smoothed_partials.empty()
                                   ? tgt_ds.hist->partials
                                   : tgt_ds.hist->smoothed_partials;
    if (!ref_partials.contains(*partial_key) || !tgt_partials.contains(*partial_key)) {
      return false;
    }
    const auto &ref_x = ref_ds.hist->bins;
    const auto &ref_y = ref_partials.at(*partial_key);
    const auto &tgt_x = tgt_ds.hist->bins;
    const auto &tgt_y = tgt_partials.at(*partial_key);
    const std::size_t number_bins = std::min(ref_x.size(), ref_y.size());
    diff_x = ref_x;
    diff_y.resize(number_bins);
    for (std::size_t i = 0; i < number_bins; ++i) {
      const real_t y_interp = sampleHistogramClamped(tgt_x, tgt_y, ref_x[i]);
      diff_y[i] = ref_y[i] - y_interp;
    }
    return true;
  }

  void drawDatasetPolyline(const LabeledHistogram &dataset, std::size_t color_idx) {
    if (!dataset.style.visible) {
      return;
    }
    const auto &partials = dataset.hist->smoothed_partials.empty()
                               ? dataset.hist->partials
                               : dataset.hist->smoothed_partials;
    auto const partial_iter = partials.find(*partial_key);
    if (partial_iter == partials.end()) {
      return;
    }

    const auto &x_values = dataset.hist->bins;
    const auto &y_values = partial_iter->second;
    const std::string col = dataset.style.color_hex.empty()
                                ? detail::color(color_idx, config->palette)
                                : dataset.style.color_hex;
    const float stroke_w = dataset.style.stroke_width > 0.0F
                               ? dataset.style.stroke_width
                               : static_cast<float>(config->line_width);

    std::string dash_attr;
    if (dataset.style.dash_style == 1) {
      dash_attr = " stroke-dasharray=\"6,6\"";
    } else if (dataset.style.dash_style == 2) {
      dash_attr = " stroke-dasharray=\"2,4\"";
    }

    svg << std::format(
        R"(  <polyline fill="none" stroke="{}" stroke-width="{:.1f}"{} stroke-linejoin="round" points=")",
        col, stroke_w, dash_attr);
    const std::size_t n_points = std::min(x_values.size(), y_values.size());
    for (std::size_t i = 0; i < n_points; ++i) {
      real_t sp_x = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
      real_t sp_y = mapY(y_values[i]);
      svg << std::format("{:.2f},{:.2f} ", sp_x, sp_y);
    }
    svg << "\" />\n";
    legend.emplace_back(dataset.label, col);
  }

  void drawDifferencePolyline(std::span<const real_t> diff_x, std::span<const real_t> diff_y) {
    const std::string diff_col = "#E63946";
    svg << std::format(
        R"(  <polyline fill="none" stroke="{}" stroke-width="{:.1f}" stroke-dasharray="6,4" stroke-linejoin="round" points=")",
        diff_col, config->line_width);
    const std::size_t n_points = std::min(diff_x.size(), diff_y.size());
    for (std::size_t i = 0; i < n_points; ++i) {
      real_t sp_x = detail::mapValue(diff_x[i], xScale.min, xScale.max, px0, px1);
      real_t sp_y = mapY(diff_y[i]);
      svg << std::format("{:.2f},{:.2f} ", sp_x, sp_y);
    }
    svg << "\" />\n";
    legend.emplace_back("Y_diff (Ref - Target)", diff_col);
  }

  void drawPolylines() {
    std::vector<real_t> diff_x_vals;
    std::vector<real_t> diff_y_vals;
    const bool has_diff_curve = computeDifferenceCurve(diff_x_vals, diff_y_vals);

    std::size_t color_idx = 0;
    for (const auto &dataset : *datasets) {
      drawDatasetPolyline(dataset, color_idx);
      color_idx++;
    }

    if (has_diff_curve) {
      drawDifferencePolyline(diff_x_vals, diff_y_vals);
    }
  }

  void drawMarkers() {
    if (config->show_markers) {
      std::size_t marker_color_idx = 0;
      for (const auto &dataset : *datasets) {
        const auto &partials = dataset.hist->smoothed_partials.empty()
                                   ? dataset.hist->partials
                                   : dataset.hist->smoothed_partials;
        auto const partial_iter = partials.find(*partial_key);
        if (partial_iter != partials.end()) {
          const auto &x_values = dataset.hist->bins;
          const auto &y_values = partial_iter->second;
          const std::string col = detail::color(marker_color_idx++, config->palette);
          std::size_t const n_points = std::min(x_values.size(), y_values.size());
          for (std::size_t i = 0; i < n_points; ++i) {
            real_t sp_x = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
            real_t sp_y = mapY(y_values[i]);
            svg << std::format(
                "  <circle cx=\"{:.1f}\" cy=\"{:.1f}\" r=\"{:.1f}\" fill=\"{}\" stroke=\"none\"/>\n",
                sp_x, sp_y, config->marker_size, col);
          }
        } else {
          marker_color_idx++;
        }
      }
    }
  }

  void drawReferenceLines() {
    if (config == nullptr || config->reference_lines.empty()) {
      return;
    }
    for (const auto &ref : config->reference_lines) {
      std::string_view color =
          ref.color_hex.empty() ? config->axisColor() : std::string_view(ref.color_hex);
      if (ref.is_vertical) {
        if (ref.value >= xScale.min && ref.value <= xScale.max) {
          real_t spx = detail::mapValue(ref.value, xScale.min, xScale.max, px0, px1);
          svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                             "stroke=\"{}\" stroke-width=\"1.8\" stroke-dasharray=\"4,4\"/>\n",
                             spx, py0, spx, py1, color);
          if (!ref.label.empty()) {
            svg << renderTextAsPath(ref.label, spx + static_cast<real_t>(5.0),
                                    py0 + static_cast<real_t>(18.0),
                                    static_cast<real_t>(14.0) * config->font_scale,
                                    TextAnchor::Start, color, config->use_native_text);
          }
        }
      } else {
        if (ref.value >= yScale.min && ref.value <= yScale.max) {
          real_t spy = mapY(ref.value);
          svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                             "stroke=\"{}\" stroke-width=\"1.8\" stroke-dasharray=\"4,4\"/>\n",
                             px0, spy, px1, spy, color);
          if (!ref.label.empty()) {
            svg << renderTextAsPath(ref.label, px0 + static_cast<real_t>(8.0),
                                    spy - static_cast<real_t>(5.0),
                                    static_cast<real_t>(14.0) * config->font_scale,
                                    TextAnchor::Start, color, config->use_native_text);
          }
        }
      }
    }
  }

  void drawLegend() {
    if (config->show_legend) {
      real_t const legend_x = px1 - static_cast<real_t>(15.0);
      real_t legend_y = py0 + static_cast<real_t>(25.0);
      for (auto [label, color] : std::views::reverse(legend)) {
        svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                           "stroke=\"{}\" stroke-width=\"4.0\"/>\n",
                           legend_x - static_cast<real_t>(40.0), legend_y,
                           legend_x - static_cast<real_t>(10.0), legend_y, color);
        svg << renderTextAsPath(label, legend_x - static_cast<real_t>(45.0),
                                legend_y + static_cast<real_t>(6.0),
                                static_cast<real_t>(20.0) * config->font_scale, TextAnchor::End,
                                config->textColor(), config->use_native_text);
        legend_y += static_cast<real_t>(28.0);
      }
    }
  }

  void drawTitlesAndLabels() {
    svg << renderTextAsPath(x_label, (px0 + px1) / static_cast<real_t>(2.0),
                            py1 + static_cast<real_t>(78.0),
                            static_cast<real_t>(32.0) * config->font_scale, TextAnchor::Middle,
                            config->textColor(), config->use_native_text);

    svg << std::format("  <g transform=\"translate({:.1f}, {:.1f}) rotate(-90)\">\n",
                       static_cast<real_t>(38.0), (py0 + py1) / static_cast<real_t>(2.0));
    svg << renderTextAsPath(y_label, static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                            static_cast<real_t>(32.0) * config->font_scale, TextAnchor::Middle,
                            config->textColor(), config->use_native_text);
    svg << "  </g>\n";
  }

  /**
   * @struct NearestPoint
   * @brief Holds index and dataset label for the nearest hover point.
   */
  struct NearestPoint {
    std::size_t index = 0; ///< Bin index of nearest point.
    std::string label;     ///< Dataset label of nearest point.
  };

  NearestPoint findNearestPoint(real_t sp_x, real_t sp_y) const {
    auto min_dist_sq = static_cast<real_t>(1e30);
    NearestPoint best;

    for (const auto &dataset : *datasets) {
      const auto &partials = dataset.hist->smoothed_partials.empty()
                                 ? dataset.hist->partials
                                 : dataset.hist->smoothed_partials;
      auto const pit = partials.find(*partial_key);
      if (pit == partials.end()) {
        continue;
      }
      const auto &x_values = dataset.hist->bins;
      const auto &y_values = pit->second;
      std::size_t const n_points = std::min(x_values.size(), y_values.size());
      for (std::size_t i = 0; i < n_points; ++i) {
        real_t const sp_x_i = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
        real_t const sp_y_i = mapY(y_values[i]);
        real_t const dx_i = sp_x_i - sp_x;
        real_t const dy_i = sp_y_i - sp_y;
        real_t const dist_sq = dx_i * dx_i + dy_i * dy_i;
        if (dist_sq < min_dist_sq) {
          min_dist_sq = dist_sq;
          best.index = i;
          best.label = dataset.label;
        }
      }
    }
    return best;
  }

  std::vector<std::tuple<std::string, real_t, std::string>>
  collectHoverValuesAndDrawMarkers(std::size_t idx, const std::string &best_label, real_t sx_data,
                                   real_t &snapped_sy_data) {
    std::vector<std::tuple<std::string, real_t, std::string>> hover_values;
    std::size_t color_idx = 0;
    for (const auto &dataset : *datasets) {
      const auto &partials = dataset.hist->smoothed_partials.empty()
                                 ? dataset.hist->partials
                                 : dataset.hist->smoothed_partials;
      auto const pit = partials.find(*partial_key);
      if (pit != partials.end() && idx < pit->second.size()) {
        const std::string col = detail::color(color_idx++, config->palette);
        real_t const y_val = pit->second[idx];
        real_t sy_data = mapY(y_val);

        if (dataset.label == best_label) {
          snapped_sy_data = sy_data;
        }

        svg << std::format(
            "  <circle cx=\"{:.1f}\" cy=\"{:.1f}\" r=\"6\" fill=\"{}\" stroke=\"{}\" stroke-width=\"2\"/>\n",
            sx_data, sy_data, col, config->bgColor());

        hover_values.emplace_back(dataset.label, y_val, col);
      } else {
        color_idx++;
      }
    }
    return hover_values;
  }

  void drawHoverTooltip() {
    if (!hover->active || hover->widget_width <= static_cast<real_t>(0.0) ||
        hover->widget_height <= static_cast<real_t>(0.0)) {
      return;
    }
    real_t const svg_aspect = kWidth / kHeight;
    real_t const widget_aspect = hover->widget_width / hover->widget_height;
    auto scale = static_cast<real_t>(1.0);
    auto offset_x = static_cast<real_t>(0.0);
    auto offset_y = static_cast<real_t>(0.0);

    if (widget_aspect > svg_aspect) {
      scale = hover->widget_height / kHeight;
      offset_x = (hover->widget_width - kWidth * scale) / static_cast<real_t>(2.0);
    } else {
      scale = hover->widget_width / kWidth;
      offset_y = (hover->widget_height - kHeight * scale) / static_cast<real_t>(2.0);
    }

    real_t const sp_x = (hover->mouse_x - offset_x) / scale;
    real_t const sp_y = (hover->mouse_y - offset_y) / scale;

    if (sp_x < px0 || sp_x > px1 || sp_y < py0 || sp_y > py1) {
      return;
    }

    auto [best_idx, best_label] = findNearestPoint(sp_x, sp_y);

    const auto &x_bins = datasets->front().hist->bins;
    if (x_bins.empty() || best_idx >= x_bins.size()) {
      return;
    }

    real_t const target_x = x_bins[best_idx];
    real_t sx_data = detail::mapValue(target_x, xScale.min, xScale.max, px0, px1);

    svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                       "stroke=\"{}\" stroke-width=\"1.5\" stroke-dasharray=\"4,4\"/>\n",
                       sx_data, py0, sx_data, py1, config->axisColor());

    auto snapped_sy_data = static_cast<real_t>(-1.0);
    auto const hover_values =
        collectHoverValuesAndDrawMarkers(best_idx, best_label, sx_data, snapped_sy_data);

    if (snapped_sy_data >= py0 && snapped_sy_data <= py1) {
      svg << std::format("  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                         "stroke=\"{}\" stroke-width=\"1.5\" stroke-dasharray=\"4,4\"/>\n",
                         px0, snapped_sy_data, sx_data, snapped_sy_data, config->axisColor());
    }
  }

  std::string getResult() {
    svg << "</svg>\n";
    return svg.str();
  }
};

} // namespace

std::string renderComparisonSvg(const std::vector<LabeledHistogram> &datasets,
                                const std::string &partial_key, const PlotConfig &config,
                                const HoverInfo &hover) {
  if (datasets.empty()) {
    return "";
  }
  SvgComparisonRenderer renderer(datasets, partial_key, config, hover);
  renderer.initializeLabelsAndLayout();
  renderer.computeGlobalRanges();
  if (!renderer.hasValidRanges()) {
    return renderer.renderNoComparisonData();
  }
  renderer.computeScales();
  renderer.writeHeaderAndDefs();
  renderer.drawGridAndAxes();

  renderer.svg << "  <g clip-path=\"url(#comparison-plot-clip)\">\n";
  renderer.drawAreaFills();
  renderer.drawPolylines();
  renderer.drawMarkers();
  renderer.drawReferenceLines();
  renderer.svg << "  </g>\n";

  renderer.drawLegend();
  renderer.drawTitlesAndLabels();
  renderer.drawHoverTooltip();
  return renderer.getResult();
}

} // namespace correlation::plotters
