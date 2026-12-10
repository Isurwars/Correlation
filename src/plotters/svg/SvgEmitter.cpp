/**
 * @file SvgEmitter.cpp
 * @brief Core SVG element emitters (header, curves, markers, legend, peaks, hover) for histograms.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "plotters/svg/SvgEmitter.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <numbers>
#include <span>
#include <string>
#include <string_view>

namespace correlation::plotters::svg_detail {

void SvgEmitter::emitDefsAndHeader(const CanvasViewport &viewport, const PlotConfig &config,
                                   std::span<const RenderSeries> series) {
  std::format_to(
      std::back_inserter(buffer_),
      "<svg width='{:.0f}' height='{:.0f}' xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {} {}\" "
      "shape-rendering=\"geometricPrecision\" text-rendering=\"geometricPrecision\">\n"
      "  <defs>\n"
      "    <filter id=\"tooltip-shadow\" x=\"-10%\" y=\"-10%\" width=\"120%\" height=\"120%\">\n"
      "      <feDropShadow dx=\"2\" dy=\"4\" stdDeviation=\"4\" flood-color=\"#000000\" flood-opacity=\"0.15\"/>\n"
      "    </filter>\n",
      viewport.width, viewport.height, viewport.width, viewport.height);

  for (std::size_t i = 0; i < series.size(); ++i) {
    std::format_to(
        std::back_inserter(buffer_),
        "    <linearGradient id=\"area-grad-{}\" x1=\"0%\" y1=\"0%\" x2=\"0%\" y2=\"100%\">\n"
        "      <stop offset=\"0%\" stop-color=\"{}\" stop-opacity=\"0.35\"/>\n"
        "      <stop offset=\"100%\" stop-color=\"{}\" stop-opacity=\"0.0\"/>\n"
        "    </linearGradient>\n",
        i, series[i].color, series[i].color);
  }

  std::format_to(
      std::back_inserter(buffer_),
      "    <clipPath id=\"plot-area-clip\"><rect x=\"{:.1f}\" y=\"{:.1f}\" width=\"{:.1f}\" "
      "height=\"{:.1f}\"/></clipPath>\n"
      "  </defs>\n"
      "  <rect width=\"100%\" height=\"100%\" fill=\"{}\" rx=\"6\"/>\n",
      viewport.px0, viewport.py0, viewport.plotWidth(), viewport.plotHeight(), config.bgColor());
}

void SvgEmitter::emitGridAndAxes(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                                 const detail::NiceScale &y_scale, const PlotConfig &config) {
  buffer_.append("  <!-- Grid & Ticks -->\n");
  emitYTicks(viewport, y_scale, config);
  emitXTicks(viewport, x_scale, config);
  emitMinorTicks(viewport, x_scale, y_scale, config);

  std::format_to(std::back_inserter(buffer_),
                 "  <rect x=\"{:.1f}\" y=\"{:.1f}\" width=\"{:.1f}\" height=\"{:.1f}\" "
                 "fill=\"none\" stroke=\"{}\" stroke-width=\"1.5\"/>\n",
                 viewport.px0, viewport.py0, viewport.plotWidth(), viewport.plotHeight(),
                 config.axisColor());
}

void SvgEmitter::emitEmphasisLines(const CanvasViewport &viewport, const detail::NiceScale &y_scale,
                                   std::string_view title, const PlotConfig &config) {
  std::vector<real_t> emphasis_values;
  if (title.contains("g(r)")) {
    emphasis_values.push_back(static_cast<real_t>(1.0));
  } else if (title.contains("G(r)")) {
    emphasis_values.push_back(static_cast<real_t>(0.0));
  } else if (title.contains("S(Q)") || title.contains("S(q)")) {
    emphasis_values.push_back(static_cast<real_t>(0.0));
    emphasis_values.push_back(static_cast<real_t>(1.0));
  }

  for (const real_t focus_y : emphasis_values) {
    if (focus_y >= y_scale.min && focus_y <= y_scale.max) {
      const real_t spy = viewport.mapY(focus_y, y_scale);
      const std::string_view extra =
          (std::abs(focus_y - static_cast<real_t>(1.0)) < static_cast<real_t>(1e-6))
              ? " stroke-dasharray=\"5,5\""
              : "";
      std::format_to(std::back_inserter(buffer_),
                     "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                     "stroke=\"{}\" stroke-width=\"1.8\"{}/>\n",
                     viewport.px0, spy, viewport.px1, spy, config.axisColor(), extra);
    }
  }
}

void SvgEmitter::emitVarianceBands(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                                   std::span<const RenderSeries> series,
                                   const detail::NiceScale &x_scale,
                                   const detail::NiceScale &y_scale, const PlotConfig &config) {
  if (!config.show_variance_band || x_coords.empty()) {
    return;
  }
  for (const auto &series_item : series) {
    if (series_item.is_faded || series_item.std_devs.empty()) {
      continue;
    }
    const std::size_t num_points =
        std::min({x_coords.size(), series_item.values.size(), series_item.std_devs.size()});
    if (num_points <= 1) {
      continue;
    }

    std::format_to(std::back_inserter(buffer_),
                   R"(  <polygon fill="{}" fill-opacity="0.22" stroke="none" points=")",
                   series_item.color);

    // Upper envelope (left to right)
    for (std::size_t pt = 0; pt < num_points; ++pt) {
      const real_t screen_x = viewport.mapX(x_coords[pt], x_scale);
      const real_t upper_val = series_item.values[pt] + series_item.std_devs[pt];
      const real_t screen_y = viewport.mapY(upper_val, y_scale);
      std::format_to(std::back_inserter(buffer_), "{:.2f},{:.2f} ", screen_x, screen_y);
    }

    // Lower envelope (right to left)
    for (std::size_t idx = num_points; idx > 0; --idx) {
      const std::size_t pt_idx = idx - 1;
      const real_t screen_x = viewport.mapX(x_coords[pt_idx], x_scale);
      real_t lower_val = series_item.values[pt_idx] - series_item.std_devs[pt_idx];
      if (config.y_log_scale) {
        lower_val = std::max(lower_val, y_scale.min);
      }
      const real_t screen_y = viewport.mapY(lower_val, y_scale);
      std::format_to(std::back_inserter(buffer_), "{:.2f},{:.2f} ", screen_x, screen_y);
    }

    buffer_.append("\" />\n");
  }
}

void SvgEmitter::emitAreaFills(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                               std::span<const RenderSeries> series,
                               const detail::NiceScale &x_scale, const detail::NiceScale &y_scale,
                               const PlotConfig &config) {
  if (!config.fill_area || x_coords.empty()) {
    return;
  }
  for (std::size_t i = 0; i < series.size(); ++i) {
    const auto &series_item = series[i];
    if (series_item.is_faded) {
      continue;
    }
    const std::size_t num_points = std::min(x_coords.size(), series_item.values.size());
    if (num_points <= 1) {
      continue;
    }

    std::format_to(std::back_inserter(buffer_),
                   "  <polygon fill=\"url(#area-grad-{})\" stroke=\"none\" points=\"", i);
    const real_t sx_start = viewport.mapX(x_coords.front(), x_scale);
    std::format_to(std::back_inserter(buffer_), "{:.2f},{:.2f} ", sx_start, viewport.py1);

    for (std::size_t pt = 0; pt < num_points; ++pt) {
      const real_t screen_x = viewport.mapX(x_coords[pt], x_scale);
      const real_t screen_y = viewport.mapY(series_item.values[pt], y_scale);
      const real_t sy_clamped = std::min(screen_y, viewport.py1);
      std::format_to(std::back_inserter(buffer_), "{:.2f},{:.2f} ", screen_x, sy_clamped);
    }

    const real_t sx_end = viewport.mapX(x_coords[num_points - 1], x_scale);
    std::format_to(std::back_inserter(buffer_), "{:.2f},{:.2f}\" />\n", sx_end, viewport.py1);
  }
}

void SvgEmitter::emitPolylines(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                               std::span<const RenderSeries> series,
                               const detail::NiceScale &x_scale, const detail::NiceScale &y_scale,
                               const PlotConfig &config) {
  if (x_coords.empty()) {
    return;
  }
  std::string total_svg;

  for (const auto &series_item : series) {
    const real_t stroke_w = (series_item.stroke_width > static_cast<real_t>(0.0))
                                ? series_item.stroke_width
                                : config.line_width;
    std::string line_svg;
    if (series_item.opacity < static_cast<real_t>(0.99)) {
      line_svg = std::format(
          R"(  <polyline fill="none" stroke="{}" stroke-width="{:.1f}" opacity="{:.2f}" stroke-linejoin="round" points=")",
          series_item.color, stroke_w, series_item.opacity);
    } else {
      line_svg = std::format(
          R"(  <polyline fill="none" stroke="{}" stroke-width="{:.1f}" stroke-linejoin="round" points=")",
          series_item.color, stroke_w);
    }
    const std::size_t num_points = std::min(x_coords.size(), series_item.values.size());
    for (std::size_t pt = 0; pt < num_points; ++pt) {
      const real_t screen_x = viewport.mapX(x_coords[pt], x_scale);
      const real_t screen_y = viewport.mapY(series_item.values[pt], y_scale);
      line_svg += std::format("{:.2f},{:.2f} ", screen_x, screen_y);
    }
    line_svg += "\" />\n";

    if (series_item.key == "Total" || series_item.is_accented) {
      total_svg = std::move(line_svg);
    } else {
      buffer_.append(line_svg);
    }
  }

  if (!total_svg.empty()) {
    buffer_.append(total_svg);
  }
}

void SvgEmitter::emitMarkers(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                             std::span<const RenderSeries> series, const detail::NiceScale &x_scale,
                             const detail::NiceScale &y_scale, const PlotConfig &config) {
  if (!config.show_markers || x_coords.empty()) {
    return;
  }
  for (const auto &series_item : series) {
    if (series_item.is_faded) {
      continue;
    }
    const std::size_t num_points = std::min(x_coords.size(), series_item.values.size());
    for (std::size_t pt = 0; pt < num_points; ++pt) {
      const real_t screen_x = viewport.mapX(x_coords[pt], x_scale);
      const real_t screen_y = viewport.mapY(series_item.values[pt], y_scale);
      std::format_to(std::back_inserter(buffer_),
                     "  <circle cx=\"{:.1f}\" cy=\"{:.1f}\" r=\"{:.1f}\" fill=\"{}\" "
                     "stroke=\"none\"/>\n",
                     screen_x, screen_y, config.marker_size, series_item.color);
    }
  }
}

void SvgEmitter::emitReferenceLines(const CanvasViewport &viewport,
                                    const detail::NiceScale &x_scale,
                                    const detail::NiceScale &y_scale, const PlotConfig &config) {
  if (config.reference_lines.empty()) {
    return;
  }
  for (const auto &ref : config.reference_lines) {
    const std::string_view color =
        ref.color_hex.empty() ? config.axisColor() : std::string_view(ref.color_hex);
    if (ref.is_vertical) {
      if (ref.value >= x_scale.min && ref.value <= x_scale.max) {
        const real_t spx = viewport.mapX(ref.value, x_scale);
        std::format_to(std::back_inserter(buffer_),
                       "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                       "stroke=\"{}\" stroke-width=\"1.8\" stroke-dasharray=\"4,4\"/>\n",
                       spx, viewport.py0, spx, viewport.py1, color);
        if (!ref.label.empty()) {
          buffer_.append(renderTextAsPath(ref.label, spx + static_cast<real_t>(5.0),
                                          viewport.py0 + static_cast<real_t>(18.0),
                                          static_cast<real_t>(16.0) * config.font_scale,
                                          TextAnchor::Start, color, config.use_native_text));
        }
      }
    } else {
      if (ref.value >= y_scale.min && ref.value <= y_scale.max) {
        const real_t spy = viewport.mapY(ref.value, y_scale);
        std::format_to(std::back_inserter(buffer_),
                       "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                       "stroke=\"{}\" stroke-width=\"1.8\" stroke-dasharray=\"4,4\"/>\n",
                       viewport.px0, spy, viewport.px1, spy, color);
        if (!ref.label.empty()) {
          buffer_.append(renderTextAsPath(ref.label, viewport.px0 + static_cast<real_t>(8.0),
                                          spy - static_cast<real_t>(5.0),
                                          static_cast<real_t>(16.0) * config.font_scale,
                                          TextAnchor::Start, color, config.use_native_text));
        }
      }
    }
  }
}

void SvgEmitter::emitPeakCallouts(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                                  const detail::NiceScale &y_scale,
                                  std::span<const PeakCallout> peaks, const PlotConfig &config) {
  if (!config.show_peak_callouts || peaks.empty()) {
    return;
  }
  for (const auto &peak : peaks) {
    const real_t screen_x = viewport.mapX(peak.x, x_scale);
    const real_t screen_y = viewport.mapY(peak.y, y_scale);
    if (!viewport.containsPixel(screen_x, screen_y)) {
      continue;
    }

    std::format_to(std::back_inserter(buffer_),
                   "  <polygon points=\"{:.1f},{:.1f} {:.1f},{:.1f} {:.1f},{:.1f} {:.1f},{:.1f}\" "
                   "fill=\"#ffffff\" stroke=\"#70b0ff\" stroke-width=\"2.0\"/>\n",
                   screen_x, screen_y - static_cast<real_t>(6.0),
                   screen_x + static_cast<real_t>(6.0), screen_y, screen_x,
                   screen_y + static_cast<real_t>(6.0), screen_x - static_cast<real_t>(6.0),
                   screen_y);

    const std::string text = std::format("{} {:.2f} ({:.2f})", peak.label, peak.x, peak.y);
    const real_t badge_y =
        std::max(viewport.py0 + static_cast<real_t>(20.0), screen_y - static_cast<real_t>(18.0));

    std::format_to(std::back_inserter(buffer_),
                   "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                   "stroke=\"#70b0ff\" stroke-width=\"1.0\" stroke-dasharray=\"2,2\"/>\n",
                   screen_x, screen_y - static_cast<real_t>(6.0), screen_x,
                   badge_y + static_cast<real_t>(6.0));
    buffer_.append(renderTextAsPath(
        text, screen_x, badge_y, static_cast<real_t>(16.0) * config.font_scale, TextAnchor::Middle,
        (config.theme == PlotConfig::Theme::Light) ? "#0072b2" : "#70b0ff",
        config.use_native_text));
  }
}

void SvgEmitter::emitLegend(const CanvasViewport &viewport, std::span<const RenderSeries> series,
                            const PlotConfig &config) {
  if (!config.show_legend || series.empty()) {
    return;
  }
  const real_t legend_x = viewport.px1 - layout::LEGEND_RIGHT_MARGIN;
  real_t legend_y = viewport.py0 + layout::LEGEND_TOP_MARGIN;

  // 1. Accented / Total entry
  const auto accented_it = std::ranges::find_if(
      series, [](const auto &item) { return item.key == "Total" || item.is_accented; });
  if (accented_it != series.end()) {
    std::format_to(std::back_inserter(buffer_),
                   "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                   "stroke=\"{}\" stroke-width=\"4.0\"/>\n",
                   legend_x - layout::LEGEND_LINE_LEFT_PAD, legend_y,
                   legend_x - layout::LEGEND_LINE_RIGHT_PAD, legend_y, accented_it->color);
    buffer_.append(renderTextAsPath(accented_it->key, legend_x - layout::LEGEND_TEXT_PAD,
                                    legend_y + static_cast<real_t>(6.0),
                                    static_cast<real_t>(20.0) * config.font_scale, TextAnchor::End,
                                    config.textColor(), config.use_native_text));
    legend_y += layout::LEGEND_TOTAL_STEP;
  }

  // 2. Partials and per-frame entries
  const bool has_other_items = std::ranges::any_of(
      series, [](const auto &item) { return item.key != "Total" && !item.is_accented; });
  if (!has_other_items) {
    return;
  }

  const bool has_real_partials = std::ranges::any_of(series, [](const auto &item) {
    return item.key != "Total" && !item.is_accented && !item.is_faded;
  });

  if (has_real_partials) {
    buffer_.append(renderTextAsPath(
        "Partials:", legend_x - layout::LEGEND_LINE_RIGHT_PAD, legend_y + static_cast<real_t>(4.0),
        static_cast<real_t>(16.0) * config.font_scale, TextAnchor::End,
        (config.theme == PlotConfig::Theme::Light) ? "#555555" : "#cbd5e1",
        config.use_native_text));
    legend_y += layout::LEGEND_HEADER_STEP;
  }

  for (const auto &series_item : series) {
    if (series_item.key == "Total" || series_item.is_accented) {
      continue;
    }
    const real_t line_w = (series_item.stroke_width > static_cast<real_t>(0.0))
                              ? series_item.stroke_width
                              : static_cast<real_t>(3.0);
    if (series_item.opacity < static_cast<real_t>(0.99)) {
      std::format_to(std::back_inserter(buffer_),
                     "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                     "stroke=\"{}\" stroke-width=\"{:.1f}\" opacity=\"{:.2f}\"/>\n",
                     legend_x - layout::LEGEND_LINE_LEFT_PAD, legend_y,
                     legend_x - layout::LEGEND_LINE_RIGHT_PAD, legend_y, series_item.color, line_w,
                     series_item.opacity);
    } else {
      std::format_to(std::back_inserter(buffer_),
                     "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                     "stroke=\"{}\" stroke-width=\"{:.1f}\"/>\n",
                     legend_x - layout::LEGEND_LINE_LEFT_PAD, legend_y,
                     legend_x - layout::LEGEND_LINE_RIGHT_PAD, legend_y, series_item.color, line_w);
    }
    buffer_.append(renderTextAsPath(series_item.key, legend_x - layout::LEGEND_TEXT_PAD,
                                    legend_y + static_cast<real_t>(5.0),
                                    static_cast<real_t>(18.0) * config.font_scale, TextAnchor::End,
                                    config.textColor(), config.use_native_text));
    legend_y += layout::LEGEND_ITEM_STEP;
  }
}

void SvgEmitter::emitTitlesAndLabels(const CanvasViewport &viewport, const std::string &x_label,
                                     const std::string &y_label, const PlotConfig &config) {
  buffer_.append(renderTextAsPath(x_label, (viewport.px0 + viewport.px1) / static_cast<real_t>(2.0),
                                  viewport.py1 + layout::X_AXIS_TITLE_OFFSET,
                                  static_cast<real_t>(32.0) * config.font_scale, TextAnchor::Middle,
                                  config.textColor(), config.use_native_text));

  std::format_to(
      std::back_inserter(buffer_), "  <g transform=\"translate({:.1f}, {:.1f}) rotate(-90)\">\n",
      layout::Y_AXIS_TITLE_OFFSET, (viewport.py0 + viewport.py1) / static_cast<real_t>(2.0));
  buffer_.append(renderTextAsPath(y_label, static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                                  static_cast<real_t>(32.0) * config.font_scale, TextAnchor::Middle,
                                  config.textColor(), config.use_native_text));
  buffer_.append("  </g>\n");
}

void SvgEmitter::emitHover(const CanvasViewport &viewport, const HoverInfo &hover,
                           std::span<const real_t> x_coords, std::span<const RenderSeries> series,
                           const detail::NiceScale &x_scale, const detail::NiceScale &y_scale,
                           const PlotConfig &config) {
  if (!hover.active || hover.widget_width <= static_cast<real_t>(0.0) ||
      hover.widget_height <= static_cast<real_t>(0.0) || x_coords.empty()) {
    return;
  }

  const real_t svg_aspect = viewport.width / viewport.height;
  const real_t widget_aspect = hover.widget_width / hover.widget_height;
  real_t scale = 1.0;
  real_t offset_x = 0.0;
  real_t offset_y = 0.0;

  if (widget_aspect > svg_aspect) {
    scale = hover.widget_height / viewport.height;
    offset_x = (hover.widget_width - viewport.width * scale) / static_cast<real_t>(2.0);
  } else {
    scale = hover.widget_width / viewport.width;
    offset_y = (hover.widget_height - viewport.height * scale) / static_cast<real_t>(2.0);
  }

  const real_t mouse_sx = (hover.mouse_x - offset_x) / scale;
  const real_t mouse_sy = (hover.mouse_y - offset_y) / scale;

  if (!viewport.containsPixel(mouse_sx, mouse_sy)) {
    return;
  }

  const auto hit =
      findNearestPoint(mouse_sx, mouse_sy, viewport, x_coords, series, x_scale, y_scale);
  if (!hit) {
    return;
  }

  const std::size_t idx = hit->index;
  const real_t sx_data = viewport.mapX(x_coords[idx], x_scale);

  std::format_to(std::back_inserter(buffer_),
                 "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                 "stroke=\"{}\" stroke-width=\"1.5\" stroke-dasharray=\"4,4\"/>\n",
                 sx_data, viewport.py0, sx_data, viewport.py1, config.axisColor());

  auto snapped_sy_data = static_cast<real_t>(-1.0);
  for (const auto &series_item : series) {
    if (idx < series_item.values.size()) {
      const real_t sy_data = viewport.mapY(series_item.values[idx], y_scale);
      if (series_item.key == hit->key) {
        snapped_sy_data = sy_data;
      }
      std::format_to(
          std::back_inserter(buffer_),
          "  <circle cx=\"{:.1f}\" cy=\"{:.1f}\" r=\"6\" fill=\"{}\" stroke=\"{}\" stroke-width=\"2\"/>\n",
          sx_data, sy_data, series_item.color, config.bgColor());
    }
  }

  if (snapped_sy_data >= viewport.py0 && snapped_sy_data <= viewport.py1) {
    std::format_to(std::back_inserter(buffer_),
                   "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                   "stroke=\"{}\" stroke-width=\"1.5\" stroke-dasharray=\"4,4\"/>\n",
                   viewport.px0, snapped_sy_data, sx_data, snapped_sy_data, config.axisColor());
  }
}

} // namespace correlation::plotters::svg_detail
