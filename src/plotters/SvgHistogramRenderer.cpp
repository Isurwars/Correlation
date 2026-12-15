/**
 * @file SvgHistogramRenderer.cpp
 * @brief Public entry point for rendering histograms as SVG documents.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "plotters/SvgHistogramRenderer.hpp"
#include "plotters/svg/SvgEmitter.hpp"
#include "plotters/svg/SvgRenderTypes.hpp"

#include <string>

namespace correlation::plotters {

using namespace svg_detail;

namespace {

[[nodiscard]] std::string renderNoDataPlaceholder(const CanvasViewport &viewport,
                                                  const PlotConfig &config) {
  if (config.use_native_text) {
    return std::format(
        "<svg width='{0:.0f}' height='{1:.0f}' xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {0:.0f} {1:.0f}\">"
        "<rect width=\"100%\" height=\"100%\" fill=\"{2}\"/>"
        "<text x=\"{3:.1f}\" y=\"{4:.1f}\" font-family=\"'Outfit', 'Plus Jakarta Sans', 'Inter', 'Roboto', 'Helvetica Neue', "
        "sans-serif\" font-size=\"{5:.1f}\" text-anchor=\"middle\" fill=\"{6}\">No data available</text></svg>",
        viewport.width, viewport.height, config.bgColor(),
        viewport.width / static_cast<real_t>(2.0),
        viewport.height / static_cast<real_t>(2.0) + static_cast<real_t>(8.0),
        static_cast<real_t>(24.0) * config.font_scale, config.textColor());
  }

  const std::string no_data_path = Roboto::instance().render(TextRenderParameters{
      .text = "No data available",
      .start_x = viewport.width / static_cast<real_t>(2.0),
      .start_y = viewport.height / static_cast<real_t>(2.0) + static_cast<real_t>(8.0),
      .font_size = static_cast<real_t>(24.0) * config.font_scale,
      .anchor = "middle",
  });

  return std::format(
      "<svg width='{0:.0f}' height='{1:.0f}' xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 {0:.0f} {1:.0f}\">"
      "<rect width=\"100%\" height=\"100%\" fill=\"{2}\"/>"
      "<path d=\"{3}\" fill=\"{4}\" fill-rule=\"evenodd\" stroke=\"none\"/></svg>",
      viewport.width, viewport.height, config.bgColor(), no_data_path, config.textColor());
}

[[nodiscard]] std::pair<std::string, std::string>
formatAxisLabels(const correlation::analysis::Histogram &hist) {
  std::string x_label = hist.x_label.empty() ? "x" : hist.x_label;
  std::string y_label = hist.y_label.empty() ? "y" : hist.y_label;

  if (!hist.x_unit.empty()) {
    x_label += std::format(" ({})", hist.x_unit);
  }
  if (!hist.y_unit.empty() && hist.y_unit != y_label) {
    std::string y_unit = hist.y_unit;
    if (y_unit == "Å^-1") {
      y_unit = "Å⁻¹";
    }
    y_label += std::format(" ({})", y_unit);
  }
  return {x_label, y_label};
}

// ============================================================================
// Public Entry Point
// ============================================================================
} // namespace

std::string renderHistogramAsSvg(const correlation::analysis::Histogram &hist,
                                 const PlotConfig &config, const HoverInfo &hover,
                                 const std::map<std::string, real_t> &weights,
                                 const std::map<std::string, bool> &curve_visibility,
                                 const std::map<std::string, std::string> &custom_colors) {
  const RenderContext ctx{
      .hist = &hist,
      .config = &config,
      .hover = &hover,
      .weights = &weights,
      .curve_visibility = &curve_visibility,
      .custom_colors = &custom_colors,
  };

  const CanvasViewport viewport = CanvasViewport::create(config);

  // Stage 1: Filter & prepare series
  const std::vector<RenderSeries> series = svg_detail::filterSeries(ctx);
  if (hist.bins.empty() || series.empty()) {
    return renderNoDataPlaceholder(viewport, config);
  }

  // Stage 2: Analytics, scales & peak detection
  const bool is_vdos = hist.file_suffix == "_VDOS" || hist.file_suffix == "_VDOS_trans" ||
                       hist.title == "Vibrational Density of States" ||
                       hist.title == "Translational Density of States";
  const auto [x_scale, y_scale] = svg_detail::computeScales(hist.bins, series, config, is_vdos);
  const std::vector<PeakCallout> peaks = svg_detail::detectPeaks(hist.bins, series, hist.x_label);
  const auto [x_label, y_label] = formatAxisLabels(hist);
  const std::string_view title = hist.title.empty() ? "Histogram" : std::string_view(hist.title);

  // Stage 3 & 4: SVG Emission
  SvgEmitter emitter;
  emitter.emitDefsAndHeader(viewport, config, series);
  emitter.emitGridAndAxes(viewport, x_scale, y_scale, config);
  emitter.emitEmphasisLines(viewport, y_scale, title, config);

  emitter.appendRaw("  <g clip-path=\"url(#plot-area-clip)\">\n");
  emitter.emitVarianceBands(viewport, hist.bins, series, x_scale, y_scale, config);
  emitter.emitAreaFills(viewport, hist.bins, series, x_scale, y_scale, config);
  emitter.emitPolylines(viewport, hist.bins, series, x_scale, y_scale, config);
  emitter.emitMarkers(viewport, hist.bins, series, x_scale, y_scale, config);
  emitter.emitPeakCallouts(viewport, x_scale, y_scale, peaks, config);
  emitter.emitReferenceLines(viewport, x_scale, y_scale, config);
  emitter.appendRaw("  </g>\n");

  emitter.emitLegend(viewport, series, config);
  emitter.emitTitlesAndLabels(viewport, x_label, y_label, config);
  emitter.emitHover(viewport, hover, hist.bins, series, x_scale, y_scale, config);

  return emitter.finalize();
}

} // namespace correlation::plotters
