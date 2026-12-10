/**
 * @file SvgEmitter.hpp
 * @brief Internal SVG markup emitter class for histogram rendering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "plotters/svg/SvgRenderTypes.hpp"

#include <cstddef>
#include <span>
#include <string>
#include <string_view>

namespace correlation::plotters::svg_detail {

class SvgEmitter {
public:
  explicit SvgEmitter(std::size_t capacity = layout::DEFAULT_BUFFER_CAPACITY) {
    buffer_.reserve(capacity);
  }

  void emitDefsAndHeader(const CanvasViewport &viewport, const PlotConfig &config,
                         std::span<const RenderSeries> series);
  void emitGridAndAxes(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                       const detail::NiceScale &y_scale, const PlotConfig &config);
  void emitEmphasisLines(const CanvasViewport &viewport, const detail::NiceScale &y_scale,
                         std::string_view title, const PlotConfig &config);
  void emitVarianceBands(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                         std::span<const RenderSeries> series, const detail::NiceScale &x_scale,
                         const detail::NiceScale &y_scale, const PlotConfig &config);
  void emitAreaFills(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                     std::span<const RenderSeries> series, const detail::NiceScale &x_scale,
                     const detail::NiceScale &y_scale, const PlotConfig &config);
  void emitPolylines(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                     std::span<const RenderSeries> series, const detail::NiceScale &x_scale,
                     const detail::NiceScale &y_scale, const PlotConfig &config);
  void emitMarkers(const CanvasViewport &viewport, std::span<const real_t> x_coords,
                   std::span<const RenderSeries> series, const detail::NiceScale &x_scale,
                   const detail::NiceScale &y_scale, const PlotConfig &config);
  void emitReferenceLines(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                          const detail::NiceScale &y_scale, const PlotConfig &config);
  void emitPeakCallouts(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                        const detail::NiceScale &y_scale, std::span<const PeakCallout> peaks,
                        const PlotConfig &config);
  void emitLegend(const CanvasViewport &viewport, std::span<const RenderSeries> series,
                  const PlotConfig &config);
  void emitTitlesAndLabels(const CanvasViewport &viewport, const std::string &x_label,
                           const std::string &y_label, const PlotConfig &config);
  void emitHover(const CanvasViewport &viewport, const HoverInfo &hover,
                 std::span<const real_t> x_coords, std::span<const RenderSeries> series,
                 const detail::NiceScale &x_scale, const detail::NiceScale &y_scale,
                 const PlotConfig &config);
  void appendRaw(std::string_view str) { buffer_.append(str); }
  [[nodiscard]] std::string finalize() {
    buffer_.append("</svg>\n");
    return std::move(buffer_);
  }

private:
  std::string buffer_;

  void emitYTicks(const CanvasViewport &viewport, const detail::NiceScale &y_scale,
                  const PlotConfig &config);
  void emitXTicks(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                  const PlotConfig &config);
  void emitMinorYTicks(const CanvasViewport &viewport, const detail::NiceScale &y_scale,
                       const PlotConfig &config, real_t subs);
  void emitMinorXTicks(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                       const PlotConfig &config, real_t subs);
  void emitMinorTicks(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                      const detail::NiceScale &y_scale, const PlotConfig &config);
};

} // namespace correlation::plotters::svg_detail
