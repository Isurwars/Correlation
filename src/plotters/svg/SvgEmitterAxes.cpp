/**
 * @file SvgEmitterAxes.cpp
 * @brief Major and minor axis tick emitters for SVG histogram plots.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "plotters/svg/SvgEmitter.hpp"

#include <algorithm>
#include <cmath>
#include <format>
#include <string>

namespace correlation::plotters::svg_detail {

void SvgEmitter::emitYTicks(const CanvasViewport &viewport, const detail::NiceScale &y_scale,
                            const PlotConfig &config) {
  for (const real_t y_val : y_scale.ticks) {
    const real_t spy = viewport.mapY(y_val, y_scale);
    if (config.show_grid) {
      std::format_to(std::back_inserter(buffer_),
                     "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                     "stroke=\"{}\" stroke-width=\"0.8\" stroke-dasharray=\"3,3\"/>\n",
                     viewport.px0, spy, viewport.px1, spy, config.gridColor());
    }
    std::format_to(std::back_inserter(buffer_),
                   "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                   "stroke=\"{}\" stroke-width=\"1.5\"/>\n",
                   viewport.px0 - layout::MAJOR_TICK_LENGTH, spy, viewport.px0, spy,
                   config.axisColor());
    buffer_.append(renderTextAsPath(
        fmtScientific(y_val), viewport.px0 - layout::Y_TICK_LABEL_OFFSET,
        spy + layout::Y_TICK_LABEL_Y_SHIFT, static_cast<real_t>(23.0) * config.font_scale,
        TextAnchor::End, config.textColor(), config.use_native_text));
  }
}

void SvgEmitter::emitXTicks(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                            const PlotConfig &config) {
  for (const real_t x_val : x_scale.ticks) {
    const real_t spx = viewport.mapX(x_val, x_scale);
    if (config.show_grid) {
      std::format_to(std::back_inserter(buffer_),
                     "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                     "stroke=\"{}\" stroke-width=\"0.8\" stroke-dasharray=\"3,3\"/>\n",
                     spx, viewport.py0, spx, viewport.py1, config.gridColor());
    }
    std::format_to(std::back_inserter(buffer_),
                   "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                   "stroke=\"{}\" stroke-width=\"1.5\"/>\n",
                   spx, viewport.py1, spx, viewport.py1 + layout::MAJOR_TICK_LENGTH,
                   config.axisColor());
    buffer_.append(
        renderTextAsPath(fmtScientific(x_val), spx, viewport.py1 + layout::X_TICK_LABEL_OFFSET,
                         static_cast<real_t>(23.0) * config.font_scale, TextAnchor::Middle,
                         config.textColor(), config.use_native_text));
  }
}

void SvgEmitter::emitMinorYTicks(const CanvasViewport &viewport, const detail::NiceScale &y_scale,
                                 const PlotConfig &config, real_t subs) {
  if (y_scale.ticks.size() < 2) {
    return;
  }
  for (std::size_t i = 0; i < y_scale.ticks.size() - 1; ++i) {
    const real_t tick_start = y_scale.ticks[i];
    const real_t delta = (y_scale.ticks[i + 1] - tick_start) / subs;
    for (int sub_idx = 1; sub_idx < config.minor_subdivisions; ++sub_idx) {
      const real_t spy = viewport.mapY(tick_start + static_cast<real_t>(sub_idx) * delta, y_scale);
      if (spy >= viewport.py0 && spy <= viewport.py1) {
        if (config.show_minor_grid) {
          std::format_to(
              std::back_inserter(buffer_),
              "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
              "stroke=\"{}\" stroke-width=\"0.5\" stroke-dasharray=\"2,4\" opacity=\"0.5\"/>\n",
              viewport.px0, spy, viewport.px1, spy, config.gridColor());
        }
        std::format_to(std::back_inserter(buffer_),
                       "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                       "stroke=\"{}\" stroke-width=\"1.0\"/>\n",
                       viewport.px0 - layout::MINOR_TICK_LENGTH, spy, viewport.px0, spy,
                       config.axisColor());
      }
    }
  }
}

void SvgEmitter::emitMinorXTicks(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                                 const PlotConfig &config, real_t subs) {
  if (x_scale.ticks.size() < 2) {
    return;
  }
  for (std::size_t i = 0; i < x_scale.ticks.size() - 1; ++i) {
    const real_t tick_start = x_scale.ticks[i];
    const real_t delta = (x_scale.ticks[i + 1] - tick_start) / subs;
    for (int sub_idx = 1; sub_idx < config.minor_subdivisions; ++sub_idx) {
      const real_t spx = viewport.mapX(tick_start + static_cast<real_t>(sub_idx) * delta, x_scale);
      if (spx >= viewport.px0 && spx <= viewport.px1) {
        if (config.show_minor_grid) {
          std::format_to(
              std::back_inserter(buffer_),
              "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
              "stroke=\"{}\" stroke-width=\"0.5\" stroke-dasharray=\"2,4\" opacity=\"0.5\"/>\n",
              spx, viewport.py0, spx, viewport.py1, config.gridColor());
        }
        std::format_to(std::back_inserter(buffer_),
                       "  <line x1=\"{:.1f}\" y1=\"{:.1f}\" x2=\"{:.1f}\" y2=\"{:.1f}\" "
                       "stroke=\"{}\" stroke-width=\"1.0\"/>\n",
                       spx, viewport.py1, spx, viewport.py1 + layout::MINOR_TICK_LENGTH,
                       config.axisColor());
      }
    }
  }
}

void SvgEmitter::emitMinorTicks(const CanvasViewport &viewport, const detail::NiceScale &x_scale,
                                const detail::NiceScale &y_scale, const PlotConfig &config) {
  if (config.minor_subdivisions <= 1) {
    return;
  }
  const auto subs = static_cast<real_t>(config.minor_subdivisions);
  emitMinorYTicks(viewport, y_scale, config, subs);
  emitMinorXTicks(viewport, x_scale, config, subs);
}

} // namespace correlation::plotters::svg_detail
