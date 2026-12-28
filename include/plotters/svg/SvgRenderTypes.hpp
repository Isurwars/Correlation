/**
 * @file SvgRenderTypes.hpp
 * @brief Shared layout constants, value types, and viewport geometry for SVG histogram rendering.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "math/Precision.hpp"
#include "plotters/PlotTypes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <utility>
#include <vector>

namespace correlation::plotters::svg_detail {

using namespace detail;

// ============================================================================
// Layout Metrics & Constants
// ============================================================================
namespace layout {
inline constexpr real_t MARGIN_LEFT = static_cast<real_t>(100.0);
inline constexpr real_t MARGIN_RIGHT = static_cast<real_t>(40.0);
inline constexpr real_t MARGIN_TOP = static_cast<real_t>(50.0);
inline constexpr real_t MARGIN_BOTTOM = static_cast<real_t>(90.0);

inline constexpr real_t MINOR_TICK_LENGTH = static_cast<real_t>(4.0);
inline constexpr real_t MAJOR_TICK_LENGTH = static_cast<real_t>(8.0);
inline constexpr real_t Y_TICK_LABEL_OFFSET = static_cast<real_t>(15.0);
inline constexpr real_t Y_TICK_LABEL_Y_SHIFT = static_cast<real_t>(8.0);
inline constexpr real_t X_TICK_LABEL_OFFSET = static_cast<real_t>(25.0);
inline constexpr real_t X_AXIS_TITLE_OFFSET = static_cast<real_t>(70.0);
inline constexpr real_t Y_AXIS_TITLE_OFFSET = static_cast<real_t>(35.0);

inline constexpr real_t LEGEND_RIGHT_MARGIN = static_cast<real_t>(15.0);
inline constexpr real_t LEGEND_TOP_MARGIN = static_cast<real_t>(25.0);
inline constexpr real_t LEGEND_LINE_RIGHT_PAD = static_cast<real_t>(10.0);
inline constexpr real_t LEGEND_LINE_LEFT_PAD = static_cast<real_t>(40.0);
inline constexpr real_t LEGEND_TEXT_PAD = static_cast<real_t>(45.0);
inline constexpr real_t LEGEND_TOTAL_STEP = static_cast<real_t>(26.0);
inline constexpr real_t LEGEND_HEADER_STEP = static_cast<real_t>(22.0);
inline constexpr real_t LEGEND_ITEM_STEP = static_cast<real_t>(24.0);

inline constexpr real_t SCORE_EPSILON = static_cast<real_t>(1e-12);
inline constexpr std::size_t DEFAULT_PARTIALS_LIMIT = 10;
inline constexpr std::size_t DEFAULT_BUFFER_CAPACITY = 32768;
} // namespace layout

// ============================================================================
// Value Types & Render Context
// ============================================================================

/**
 * @struct RenderContext
 * @brief Aggregate of non-owning pointers passed across pipeline stages.
 */
struct RenderContext {
  const correlation::analysis::Histogram *hist{nullptr};
  const PlotConfig *config{nullptr};
  const HoverInfo *hover{nullptr};
  const std::map<std::string, real_t> *weights{nullptr};
  const std::map<std::string, bool> *curve_visibility{nullptr};
  const std::map<std::string, std::string> *custom_colors{nullptr};
};

/**
 * @struct RenderSeries
 * @brief Processed single curve series with assigned styling color.
 */
struct RenderSeries {
  std::string key;
  std::vector<real_t> values;
  std::vector<real_t> std_devs;
  std::vector<real_t> lower_band;
  std::vector<real_t> upper_band;
  std::string color;
  real_t stroke_width{0.0};
  real_t opacity{1.0};
  bool is_faded{false};
  bool is_accented{false};
};

/**
 * @struct PeakCallout
 * @brief Formatted peak annotation ready for visual projection.
 */
struct PeakCallout {
  std::string label;
  real_t x{0.0};
  real_t y{0.0};
};

/**
 * @struct CanvasViewport
 * @brief Encapsulates SVG dimension bounds and coordinate projection math.
 */
struct CanvasViewport {
  real_t width{0.0};
  real_t height{0.0};
  real_t px0{0.0};
  real_t px1{0.0};
  real_t py0{0.0};
  real_t py1{0.0};
  bool y_log_scale{false};

  static CanvasViewport create(const PlotConfig &config) noexcept {
    const real_t canvas_w = config.effectiveWidth();
    const real_t canvas_h = config.effectiveHeight();
    return CanvasViewport{
        .width = canvas_w,
        .height = canvas_h,
        .px0 = layout::MARGIN_LEFT,
        .px1 = canvas_w - layout::MARGIN_RIGHT,
        .py0 = layout::MARGIN_TOP,
        .py1 = canvas_h - layout::MARGIN_BOTTOM,
        .y_log_scale = config.y_log_scale,
    };
  }

  [[nodiscard]] constexpr real_t plotWidth() const noexcept { return px1 - px0; }
  [[nodiscard]] constexpr real_t plotHeight() const noexcept { return py1 - py0; }

  [[nodiscard]] real_t mapX(real_t val, const detail::NiceScale &x_scale) const noexcept {
    return mapValue(val, x_scale.min, x_scale.max, px0, px1);
  }

  [[nodiscard]] real_t mapY(real_t val, const detail::NiceScale &y_scale) const noexcept {
    if (y_log_scale) {
      constexpr auto K_FLOOR = static_cast<real_t>(1e-4);
      const real_t log_val = std::log10(std::max(val, K_FLOOR));
      const real_t log_min = std::log10(std::max(y_scale.min, K_FLOOR));
      const real_t log_max = std::log10(std::max(y_scale.max, K_FLOOR));
      const real_t denom = (log_max > log_min) ? (log_max - log_min) : static_cast<real_t>(1.0);
      return py1 - ((log_val - log_min) / denom) * (py1 - py0);
    }
    return mapValue(val, y_scale.min, y_scale.max, py1, py0);
  }

  [[nodiscard]] bool containsPixel(real_t pixel_x, real_t pixel_y) const noexcept {
    return (pixel_x >= px0 && pixel_x <= px1 && pixel_y >= py0 && pixel_y <= py1);
  }
};

struct NearestPointHit {
  std::size_t index{0};
  std::string key;
  real_t data_x{0.0};
  real_t data_y{0.0};
  real_t screen_x{0.0};
  real_t screen_y{0.0};
  std::string label;
  std::string color;
  real_t dist_sq{0.0};
};

[[nodiscard]] std::vector<RenderSeries> filterSeries(const RenderContext &ctx);

[[nodiscard]] std::pair<detail::NiceScale, detail::NiceScale>
computeScales(std::span<const real_t> x_coords, std::span<const RenderSeries> series,
              const PlotConfig &config, bool is_vdos);

[[nodiscard]] std::vector<PeakCallout> detectPeaks(std::span<const real_t> x_coords,
                                                   std::span<const RenderSeries> series,
                                                   const std::string &x_label);

[[nodiscard]] std::optional<NearestPointHit>
findNearestPoint(real_t mouse_sx, real_t mouse_sy, const CanvasViewport &viewport,
                 std::span<const real_t> x_coords, std::span<const RenderSeries> series,
                 const detail::NiceScale &x_scale, const detail::NiceScale &y_scale);

} // namespace correlation::plotters::svg_detail
