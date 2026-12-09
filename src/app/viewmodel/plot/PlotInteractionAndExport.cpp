/**
 * @file PlotInteractionAndExport.cpp
 * @brief Interactive mouse hover, zoom/pan navigation, markers, curve toggles, and export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/formatters/PlotExportService.hpp"
#include "app/formatters/PlotSeriesManager.hpp"
#include "app/viewmodel/PlotController.hpp"
#include "app/viewmodel/PlotExportManager.hpp"
#include "app/viewmodel/PlotMarkerManager.hpp"
#include "app/viewmodel/PlotRenderPipeline.hpp"
#include "app/viewmodel/PlotViewportNavigator.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "app/viewmodel/plot/PlotInternalHelpers.hpp"
#include "plotters/SvgPlotter.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <vector>

namespace correlation::app {

using plot_detail::computeXScale;
using plot_detail::computeYScale;
using plot_detail::histogramKeyToMetric;

void PlotController::handleMouseMove(float mouse_x, float mouse_y, bool hover, float width,
                                     float height) {
  const bool actual_hover = hover;

  if (std::abs(mouse_x - last_mouse_x_) < 0.5F && std::abs(mouse_y - last_mouse_y_) < 0.5F &&
      actual_hover == mouse_hover_ && std::abs(width - last_plot_width_) < 1e-2F &&
      std::abs(height - last_plot_height_) < 1e-2F) {
    return;
  }

  last_mouse_x_ = mouse_x;
  last_mouse_y_ = mouse_y;
  mouse_hover_ = actual_hover;
  last_plot_width_ = width;
  last_plot_height_ = height;

  if (!actual_hover) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || !std::cmp_less(current_idx, available_plot_keys_.size())) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto geom = correlation::plotters::detail::getViewportGeometry(config);
  auto [svg_x, svg_y] =
      correlation::plotters::detail::screenToSvg(mouse_x, mouse_y, width, height, config);
  if (svg_x < geom.px0 || svg_x > geom.px1 || svg_y < geom.py0 || svg_y > geom.py1) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const auto x_scale = computeXScale(*hist, config);
  const auto y_scale = computeYScale(*hist, config);
  auto [d_x, d_y] = correlation::plotters::detail::screenToData(mouse_x, mouse_y, width, height,
                                                                config, x_scale, y_scale);
  window_.global<Plot2DState>().set_hover_coord_text(
      slint::SharedString(std::format("X: {:.4g}  Y: {:.4g}", d_x, d_y)));
  notifyRadialHover(name, d_x);
}

void PlotController::notifyRadialHover(std::string_view plot_name,
                                       std::optional<double> data_x) const {
  if (structure_3d_controller_ == nullptr) {
    return;
  }
  if (window_.get_preview_active_tab() != 2 || !data_x.has_value() || *data_x <= 0.0) {
    structure_3d_controller_->setRadialBrushDistance(std::nullopt);
    return;
  }
  const auto metric_opt = histogramKeyToMetric(plot_name);
  const bool is_radial = (metric_opt == correlation::analysis::DistributionMetric::RDF) ||
                         plot_name == "G_r" || plot_name == "J_r" || plot_name == "H_r" ||
                         plot_name == "g_r_unweighted";
  structure_3d_controller_->setRadialBrushDistance(is_radial ? data_x : std::nullopt);
}

void PlotController::handleSetCurveColor(int curve_id, const slint::SharedString &color_hex) {
  series_manager_.setCustomColor(curve_id, std::string(color_hex.data()));
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::updateCurveToggleItems(const correlation::analysis::Histogram *hist) {
  const auto active_config = buildPlotConfigFromUI();
  window_.global<Plot2DState>().set_curve_toggle_items(
      series_manager_.generateToggleItems(hist, active_config, dispatcher_.getAshcroftWeights()));
}

void PlotController::handleSavePlot() {
  const int index = window_.global<Plot2DState>().get_selected_plot_index();
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string name = available_plot_keys_[index];
  const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto pinned_runs = series_manager_.getPinnedRuns();
  const std::vector<PinnedRun> pinned_vec(pinned_runs.begin(), pinned_runs.end());

  export_manager_.exportPlotAsync(options_.output_file_base, name, hist, config, pinned_vec,
                                  dispatcher_.getAshcroftWeights(),
                                  [this](const std::string &status) {
                                    window_.set_analysis_status_text(slint::SharedString(status));
                                  });
}

void PlotController::handleCopyPlotToClipboard() {
  const int index = window_.global<Plot2DState>().get_selected_plot_index();
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string name = available_plot_keys_[index];
  const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto pinned_runs = series_manager_.getPinnedRuns();

  std::string svg_markup;
  if (pinned_runs.empty()) {
    svg_markup = correlation::plotters::renderHistogramAsSvg(
        *hist, config, correlation::plotters::HoverInfo(), dispatcher_.getAshcroftWeights(),
        series_manager_.getCurveVisibilityMap(), series_manager_.getCustomColors());
  } else {
    std::vector<correlation::plotters::LabeledHistogram> datasets;
    datasets.reserve(pinned_runs.size() + 1);
    datasets.push_back({.label = "Current", .hist = hist});
    for (const auto &pinned_run : pinned_runs) {
      const auto hist_it = pinned_run.histograms.find(name);
      if (hist_it != pinned_run.histograms.end()) {
        datasets.push_back({.label = pinned_run.label, .hist = &hist_it->second});
      }
    }
    const std::string key = PlotExportService::getComparisonKey(hist);
    svg_markup = correlation::plotters::renderComparisonSvg(datasets, key, config,
                                                            correlation::plotters::HoverInfo{});
  }

  if (!svg_markup.empty()) {
    window_.set_clipboard_payload(slint::SharedString(svg_markup));
    window_.invoke_copy_clipboard_to_system();
    window_.set_analysis_status_text("Plot SVG vector markup copied to clipboard.");
  }
}

void PlotController::handlePinRun() {
  const auto &hists = dispatcher_.getHistograms();
  if (hists.empty()) {
    return;
  }

  series_manager_.pinCurrentRun(hists);
  window_.global<Plot2DState>().set_pinned_runs_count(
      static_cast<int>(series_manager_.getPinnedRunsCount()));

  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleClearPinnedRuns() {
  series_manager_.clearPinnedRuns();
  window_.global<Plot2DState>().set_pinned_runs_count(0);

  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleToggleCurveVisibility(int curve_id, bool visible) {
  series_manager_.setCurveVisible(curve_id, visible);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleToggleAllCurves(bool visible) {
  series_manager_.setAllCurvesVisible(visible);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleFilterCurves(const slint::SharedString &filter_text) {
  series_manager_.setFilterText(std::string_view(filter_text.data(), filter_text.size()));
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0 && std::cmp_less(current_idx, available_plot_keys_.size())) {
    const std::string &name = available_plot_keys_[current_idx];
    const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
    if (hist != nullptr) {
      updateCurveToggleItems(hist);
    }
  }
}

void PlotController::handleInvertCurveVisibility() {
  series_manager_.invertCurveVisibility();
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleToggleDifferencePlot(bool show_difference) {
  series_manager_.setShowDifference(show_difference);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleZoomRect(float start_x, float start_y, float end_x, float end_y) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  viewport_navigator_.applyZoomRect(start_x, start_y, end_x, end_y, last_plot_width_,
                                    last_plot_height_, *hist, config);

  syncZoomLimitsToSettings(current_idx);
  window_.global<Plot2DState>().set_has_active_zoom(viewport_navigator_.hasActiveZoom());
  requestPlotUpdate(current_idx, true);
}

void PlotController::handlePan(float delta_x, float delta_y) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  viewport_navigator_.applyPan(delta_x, delta_y, last_mouse_x_, last_mouse_y_, last_plot_width_,
                               last_plot_height_, *hist, config);

  syncZoomLimitsToSettings(current_idx);
  window_.global<Plot2DState>().set_has_active_zoom(viewport_navigator_.hasActiveZoom());
  requestPlotUpdate(current_idx, true);
}

void PlotController::handleWheelZoom(float mouse_x, float mouse_y, float delta) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  viewport_navigator_.applyWheelZoom(mouse_x, mouse_y, delta, last_plot_width_, last_plot_height_,
                                     *hist, config);

  syncZoomLimitsToSettings(current_idx);
  window_.global<Plot2DState>().set_has_active_zoom(viewport_navigator_.hasActiveZoom());
  requestPlotUpdate(current_idx, true);
}

void PlotController::handleResetZoom() {
  viewport_navigator_.resetZoom();
  window_.global<Plot2DState>().set_has_active_zoom(false);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    auto &settings = metric_settings_[current_idx];
    settings.auto_x = true;
    settings.manual_x_min = std::nullopt;
    settings.manual_x_max = std::nullopt;
    settings.auto_y = true;
    settings.manual_y_min = std::nullopt;
    settings.manual_y_max = std::nullopt;
    syncMetricSettingsToUI(current_idx);
    syncSettingsTo3DHUD(current_idx, settings);
    pipeline_.invalidateCache();
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::syncZoomLimitsToSettings(int current_idx) {
  if (current_idx < 0) {
    return;
  }
  const auto limits = viewport_navigator_.limits();
  auto &settings = metric_settings_[current_idx];
  if (limits.x_min.has_value() || limits.x_max.has_value()) {
    settings.auto_x = false;
    settings.manual_x_min = limits.x_min;
    settings.manual_x_max = limits.x_max;
  }
  if (limits.y_min.has_value() || limits.y_max.has_value()) {
    settings.auto_y = false;
    settings.manual_y_min = limits.y_min;
    settings.manual_y_max = limits.y_max;
  }
  syncMetricSettingsToUI(current_idx);
  syncSettingsTo3DHUD(current_idx, settings);
}

void PlotController::handleAddMarkerAt(float click_x, float click_y, bool is_vertical) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto [d_x, d_y] = PlotViewportNavigator::screenToData(click_x, click_y, last_plot_width_,
                                                              last_plot_height_, *hist, config);

  const real_t val = is_vertical ? d_x : d_y;
  marker_manager_.addMarker(val, is_vertical);

  window_.global<Plot2DState>().set_markers_count(static_cast<int>(marker_manager_.markersCount()));
  requestPlotUpdate(current_idx, true);
}

void PlotController::handleAddMarker(bool is_vertical) {
  handleAddMarkerAt(last_mouse_x_, last_mouse_y_, is_vertical);
}

void PlotController::handleClearMarkers() {
  marker_manager_.clearMarkers();
  window_.global<Plot2DState>().set_markers_count(0);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

} // namespace correlation::app
