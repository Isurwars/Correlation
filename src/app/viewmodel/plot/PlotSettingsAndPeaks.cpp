/**
 * @file PlotSettingsAndPeaks.cpp
 * @brief Axis settings parsing/sync and 3D HUD metric sync for PlotController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/PlotController.hpp"
#include "app/viewmodel/PlotRenderPipeline.hpp"
#include "app/viewmodel/PlotViewportNavigator.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "app/viewmodel/plot/PlotInternalHelpers.hpp"

#include <algorithm>
#include <format>
#include <optional>
#include <string>
#include <string_view>
#include <utility>

namespace correlation::app {

using plot_detail::safeParse;

void PlotController::syncMetricSettingsToUI(int index) {
  if (index < 0) {
    return;
  }
  auto &settings = metric_settings_[index];
  ::PlotAxisSettings ui_settings;
  ui_settings.auto_x = settings.auto_x;
  ui_settings.x_min = settings.manual_x_min.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_x_min))
                          : slint::SharedString("");
  ui_settings.x_max = settings.manual_x_max.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_x_max))
                          : slint::SharedString("");
  ui_settings.auto_y = settings.auto_y;
  ui_settings.y_min = settings.manual_y_min.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_y_min))
                          : slint::SharedString("");
  ui_settings.y_max = settings.manual_y_max.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_y_max))
                          : slint::SharedString("");
  ui_settings.auto_ticks = settings.auto_ticks;
  ui_settings.x_major_step = settings.x_major_step > static_cast<real_t>(0.0)
                                 ? slint::SharedString(std::format("{:.4g}", settings.x_major_step))
                                 : slint::SharedString("");
  ui_settings.y_major_step = settings.y_major_step > static_cast<real_t>(0.0)
                                 ? slint::SharedString(std::format("{:.4g}", settings.y_major_step))
                                 : slint::SharedString("");
  ui_settings.minor_subdivisions = settings.minor_subdivisions;
  ui_settings.y_log_scale = settings.y_log_scale;
  ui_settings.show_major_grid = settings.show_major_grid;
  ui_settings.show_minor_grid = settings.show_minor_grid;
  ui_settings.show_variance_band = settings.show_variance_band;
  ui_settings.line_width = slint::SharedString(std::format("{:.1f}", settings.line_width));

  window_.global<Plot2DState>().set_axis_settings(ui_settings);
}

void PlotController::syncSettingsTo3DHUD(
    int index, const correlation::plotters::MetricPlotSettings &settings) {
  if (structure_3d_controller_ == nullptr || index < 0 ||
      std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[index];
  std::optional<analysis::DistributionMetric> metric;
  if (name == "g_r" || name.contains("g_r") || name.contains("Pair Distribution") ||
      name.contains("Radial Distribution") || name.contains("g(r)") || name.contains("RDF")) {
    metric = analysis::DistributionMetric::RDF;
  } else if (name == "PAD" || name.contains("PAD") || name.contains("Planar Angle") ||
             name.contains("theta")) {
    metric = analysis::DistributionMetric::PAD;
  } else if (name == "S_q" || name.contains("S_q") || name.contains("Structure Factor") ||
             name.contains("S(Q)") || name.contains("SQ")) {
    metric = analysis::DistributionMetric::SQ;
  }

  if (metric.has_value()) {
    const render3d::MiniPlotConfig mini_cfg{
        .manual_x_min = settings.auto_x ? std::nullopt : settings.manual_x_min,
        .manual_x_max = settings.auto_x ? std::nullopt : settings.manual_x_max,
        .manual_y_min = settings.auto_y ? std::nullopt : settings.manual_y_min,
        .manual_y_max = settings.auto_y ? std::nullopt : settings.manual_y_max,
        .y_log_scale = settings.y_log_scale,
    };
    structure_3d_controller_->setMetricPlotLimits(*metric, mini_cfg);
  }
}

namespace {

void parseXAxisSettings(const ::PlotAxisSettings &ui_settings,
                        correlation::plotters::MetricPlotSettings &settings) {
  settings.auto_x = ui_settings.auto_x;
  if (settings.auto_x) {
    settings.manual_x_min = std::nullopt;
    settings.manual_x_max = std::nullopt;
    return;
  }

  const std::string_view x_min_sv(ui_settings.x_min.data(),
                                  ui_settings.x_min.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.x_min.data())
                                      : 0);
  const std::string_view x_max_sv(ui_settings.x_max.data(),
                                  ui_settings.x_max.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.x_max.data())
                                      : 0);
  settings.manual_x_min =
      !x_min_sv.empty()
          ? std::optional<real_t>(safeParse<real_t>(ui_settings.x_min, static_cast<real_t>(0.0)))
          : std::nullopt;
  settings.manual_x_max =
      !x_max_sv.empty()
          ? std::optional<real_t>(safeParse<real_t>(ui_settings.x_max, static_cast<real_t>(10.0)))
          : std::nullopt;
  if (settings.manual_x_min.has_value() && settings.manual_x_max.has_value() &&
      *settings.manual_x_min >= *settings.manual_x_max) {
    std::swap(settings.manual_x_min, settings.manual_x_max);
  }
}

void parseYAxisSettings(const ::PlotAxisSettings &ui_settings,
                        correlation::plotters::MetricPlotSettings &settings) {
  settings.auto_y = ui_settings.auto_y;
  if (settings.auto_y) {
    settings.manual_y_min = std::nullopt;
    settings.manual_y_max = std::nullopt;
    return;
  }

  const std::string_view y_min_sv(ui_settings.y_min.data(),
                                  ui_settings.y_min.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.y_min.data())
                                      : 0);
  const std::string_view y_max_sv(ui_settings.y_max.data(),
                                  ui_settings.y_max.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.y_max.data())
                                      : 0);
  settings.manual_y_min =
      !y_min_sv.empty()
          ? std::optional<real_t>(safeParse<real_t>(ui_settings.y_min, static_cast<real_t>(0.0)))
          : std::nullopt;
  settings.manual_y_max =
      !y_max_sv.empty()
          ? std::optional<real_t>(safeParse<real_t>(ui_settings.y_max, static_cast<real_t>(1.0)))
          : std::nullopt;
  if (settings.manual_y_min.has_value() && settings.manual_y_max.has_value() &&
      *settings.manual_y_min >= *settings.manual_y_max) {
    std::swap(settings.manual_y_min, settings.manual_y_max);
  }
}

void parseTickAndGridSettings(const ::PlotAxisSettings &ui_settings,
                              correlation::plotters::MetricPlotSettings &settings) {
  settings.auto_ticks = ui_settings.auto_ticks;
  if (settings.auto_ticks) {
    settings.x_major_step = static_cast<real_t>(0.0);
    settings.y_major_step = static_cast<real_t>(0.0);
  } else {
    settings.x_major_step = safeParse<real_t>(ui_settings.x_major_step, static_cast<real_t>(0.0));
    settings.y_major_step = safeParse<real_t>(ui_settings.y_major_step, static_cast<real_t>(0.0));
  }

  settings.minor_subdivisions = std::clamp(ui_settings.minor_subdivisions, 0, 5);
  settings.y_log_scale = ui_settings.y_log_scale;
  settings.show_major_grid = ui_settings.show_major_grid;
  settings.show_minor_grid = ui_settings.show_minor_grid;
  settings.show_variance_band = ui_settings.show_variance_band;
}

} // namespace

void PlotController::handleApplyAxisSettings() {
  if (active_plot_index_ < 0) {
    active_plot_index_ = window_.global<Plot2DState>().get_selected_plot_index();
  }
  if (active_plot_index_ < 0) {
    return;
  }
  const auto ui_settings = window_.global<Plot2DState>().get_axis_settings();
  auto &settings = metric_settings_[active_plot_index_];

  parseXAxisSettings(ui_settings, settings);
  parseYAxisSettings(ui_settings, settings);
  parseTickAndGridSettings(ui_settings, settings);

  const auto export_cfg = window_.get_export_config();
  const auto export_lw = safeParse<real_t>(export_cfg.line_width, static_cast<real_t>(0.0));
  if (export_lw > static_cast<real_t>(0.0)) {
    settings.line_width = export_lw;
  }

  viewport_navigator_.setLimits({
      .x_min = settings.manual_x_min,
      .x_max = settings.manual_x_max,
      .y_min = settings.manual_y_min,
      .y_max = settings.manual_y_max,
  });

  syncMetricSettingsToUI(active_plot_index_);
  syncSettingsTo3DHUD(active_plot_index_, settings);
  pipeline_.invalidateCache();
  requestPlotUpdate(active_plot_index_, true);
}

void PlotController::handleResetAxisSettings() {
  if (active_plot_index_ < 0) {
    return;
  }
  metric_settings_[active_plot_index_] = correlation::plotters::MetricPlotSettings{};
  syncMetricSettingsToUI(active_plot_index_);
  viewport_navigator_.resetZoom();
  syncSettingsTo3DHUD(active_plot_index_, metric_settings_[active_plot_index_]);
  pipeline_.invalidateCache();
  requestPlotUpdate(active_plot_index_, true);
}

void PlotController::handleSetCurveWidth(const slint::SharedString &width_str) {
  const auto curve_width = safeParse<real_t>(width_str, static_cast<real_t>(3.0));
  if (curve_width <= static_cast<real_t>(0.0)) {
    return;
  }
  if (active_plot_index_ >= 0) {
    metric_settings_[active_plot_index_].line_width = curve_width;
  }
  pipeline_.invalidateCache();
  if (active_plot_index_ >= 0) {
    requestPlotUpdate(active_plot_index_, true);
  }
}

} // namespace correlation::app
