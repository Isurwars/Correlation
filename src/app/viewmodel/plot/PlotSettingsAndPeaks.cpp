/**
 * @file PlotSettingsAndPeaks.cpp
 * @brief Axis settings parsing/sync, 3D HUD metric sync, and interactive peak tagging.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "analysis/PeakIntegrationService.hpp"
#include "app/formatters/PlotSeriesManager.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "app/viewmodel/PlotController.hpp"
#include "app/viewmodel/PlotExportManager.hpp"
#include "app/viewmodel/PlotRenderPipeline.hpp"
#include "app/viewmodel/PlotViewportNavigator.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "app/viewmodel/plot/PlotInternalHelpers.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <fstream>
#include <iomanip>
#include <memory>
#include <optional>
#include <string>
#include <vector>

namespace correlation::app {

using plot_detail::getActiveCurveData;
using plot_detail::safeParse;

namespace {

[[nodiscard]] std::optional<real_t> getNumberDensity(const TrajectoryLoader *loader,
                                                     const correlation::analysis::Histogram &hist,
                                                     std::string_view name) {
  const bool is_radial = (hist.x_label == "r" || hist.x_unit == "Å" || name.starts_with("g_") ||
                          name.starts_with("H_"));
  if (!is_radial || loader == nullptr || loader->cell() == nullptr) {
    return std::nullopt;
  }
  const auto &cell = *loader->cell();
  if (cell.volume() <= static_cast<real_t>(1e-6) || cell.atomCount() == 0) {
    return std::nullopt;
  }
  return static_cast<real_t>(cell.atomCount()) / cell.volume();
}

} // namespace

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
  const std::string_view x_min_sv(ui_settings.x_min.data(),
                                  ui_settings.x_min.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.x_min.data())
                                      : 0);
  const std::string_view x_max_sv(ui_settings.x_max.data(),
                                  ui_settings.x_max.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.x_max.data())
                                      : 0);
  const bool has_manual_x = !x_min_sv.empty() || !x_max_sv.empty();
  settings.auto_x = has_manual_x ? false : ui_settings.auto_x;

  if (!settings.auto_x) {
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
  } else {
    settings.manual_x_min = std::nullopt;
    settings.manual_x_max = std::nullopt;
  }
}

void parseYAxisSettings(const ::PlotAxisSettings &ui_settings,
                        correlation::plotters::MetricPlotSettings &settings) {
  const std::string_view y_min_sv(ui_settings.y_min.data(),
                                  ui_settings.y_min.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.y_min.data())
                                      : 0);
  const std::string_view y_max_sv(ui_settings.y_max.data(),
                                  ui_settings.y_max.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.y_max.data())
                                      : 0);
  const bool has_manual_y = !y_min_sv.empty() || !y_max_sv.empty();
  settings.auto_y = has_manual_y ? false : ui_settings.auto_y;

  if (!settings.auto_y) {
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
  } else {
    settings.manual_y_min = std::nullopt;
    settings.manual_y_max = std::nullopt;
  }
}

void parseTickAndGridSettings(const ::PlotAxisSettings &ui_settings,
                              correlation::plotters::MetricPlotSettings &settings) {
  const std::string_view x_step_sv(
      ui_settings.x_major_step.data(),
      ui_settings.x_major_step.data() != nullptr
          ? std::char_traits<char>::length(ui_settings.x_major_step.data())
          : 0);
  const std::string_view y_step_sv(
      ui_settings.y_major_step.data(),
      ui_settings.y_major_step.data() != nullptr
          ? std::char_traits<char>::length(ui_settings.y_major_step.data())
          : 0);
  const bool has_manual_steps = !x_step_sv.empty() || !y_step_sv.empty();
  settings.auto_ticks = has_manual_steps ? false : ui_settings.auto_ticks;

  if (!settings.auto_ticks) {
    settings.x_major_step = safeParse<real_t>(ui_settings.x_major_step, static_cast<real_t>(0.0));
    settings.y_major_step = safeParse<real_t>(ui_settings.y_major_step, static_cast<real_t>(0.0));
  } else {
    settings.x_major_step = static_cast<real_t>(0.0);
    settings.y_major_step = static_cast<real_t>(0.0);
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

void PlotController::handleTagPeakAt(float click_x, float click_y) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto [data_x, data_y] = PlotViewportNavigator::screenToData(
      click_x, click_y, last_plot_width_, last_plot_height_, *hist, config);

  const auto [curve_name, y_vals] = getActiveCurveData(*hist);
  if (y_vals.empty() || hist->bins.empty()) {
    return;
  }

  const auto number_density = getNumberDensity(trajectory_loader_, *hist, name);
  const bool is_radial = number_density.has_value();

  const auto detected = correlation::analysis::PeakIntegrationService::autoDetectPeakNear(
      hist->bins, y_vals, data_x, number_density, is_radial);
  if (!detected.has_value()) {
    window_.set_analysis_status_text("No peak detected near clicked position.");
    return;
  }

  TaggedPeakData peak_data{
      .id = next_peak_id_++,
      .curve_name = curve_name,
      .r_peak = detected->r_peak,
      .r_min = detected->r_min,
      .r_max = detected->r_max,
      .peak_height = detected->peak_height,
      .area = detected->area,
      .coordination_number = detected->coordination_number,
      .fwhm = detected->fwhm,
      .centroid = detected->centroid,
      .color_hex = "#0072b2",
  };
  if (detected->coordination_number.has_value()) {
    window_.set_analysis_status_text(slint::SharedString(
        std::format("Tagged Peak #{}: {:.2f} {} (CN: {:.2f})", peak_data.id, peak_data.r_peak,
                    hist->x_unit, *detected->coordination_number)));
  } else {
    window_.set_analysis_status_text(
        slint::SharedString(std::format("Tagged Peak #{}: {:.2f} {} (Area: {:.2f})", peak_data.id,
                                        peak_data.r_peak, hist->x_unit, detected->area)));
  }

  tagged_peaks_.push_back(std::move(peak_data));
  updateTaggedPeakPixels();
}

void PlotController::handleTagPeakRange(float start_x, float end_x) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto [d_start, unused1] = PlotViewportNavigator::screenToData(
      start_x, 0.0F, last_plot_width_, last_plot_height_, *hist, config);
  const auto [d_end, unused2] = PlotViewportNavigator::screenToData(
      end_x, 0.0F, last_plot_width_, last_plot_height_, *hist, config);

  const auto [curve_name, y_vals] = getActiveCurveData(*hist);
  if (y_vals.empty() || hist->bins.empty()) {
    return;
  }

  const auto number_density = getNumberDensity(trajectory_loader_, *hist, name);
  const bool is_radial = number_density.has_value();

  const auto res = correlation::analysis::PeakIntegrationService::integrateRange(
      hist->bins, y_vals, d_start, d_end, number_density, is_radial);
  if (res.area <= static_cast<real_t>(1e-6)) {
    return;
  }

  TaggedPeakData peak_data{
      .id = next_peak_id_++,
      .curve_name = curve_name,
      .r_peak = res.r_peak,
      .r_min = res.r_min,
      .r_max = res.r_max,
      .peak_height = res.peak_height,
      .area = res.area,
      .coordination_number = res.coordination_number,
      .fwhm = res.fwhm,
      .centroid = res.centroid,
      .color_hex = "#0072b2",
  };
  if (res.coordination_number.has_value()) {
    window_.set_analysis_status_text(slint::SharedString(
        std::format("Integrated Range [{:.2f} - {:.2f}]: CN = {:.2f}", peak_data.r_min,
                    peak_data.r_max, *res.coordination_number)));
  } else {
    window_.set_analysis_status_text(
        slint::SharedString(std::format("Integrated Range [{:.2f} - {:.2f}]: Area = {:.2f}",
                                        peak_data.r_min, peak_data.r_max, res.area)));
  }

  tagged_peaks_.push_back(std::move(peak_data));
  updateTaggedPeakPixels();
}

void PlotController::handleRemoveTaggedPeak(int idx) {
  std::erase_if(tagged_peaks_, [idx](const auto &tagged_peak) { return tagged_peak.id == idx; });
  updateTaggedPeakPixels();
}

void PlotController::handleClearTaggedPeaks() {
  tagged_peaks_.clear();
  updateTaggedPeakPixels();
  window_.set_analysis_status_text("Cleared all tagged peaks.");
}

void PlotController::handleExportTaggedPeaks() {
  if (tagged_peaks_.empty()) {
    window_.set_analysis_status_text("No tagged peaks to export.");
    return;
  }

  const std::string out_path = options_.output_file_base + "_tagged_peaks.csv";
  std::ofstream out(out_path);
  if (!out) {
    window_.set_analysis_status_text(
        slint::SharedString(std::format("Failed to open {} for writing.", out_path)));
    return;
  }

  out << "ID,Curve,r_peak,r_min,r_max,Peak_Height,Area,CN,FWHM,Centroid\n";
  for (const auto &tagged_peak : tagged_peaks_) {
    const std::string cn_str = tagged_peak.coordination_number.has_value()
                                   ? std::format("{:.4f}", *tagged_peak.coordination_number)
                                   : "N/A";
    out << std::format("{},{},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{},{:.4f},{:.4f}\n",
                       tagged_peak.id, tagged_peak.curve_name, tagged_peak.r_peak,
                       tagged_peak.r_min, tagged_peak.r_max, tagged_peak.peak_height,
                       tagged_peak.area, cn_str, tagged_peak.fwhm, tagged_peak.centroid);
  }
  window_.set_analysis_status_text(slint::SharedString(
      std::format("Exported {} tagged peaks to {}", tagged_peaks_.size(), out_path)));
}

void PlotController::updateTaggedPeakPixels() {
  if (tagged_peaks_.empty()) {
    window_.global<Plot2DState>().set_tagged_peaks(
        std::make_shared<slint::VectorModel<TaggedPeakRecord>>());
    return;
  }

  const int index = window_.global<Plot2DState>().get_selected_plot_index();
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[index];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto model = std::make_shared<slint::VectorModel<TaggedPeakRecord>>();

  for (const auto &data : tagged_peaks_) {
    const auto [screen_r_peak, screen_y_peak] = PlotViewportNavigator::dataToScreen(
        data.r_peak, data.peak_height, last_plot_width_, last_plot_height_, *hist, config);
    const auto [screen_r_min, unused_y_min] = PlotViewportNavigator::dataToScreen(
        data.r_min, 0.0, last_plot_width_, last_plot_height_, *hist, config);
    const auto [screen_r_max, unused_y_max] = PlotViewportNavigator::dataToScreen(
        data.r_max, 0.0, last_plot_width_, last_plot_height_, *hist, config);

    TaggedPeakRecord rec;
    rec.id = data.id;
    rec.curve_name = slint::SharedString(data.curve_name);
    rec.r_peak = slint::SharedString(std::format("{:.2f} {}", data.r_peak, hist->x_unit));
    rec.r_min = slint::SharedString(std::format("{:.2f}", data.r_min));
    rec.r_max = slint::SharedString(std::format("{:.2f}", data.r_max));
    rec.peak_height = slint::SharedString(std::format("{:.2f}", data.peak_height));
    rec.area = slint::SharedString(std::format("{:.2f}", data.area));
    if (data.coordination_number.has_value()) {
      rec.coordination_num = slint::SharedString(std::format("{:.2f}", *data.coordination_number));
    } else {
      rec.coordination_num = slint::SharedString("—");
    }
    rec.fwhm = slint::SharedString(std::format("{:.2f} {}", data.fwhm, hist->x_unit));
    rec.color_hex = slint::Color::from_argb_encoded(0xFF0072B2);
    rec.screen_r_peak = static_cast<float>(screen_r_peak);
    rec.screen_r_min = static_cast<float>(screen_r_min);
    rec.screen_r_max = static_cast<float>(screen_r_max);
    rec.screen_y_peak = static_cast<float>(screen_y_peak);
    rec.is_active = true;

    model->push_back(rec);
  }

  window_.global<Plot2DState>().set_tagged_peaks(model);
}

} // namespace correlation::app
