/**
 * @file PlotController.cpp
 * @brief Core PlotController lifecycle, plot config construction, and render orchestration.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PlotController.hpp"
#include "AppWindow.h"
#include "app/formatters/PlotSeriesManager.hpp"
#include "app/formatters/PlotTableFormatter.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "app/viewmodel/PlotMarkerManager.hpp"
#include "app/viewmodel/PlotRenderPipeline.hpp"
#include "app/viewmodel/PlotViewportNavigator.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "app/viewmodel/plot/PlotInternalHelpers.hpp"
#include "plotters/PlotTypes.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <vector>

namespace correlation::app {

using plot_detail::histogramKeyToMetric;
using plot_detail::safeParse;

PlotController::PlotController(::AppWindow &window, AnalysisDispatcher &dispatcher,
                               const ProgramOptions &options)
    : window_(window), dispatcher_(dispatcher), options_(options),
      pipeline_([this, alive = alive_](const slint::Image &img) {
        if (!alive->load(std::memory_order_acquire)) {
          return;
        }
        window_.global<Plot2DState>().set_preview_plot(img);
        updateTaggedPeakPixels();
      }) {}

PlotController::~PlotController() {
  alive_->store(false, std::memory_order_release);
  pipeline_.stop();
}

void PlotController::handlePlotResized(PlotSize size) {
  if (std::abs(size.width - last_plot_width_) < 4.0F &&
      std::abs(size.height - last_plot_height_) < 4.0F) {
    return;
  }
  last_plot_width_ = size.width;
  last_plot_height_ = size.height;
  if (on_plot_geometry_changed_) {
    on_plot_geometry_changed_(last_plot_width_, last_plot_height_);
  }
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

correlation::plotters::PlotConfig PlotController::buildPlotConfigFromUI() {
  correlation::plotters::PlotConfig config;
  config.theme = window_.get_is_dark() ? correlation::plotters::PlotConfig::Theme::Dark
                                       : correlation::plotters::PlotConfig::Theme::Light;

  const int size_preset_val = window_.get_export_config().size_preset;
  if (size_preset_val == 1) {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::SingleColumn;
  } else if (size_preset_val == 2) {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::DoubleColumn;
  } else if (size_preset_val == 3) {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::Presentation;
  } else {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::Default;
    config.width = 1200.0;
    config.height = 900.0;
  }

  const int palette_val = window_.get_export_config().palette;
  switch (palette_val) {
  case 1:
    config.palette = correlation::plotters::PlotConfig::Palette::Grayscale;
    break;
  case 2:
    config.palette = correlation::plotters::PlotConfig::Palette::Viridis;
    break;
  case 3:
    config.palette = correlation::plotters::PlotConfig::Palette::Magma;
    break;
  case 4:
    config.palette = correlation::plotters::PlotConfig::Palette::Heatmap;
    break;
  case 5:
    config.palette = correlation::plotters::PlotConfig::Palette::Rainbow;
    break;
  case 6:
    config.palette = correlation::plotters::PlotConfig::Palette::Turbo;
    break;
  case 7:
    config.palette = correlation::plotters::PlotConfig::Palette::Plasma;
    break;
  case 8:
    config.palette = correlation::plotters::PlotConfig::Palette::Inferno;
    break;
  case 9:
    config.palette = correlation::plotters::PlotConfig::Palette::Cividis;
    break;
  default:
    config.palette = correlation::plotters::PlotConfig::Palette::OkabeIto;
    break;
  }

  config.font_scale = safeParse(window_.get_export_config().font_scale, 1.0F);
  if (config.font_scale <= 0.0F) {
    config.font_scale = 1.0F;
  }

  config.line_width = safeParse(window_.get_export_config().line_width, 3.0F);
  if (config.line_width <= 0.0F) {
    config.line_width = 3.0F;
  }

  config.marker_size = safeParse(window_.get_export_config().marker_size, 3.5F);
  if (config.marker_size <= 0.0F) {
    config.marker_size = 3.5F;
  }

  config.show_grid = window_.get_export_config().show_grid;
  config.show_legend = window_.get_export_config().show_legend;
  config.show_markers = window_.get_export_config().show_markers;
  config.fill_area = window_.get_export_config().fill_area;

  config.manual_ticks = window_.get_export_config().manual_ticks;
  config.x_major_step = safeParse(window_.get_export_config().x_major_step, 0.0F);
  config.y_major_step = safeParse(window_.get_export_config().y_major_step, 0.0F);
  config.minor_subdivisions = window_.get_export_config().minor_subdivisions;

  const int target_idx = (active_plot_index_ >= 0)
                             ? active_plot_index_
                             : window_.global<Plot2DState>().get_selected_plot_index();
  if (target_idx >= 0 && metric_settings_.contains(target_idx)) {
    const auto &settings = metric_settings_.at(target_idx);
    config.show_grid = settings.show_major_grid;
    config.show_minor_grid = settings.show_minor_grid;
    config.show_variance_band = settings.show_variance_band;
    config.y_log_scale = settings.y_log_scale;
    if (!settings.auto_x) {
      config.manual_x_min = settings.manual_x_min;
      config.manual_x_max = settings.manual_x_max;
    } else {
      config.manual_x_min = std::nullopt;
      config.manual_x_max = std::nullopt;
    }
    if (!settings.auto_y) {
      config.manual_y_min = settings.manual_y_min;
      config.manual_y_max = settings.manual_y_max;
    } else {
      config.manual_y_min = std::nullopt;
      config.manual_y_max = std::nullopt;
    }
    if (!settings.auto_ticks) {
      config.manual_ticks = true;
      config.x_major_step = settings.x_major_step;
      config.y_major_step = settings.y_major_step;
      config.minor_subdivisions = settings.minor_subdivisions;
    } else {
      config.manual_ticks = false;
      config.x_major_step = static_cast<real_t>(0.0);
      config.y_major_step = static_cast<real_t>(0.0);
      config.minor_subdivisions = 0;
    }
    if (settings.line_width > static_cast<real_t>(0.0)) {
      config.line_width = settings.line_width;
    }
  }

  viewport_navigator_.applyToConfig(config);
  marker_manager_.applyToConfig(config);

  return config;
}

void PlotController::requestPlotUpdate(int index, bool immediate) {
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    window_.global<Plot2DState>().set_is_radial_plot_active(false);
    return;
  }

  const std::string &name = available_plot_keys_[index];
  const auto active_metric_opt = histogramKeyToMetric(name);
  const bool is_radial_plot =
      (active_metric_opt == correlation::analysis::DistributionMetric::RDF) || name == "G_r" ||
      name == "J_r" || name == "H_r" || name == "g_r_unweighted";
  window_.global<Plot2DState>().set_is_radial_plot_active(is_radial_plot);

  if (name == "2D Phase Heatmap") {
    window_.set_preview_dual_left_view(4);
    if (structure_3d_controller_ != nullptr) {
      structure_3d_controller_->setPhase2DMode(true);
      structure_3d_controller_->setPhaseSearchEnabled(true);
    }
    active_plot_index_ = index;
    if (window_.global<Plot2DState>().get_selected_plot_index() != index) {
      window_.global<Plot2DState>().set_selected_plot_index(index);
    }
    return;
  }

  if (window_.get_preview_active_tab() == 2) {
    if (const auto metric_opt = histogramKeyToMetric(name); metric_opt.has_value()) {
      constexpr std::array<int, 4> K_METRIC_TO_TAB{0, 2, 1, 3}; // RDF=0, PAD=2, SQ=1, XRD=3
      window_.set_preview_dual_left_view(K_METRIC_TO_TAB.at(static_cast<std::size_t>(*metric_opt)));
    }
  }

  if (active_plot_index_ != index) {
    active_plot_index_ = index;
    syncMetricSettingsToUI(index);
  }

  const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const correlation::plotters::PlotConfig config = buildPlotConfigFromUI();
  correlation::plotters::HoverInfo hover;
  hover.active =
      false; // Retired in interactive mode: Slint renders hardware-accelerated crosshairs
  hover.mouse_x = last_mouse_x_;
  hover.mouse_y = last_mouse_y_;
  hover.widget_width = last_plot_width_;
  hover.widget_height = last_plot_height_;

  const std::size_t pinned_runs_count = series_manager_.getPinnedRunsCount();
  const std::size_t current_frame = static_cast<std::size_t>(
      std::max(0, window_.global<Structure3DState>().get_structure_3d_current_frame()));
  if (!immediate && pipeline_.isCacheHit(index, config, hover, pinned_runs_count, current_frame)) {
    return;
  }

  RenderTask task;
  task.index = index;
  task.active_frame = current_frame;
  task.active_hist = *hist;
  task.config = config;
  task.config.show_difference_curve = series_manager_.shouldShowDifference();
  task.hover = hover;
  task.ashcroft_weights = dispatcher_.getAshcroftWeights();
  task.curve_visibility = series_manager_.getCurveVisibilityMap();
  task.custom_curve_colors = series_manager_.getAssignedCurveColors();
  task.pinned_runs_count = pinned_runs_count;

  applyDualViewOverlay(task, name, current_frame);

  const int active_tab = window_.get_preview_active_tab();
  if (name != last_table_key_ || current_frame != last_table_frame_ ||
      active_tab != last_table_tab_) {
    updateTableData(&task.active_hist);
    updateCurveToggleItems(&task.active_hist);
    last_table_key_ = name;
    last_table_frame_ = current_frame;
    last_table_tab_ = active_tab;
  }
  task.custom_curve_colors = series_manager_.getAssignedCurveColors();

  correlation::plotters::LabeledHistogram current_entry;
  current_entry.label = "Current";
  task.comparison_hists.push_back(std::move(current_entry));
  for (const auto &pinned_run : series_manager_.getPinnedRuns()) {
    const auto hist_it = pinned_run.histograms.find(name);
    if (hist_it != pinned_run.histograms.end()) {
      const bool vis = series_manager_.isCurveVisible(pinned_run.label, true);
      correlation::plotters::LabeledHistogram pinned_entry;
      pinned_entry.label = pinned_run.label;
      pinned_entry.hist = &hist_it->second;
      pinned_entry.style.visible = vis;
      task.comparison_hists.push_back(std::move(pinned_entry));
    }
  }

  if (window_.global<Plot2DState>().get_selected_plot_index() != index) {
    window_.global<Plot2DState>().set_selected_plot_index(index);
  }

  pipeline_.submitTask(std::move(task));
}

void PlotController::applyDualViewOverlay(RenderTask &task, const std::string &name,
                                          std::size_t current_frame) const {
  if (window_.get_preview_active_tab() != 2) {
    return;
  }

  std::shared_ptr<const analysis::PerFrameDistributionStore> store;
  if (structure_3d_controller_ != nullptr) {
    store = structure_3d_controller_->distributionStore();
  }
  if (!store && dispatcher_.getDistributionFunctions() != nullptr) {
    store = dispatcher_.getDistributionFunctions()->getPerFrameStore();
  }
  if (!store) {
    return;
  }

  const auto metric_opt = histogramKeyToMetric(name);
  if (!metric_opt.has_value() || !store->hasData(*metric_opt)) {
    return;
  }

  const auto metric = *metric_opt;
  if (!store->hasFrame(metric, current_frame) && trajectory_loader_ != nullptr &&
      trajectory_loader_->trajectoryShared() != nullptr) {
    dispatcher_.bindPerFrameTrajectory(trajectory_loader_->trajectoryShared());
  }
  store->ensureFrame(current_frame);

  const auto &bins = store->getBins(metric);
  const auto &mean_curve = store->getMeanCurve(metric);
  const auto &frame_curve = store->getFrameCurve(metric, current_frame);

  if (bins.empty() || mean_curve.empty() || frame_curve.empty()) {
    return;
  }

  task.active_frame = current_frame;
  task.active_hist.bins = bins;
  task.active_hist.partials.clear();
  task.active_hist.smoothed_partials.clear();

  const std::string mean_label = "Ensemble Mean";
  std::string frame_label = store->frameLabelOverride();
  if (frame_label.empty()) {
    frame_label = store->isFrameInMean(current_frame)
                      ? std::format("Frame {}", current_frame + 1)
                      : std::format("Frame {} (outside mean)", current_frame + 1);
  }

  task.active_hist.partials[mean_label] = mean_curve;
  task.active_hist.partials[frame_label] = frame_curve;

  task.curve_visibility.clear();
  task.curve_visibility[mean_label] = true;
  task.curve_visibility[frame_label] = true;
}

void PlotController::updateTableData(const correlation::analysis::Histogram *hist) {
  const auto model = PlotTableFormatter::formatTable(hist);
  window_.global<Plot2DState>().set_table_headers(model.headers);
  window_.global<Plot2DState>().set_table_rows(model.rows);
}

void PlotController::resetPlotState() noexcept {
  series_manager_.reset();
  viewport_navigator_.resetZoom();
  marker_manager_.clearMarkers();
  tagged_peaks_.clear();
  next_peak_id_ = 1;
  last_table_key_.clear();
  last_table_frame_ = std::numeric_limits<std::size_t>::max();
  last_table_tab_ = -1;
  pipeline_.invalidateCache();
  slint::invoke_from_event_loop([this, alive = alive_] {
    if (!alive->load(std::memory_order_acquire)) {
      return;
    }
    window_.global<Plot2DState>().set_pinned_runs_count(0);
    window_.global<Plot2DState>().set_has_active_zoom(false);
    window_.global<Plot2DState>().set_markers_count(0);
    window_.global<Plot2DState>().set_hover_coord_text("");
    updateTaggedPeakPixels();
    const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
    if (current_idx >= 0) {
      requestPlotUpdate(current_idx, true);
    }
  });
}

} // namespace correlation::app
