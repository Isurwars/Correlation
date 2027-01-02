/**
 * @file PlotController.hpp
 * @brief Plotting and SVG rendering management.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "app/core/AppOptions.hpp"
#include "app/formatters/PlotSeriesManager.hpp"
#include "app/services/AnalysisDispatcher.hpp"
#include "app/viewmodel/PlotExportManager.hpp"
#include "app/viewmodel/PlotMarkerManager.hpp"
#include "app/viewmodel/PlotRenderPipeline.hpp"
#include "app/viewmodel/PlotViewportNavigator.hpp"
#include "plotters/SvgPlotter.hpp"
#include <slint.h>

#include <functional>
#include <string>
#include <vector>

class AppWindow;

namespace correlation::app {

class Structure3DController;
class TrajectoryLoader;

/**
 * @struct TaggedPeakData
 * @brief Internal representation of a user-tagged or auto-detected peak with integration metrics.
 */
struct TaggedPeakData {
  int id{0};
  std::string curve_name;
  real_t r_peak{0.0};
  real_t r_min{0.0};
  real_t r_max{0.0};
  real_t peak_height{0.0};
  real_t area{0.0};
  std::optional<real_t> coordination_number;
  real_t fwhm{0.0};
  real_t centroid{0.0};
  std::string color_hex{"#0072b2"};
};

struct PlotSize {
  float width;
  float height;
};

/**
 * @class PlotController
 * @brief Manages plot rendering, caching, interactions, and exports.
 */
class PlotController {
public:
  /**
   * @brief Constructs the PlotController with injected dispatcher and options.
   * @param[in,out] window Reference to the UI window.
   * @param[in,out] dispatcher Reference to the analysis dispatcher.
   * @param[in] options Reference to program options.
   */
  PlotController(::AppWindow &window, AnalysisDispatcher &dispatcher,
                 const ProgramOptions &options);

  /**
   * @brief Destructor. Joins render worker thread before destruction.
   */
  ~PlotController();

  /**
   * @brief Populates available plot names into the UI dropdown list.
   */
  void populatePlotList();

  /**
   * @brief Handles mouse movement and hover tooltip calculation on the plot canvas.
   * @param[in] mouse_x Mouse X coordinate on canvas.
   * @param[in] mouse_y Mouse Y coordinate on canvas.
   * @param[in] hover Flag indicating active mouse hover state.
   * @param[in] width Canvas layout width.
   * @param[in] height Canvas layout height.
   */
  void handleMouseMove(float mouse_x, float mouse_y, bool hover, float width, float height);

  /**
   * @brief Schedules or immediately triggers a plot redraw for the specified plot index.
   * @param[in] index Target plot selection index.
   * @param[in] immediate If true, skips debounce timer and updates immediately.
   */
  void requestPlotUpdate(int index, bool immediate = false);

  /**
   * @brief Synchronizes the dropdown plot items and available keys according to active tab.
   * In Dual View mode (tab 2), restricts selections to g(r), S(Q), PAD, and 2D Phase Heatmap.
   * @param[in] tab Active tab index.
   */
  void syncPlotListForActiveTab(int tab);

  /**
   * @brief Returns active plot key names.
   */
  [[nodiscard]] std::span<const std::string> availablePlotKeys() const noexcept {
    return available_plot_keys_;
  }

  /**
   * @brief Handles saving the current plot to file (SVG/PDF).
   */
  void handleSavePlot();

  /**
   * @brief Copies SVG vector markup of the active plot to the system clipboard.
   */
  void handleCopyPlotToClipboard();

  /**
   * @brief Pins the current analysis run for comparison overlay.
   */
  void handlePinRun();

  /**
   * @brief Clears all pinned comparison overlay runs.
   */
  void handleClearPinnedRuns();

  /**
   * @brief Handles plot resized callback from UI layout changes.
   * @param[in] size New plot container dimensions.
   */
  void handlePlotResized(PlotSize size);

  /**
   * @brief Handles toggling curve visibility from the Slint preview checklist.
   * @param[in] curve_id Curve identifier index.
   * @param[in] visible Target visibility state.
   */
  void handleToggleCurveVisibility(int curve_id, bool visible);

  /**
   * @brief Handles bulk toggling all curves visible or hidden.
   * @param[in] visible Target visibility state for all curves.
   */
  void handleToggleAllCurves(bool visible);

  /**
   * @brief Handles real-time curve name filtering from the curve sidebar.
   * @param[in] filter_text Substring query to filter visible curve items.
   */
  void handleFilterCurves(const slint::SharedString &filter_text);

  /**
   * @brief Handles inverting visibility of tracked curves (scoped to filter if active).
   */
  void handleInvertCurveVisibility();

  /**
   * @brief Handles toggling overlaid absolute difference curve Y_diff rendering.
   * @param[in] show_difference Target visibility state for Y_diff.
   */
  void handleToggleDifferencePlot(bool show_difference);

  /**
   * @brief Handles setting a custom color for a curve.
   * @param[in] curve_id Curve identifier index.
   * @param[in] color_hex Custom hex color string.
   */
  void handleSetCurveColor(int curve_id, const slint::SharedString &color_hex);

  /**
   * @brief Handles box zoom to a specified screen bounding rectangle.
   * @param[in] start_x Starting screen X coordinate.
   * @param[in] start_y Starting screen Y coordinate.
   * @param[in] end_x Ending screen X coordinate.
   * @param[in] end_y Ending screen Y coordinate.
   */
  void handleZoomRect(float start_x, float start_y, float end_x, float end_y);

  /**
   * @brief Handles continuous panning by screen pixel displacement.
   * @param[in] delta_x Screen horizontal delta in pixels.
   * @param[in] delta_y Screen vertical delta in pixels.
   */
  void handlePan(float delta_x, float delta_y);

  /**
   * @brief Handles mouse wheel zooming centered around the mouse cursor.
   * @param[in] mouse_x Screen cursor X coordinate.
   * @param[in] mouse_y Screen cursor Y coordinate.
   * @param[in] delta Mouse wheel vertical displacement delta.
   */
  void handleWheelZoom(float mouse_x, float mouse_y, float delta);

  /**
   * @brief Resets zoom to full dataset auto bounds.
   */
  void handleResetZoom();

  /**
   * @brief Adds a reference line (vertical for X, horizontal for Y) at clicked screen coordinates.
   * @param[in] click_x Screen X coordinate of the click.
   * @param[in] click_y Screen Y coordinate of the click.
   * @param[in] is_vertical True for vertical X marker, false for horizontal Y marker.
   */
  void handleAddMarkerAt(float click_x, float click_y, bool is_vertical);

  /**
   * @brief Adds a reference line (vertical for X, horizontal for Y) at current cursor position.
   * @param[in] is_vertical True for vertical X marker, false for horizontal Y marker.
   */
  void handleAddMarker(bool is_vertical);

  /**
   * @brief Clears all user reference markers.
   */
  void handleClearMarkers();

  /**
   * @brief Resets all plot series state (visibility overrides, custom colors, pinned runs).
   */
  void resetPlotState() noexcept;

  /**
   * @brief Applies manual axis range, ticks, and scaling from the floating popover.
   */
  void handleApplyAxisSettings();

  /**
   * @brief Constructs the consolidated plot rendering configuration from active UI state.
   * @return PlotConfig populated from active window settings, palettes, and axis overrides.
   */
  [[nodiscard]] correlation::plotters::PlotConfig buildPlotConfigFromUI();

  /**
   * @brief Resets axis limits, ticks, and scaling to automatic dataset extents.
   */
  void handleResetAxisSettings();

  /**
   * @brief Sets custom curve line width from the styling popover.
   * @param[in] width_str Stroke line width string in pixels.
   */
  void handleSetCurveWidth(const slint::SharedString &width_str);

  /**
   * @brief Connects reference to Structure3DController to synchronize distribution limits.
   * @param[in] s3d Pointer to Structure3DController.
   */
  void setStructure3DController(Structure3DController *s3d) noexcept {
    structure_3d_controller_ = s3d;
  }

  /**
   * @brief Associates TrajectoryLoader for density calculations in CN integration.
   * @param[in] loader Pointer to active TrajectoryLoader.
   */
  void setTrajectoryLoader(const TrajectoryLoader *loader) noexcept { trajectory_loader_ = loader; }

  /**
   * @brief Detects and tags the peak near clicked screen coordinates.
   * @param[in] click_x Screen horizontal pixel coordinate.
   * @param[in] click_y Screen vertical pixel coordinate.
   */
  void handleTagPeakAt(float click_x, float click_y);

  /**
   * @brief Integrates and tags peak within screen coordinate range [start_x, end_x].
   * @param[in] start_x Starting screen pixel coordinate.
   * @param[in] end_x Ending screen pixel coordinate.
   */
  void handleTagPeakRange(float start_x, float end_x);

  /**
   * @brief Removes a tagged peak by its identifier.
   * @param[in] id Peak identifier.
   */
  void handleRemoveTaggedPeak(int idx);

  /**
   * @brief Clears all tagged peak annotations.
   */
  void handleClearTaggedPeaks();

  /**
   * @brief Exports tagged peaks to CSV.
   */
  void handleExportTaggedPeaks();

  /**
   * @brief Recomputes screen projection coordinates for all tagged peaks.
   */
  void updateTaggedPeakPixels();

  /**
   * @brief Returns a read-only view of active tagged peaks.
   */
  [[nodiscard]] std::span<const TaggedPeakData> getTaggedPeaks() const noexcept {
    return tagged_peaks_;
  }

  /**
   * @brief Returns the last cached plot canvas width.
   */
  [[nodiscard]] float getLastPlotWidth() const noexcept { return last_plot_width_; }

  /**
   * @brief Returns the last cached plot canvas height.
   */
  [[nodiscard]] float getLastPlotHeight() const noexcept { return last_plot_height_; }

  /**
   * @brief Builds and returns the active plot configuration from current UI state.
   */
  [[nodiscard]] correlation::plotters::PlotConfig getActivePlotConfig() {
    return buildPlotConfigFromUI();
  }

  /**
   * @brief Registers a callback invoked whenever plot canvas dimensions change.
   */
  void setOnPlotGeometryChanged(std::function<void(float, float)> callback) {
    on_plot_geometry_changed_ = std::move(callback);
  }

private:
  ::AppWindow &window_;
  AnalysisDispatcher &dispatcher_;
  const ProgramOptions &options_;

  PlotSeriesManager series_manager_;

  PlotViewportNavigator viewport_navigator_;
  PlotMarkerManager marker_manager_;
  PlotExportManager export_manager_;

  std::vector<std::string> available_plot_keys_;

  float last_mouse_x_ = -1.0F;
  float last_mouse_y_ = -1.0F;
  bool mouse_hover_ = false;
  float last_plot_width_ = 0.0F;
  float last_plot_height_ = 0.0F;

  void updateTableData(const correlation::analysis::Histogram *hist);
  void updateCurveToggleItems(const correlation::analysis::Histogram *hist);
  void applyDualViewOverlay(RenderTask &task, const std::string &name,
                            std::size_t current_frame) const;

  std::function<void(float, float)> on_plot_geometry_changed_;

  Structure3DController *structure_3d_controller_{nullptr};
  int active_plot_index_{-1};
  std::string last_table_key_;
  std::size_t last_table_frame_{std::numeric_limits<std::size_t>::max()};
  int last_table_tab_{-1};
  std::shared_ptr<std::atomic<bool>> alive_{std::make_shared<std::atomic<bool>>(true)};
  std::unordered_map<int, correlation::plotters::MetricPlotSettings> metric_settings_;

  void syncMetricSettingsToUI(int index);
  void syncSettingsTo3DHUD(int index, const correlation::plotters::MetricPlotSettings &settings);
  void notifyRadialHover(std::string_view plot_name, std::optional<double> data_x) const;

  std::vector<TaggedPeakData> tagged_peaks_;
  int next_peak_id_{1};
  const TrajectoryLoader *trajectory_loader_{nullptr};
  // Declared last so background worker stops before any referenced state is destroyed.
  PlotRenderPipeline pipeline_;

  /**
   * @brief Synchronizes active zoom viewport limits to metric plot settings and UI.
   * @param[in] current_idx Target metric plot selection index.
   */
  void syncZoomLimitsToSettings(int current_idx);
};

} // namespace correlation::app
