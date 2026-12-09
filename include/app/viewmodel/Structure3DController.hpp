/**
 * @file Structure3DController.hpp
 * @brief Viewmodel controller coordinating 3D molecular visualization and Slint MVVM.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/PerFrameDistributionStore.hpp"
#include "app/core/AppOptions.hpp"
#include "app/viewmodel/PhaseSearchService.hpp"
#include "app/viewmodel/PhaseSearchTypes.hpp"
#include "app/viewmodel/SteinhardtLRUCache.hpp"
#include "app/viewmodel/Structure3DRenderPipeline.hpp"
#include "app/viewmodel/structure3d/Structure3DTypes.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "plotters/ColormapService.hpp"
#include "render3d/Camera3D.hpp"
#include "render3d/CameraTimeline.hpp"
#include "render3d/MiniPlotRenderer.hpp"
#include "render3d/Scene3D.hpp"
#include "render3d/TrajectoryStreamer.hpp"
#include <slint.h>

#include <array>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <thread>
#include <unordered_set>
#include <utility>
#include <vector>

class AppWindow;

namespace correlation::pipeline {
class PipelineState;
}

namespace correlation::app {

/**
 * @class Structure3DController
 * @brief Coordinates 3D orbit interactions, scene streaming, and asynchronous off-thread rendering.
 */
class Structure3DController {
public:
  /// @brief Constructs controller injected with UI window and options.
  Structure3DController(::AppWindow &window, const ProgramOptions &options);
  /// @brief Destructor. Cleanly stops render worker thread.
  ~Structure3DController();

  // --- Core Render Dispatch & Viewport ---

  /// @brief Schedules an asynchronous 3D frame redraw.
  void requestRender(bool immediate = false);
  /// @brief Updates viewport dimensions in pixels.
  void handleViewportResized(float width, float height);
  /// @brief Sets whether the 3D Structure tab is currently active.
  void set3DModeActive(bool active);
  /// @brief Queries whether the 3D Structure tab is active.
  [[nodiscard]] bool is3DModeActive() const noexcept { return is_active_; }
  /// @brief Gets const reference to the active orbit camera.
  [[nodiscard]] const render3d::Camera3D &camera() const noexcept { return camera_; }
  /// @brief Gets shared pointer to the active render scene.
  [[nodiscard]] std::shared_ptr<const render3d::Scene3D> scene() const noexcept {
    const std::scoped_lock lock(mutex_);
    return scene_;
  }

  // --- Camera Navigation, Presets & Bookmarks ---

  /// @brief Handles mouse orbit rotation deltas in pixels.
  void handleRotate(float delta_x, float delta_y);
  /// @brief Handles mouse panning deltas in pixels.
  void handlePan(float delta_x, float delta_y);
  /// @brief Handles scroll wheel zoom delta factor.
  void handleZoom(float delta);
  /// @brief Resets camera view to auto-fit system bounding box.
  void handleResetView();
  /// @brief Sets camera orientation to a standard preset (0: XY, 1: XZ, 2: YZ, 3: Iso).
  void handleSetCameraPreset(int preset_idx);
  /// @brief Smoothly centers and zooms the camera onto the currently picked atom.
  void handleFocusPickedAtom();
  /// @brief Advances active smooth camera interpolation by one frame tick.
  void tickCameraAnimation();
  /// @brief Saves the current camera viewpoint as a session bookmark (up to 6).
  void handleSaveCameraBookmark();
  /// @brief Smoothly animates the camera to a previously saved bookmark by ID.
  void handleRecallCameraBookmark(int bookmark_id);
  /// @brief Deletes a saved camera bookmark by ID.
  void handleDeleteCameraBookmark(int bookmark_id);
  /// @brief Returns the number of saved camera bookmarks.
  [[nodiscard]] std::size_t cameraBookmarkCount() const noexcept {
    const std::scoped_lock lock(mutex_);
    return camera_bookmarks_.size();
  }
  /// @brief Handles a click on the Distribution Mini-HUD chart to brush radial shells in 3D.
  void handleMiniHudClick(float norm_x);
  /// @brief Synchronizes projected axis triad and Angstrom scale bar HUD to the Slint window.
  void syncCameraHudToWindow();

  // --- Scene Styling, Representation & Toggles ---

  /// @brief Toggles rendering of covalent bonds.
  void handleToggleBonds(bool enabled);
  /// @brief Toggles rendering of periodic simulation unit cell wireframe.
  void handleToggleWireframe(bool enabled);
  /// @brief Toggles in-cell PBC coordinate wrapping and boundary-clipped bonds.
  void handleToggleInCell(bool enabled);
  /// @brief Queries whether in-cell PBC wrapping mode is active.
  [[nodiscard]] bool isInCell() const noexcept { return in_cell_mode_; }
  /// @brief Toggles between perspective and isometric (orthographic) 3D camera projection.
  void handleToggleProjection(bool isometric);
  /// @brief Queries whether isometric (orthographic) projection mode is active.
  [[nodiscard]] bool isIsometric() const noexcept {
    const std::scoped_lock lock(mutex_);
    return camera_.isOrthographic();
  }
  /// @brief Toggles atmospheric depth cueing (fog) in Vulkan and CPU renderers.
  void handleToggleDepthCueing(bool enabled);
  /// @brief Queries whether depth cueing is enabled.
  [[nodiscard]] bool isDepthCueingEnabled() const noexcept {
    const std::scoped_lock lock(mutex_);
    return depth_cueing_;
  }
  /// @brief Toggles screen-space ambient occlusion (SSAO) contact darkening on Vulkan.
  void handleToggleSsao(bool enabled);
  /// @brief Queries whether SSAO is enabled.
  [[nodiscard]] bool isSsaoEnabled() const noexcept {
    const std::scoped_lock lock(mutex_);
    return ssao_enabled_;
  }
  /// @brief Sets visual-only periodic supercell replication counts (1..3 per axis).
  void handleSetVisualSupercell(int rep_a, int rep_b, int rep_c);
  /// @brief Resets visual supercell replication back to 1x1x1.
  void handleResetVisualSupercell();
  /// @brief Returns current visual supercell replication counts [nx, ny, nz].
  [[nodiscard]] std::array<int, 3> visualSupercellDims() const noexcept {
    const std::scoped_lock lock(mutex_);
    return supercell_dims_;
  }
  /// @brief Applies a visual representation preset (0: Ball&Stick, 1: SpaceFilling, 2: Licorice, 3:
  /// Polyhedra).
  void handleSetRepresentationPreset(int preset_idx);
  /// @brief Returns active representation preset index.
  [[nodiscard]] int representationPreset() const noexcept {
    const std::scoped_lock lock(mutex_);
    return rep_preset_;
  }
  /// @brief Sets direct core atom coloring mode (0: Element CPK, 1: CN, 2: Displacement, 3:
  /// Z-Height).
  void handleSetAtomColorMode(int mode);
  /// @brief Returns active direct core atom coloring mode.
  [[nodiscard]] int atomColorMode() const noexcept {
    const std::scoped_lock lock(mutex_);
    return atom_color_mode_;
  }
  /// @brief Sets live WYSIWYG viewport background mode (0: Dark, 1: Paper White, 2: Light Gray).
  void handleSetViewportBackground(int bg_mode);
  /// @brief Sets live viewport lighting preset (0: Studio, 1: Flat Publication, 2: High Contrast).
  void handleSetLightingPreset(int preset_idx);
  /// @brief Toggles fading atomic displacement trails during multi-frame trajectory inspection.
  void handleToggleMotionTrails(bool enabled);
  /// @brief Queries whether trajectory motion trails are enabled.
  [[nodiscard]] bool isMotionTrailsEnabled() const noexcept {
    const std::scoped_lock lock(mutex_);
    return motion_trails_enabled_;
  }
  /// @brief Sets uniform atom ball radius scaling multiplier [0.05, 2.0].
  void setAtomScale(float scale);
  /// @brief Gets current uniform atom ball radius scaling multiplier.
  [[nodiscard]] float atomScale() const noexcept;
  /// @brief Sets the uniform bond cylinder radius in Angstroms [0.02, 0.40].
  void setBondRadius(float radius);
  /// @brief Queries the active bond cylinder radius in Angstroms.
  [[nodiscard]] float bondRadius() const noexcept {
    const std::scoped_lock lock(mutex_);
    return bond_radius_;
  }

  // --- Overlays, Slab Clipping & Element Visibility ---

  /// @brief Toggles hide/show visibility for all atoms of a chemical element symbol.
  void handleToggleElementVisibility(const std::string &symbol);
  /// @brief Restores visibility of all chemical elements.
  void handleShowAllElements();
  /// @brief Applies oblique slice plane, 3D mesh/arrow layer settings, and annotation toggles.
  void handleSetSceneOverlays(const SceneOverlaysConfig &config);
  /// @brief Resets oblique slice plane and 3D overlay settings to defaults.
  void handleResetSceneOverlays();
  /// @brief Updates X/Y/Z normalized slab clipping bounds and re-renders.
  void setSlabClipConfig(const SlabClipConfig &config);
  /// @brief Resets slab clipping bounds to [0, 1] and disables clipping.
  void resetSlabClip();
  /// @brief Returns the current slab clipping configuration.
  [[nodiscard]] SlabClipConfig slabClipConfig() const noexcept {
    const std::scoped_lock lock(mutex_);
    return slab_clip_;
  }

  // --- Atom Picking, Inspection, Measurement & Radial Brush ---

  /// @brief Performs ray-sphere atom picking at normalized viewport coordinates [0, 1].
  void handlePickAtom(float norm_x, float norm_y);
  /// @brief Clears the currently inspected atom selection and removes inspection highlights.
  void clearPickedAtom();
  /// @brief Returns the currently picked atom index, if any.
  [[nodiscard]] std::optional<std::size_t> pickedAtomIndex() const noexcept {
    const std::scoped_lock lock(mutex_);
    return picked_atom_index_;
  }
  /// @brief Sets coordination-shell isolation mode around the picked atom (0: Off, 1: 1st, 2: 2nd).
  void handleSetIsolateShellMode(int mode);
  /// @brief Returns active coordination-shell isolation mode (0: Off, 1: 1st, 2: 2nd).
  [[nodiscard]] int isolateShellMode() const noexcept {
    const std::scoped_lock lock(mutex_);
    return isolate_shell_mode_;
  }
  /// @brief Performs lightweight hover ray-picking for micro-tooltip feedback without re-rendering.
  void handleHoverAtom(float norm_x, float norm_y);
  /// @brief Clears the active hover micro-tooltip.
  void clearHoverAtom();
  /// @brief Picks an atom for the 3D distance/angle ruler (up to 3 atoms, Shift+Click).
  void handleMeasureAtom(float norm_x, float norm_y);
  /// @brief Clears active 3D distance/angle measurement atoms and guide lines.
  void clearMeasurement();
  /// @brief Returns currently measured atom indices (0..3).
  [[nodiscard]] std::vector<std::size_t> measuredAtomIndices() const {
    const std::scoped_lock lock(mutex_);
    return measured_atom_indices_;
  }
  /// @brief Sets or clears the Dual-View radial-shell brushing distance from g(r) hover.
  void setRadialBrushDistance(std::optional<double> r_angstrom);

  // --- Trajectory Playback, Pipeline & Distribution HUD ---

  /// @brief Updates active atomic structure from loaded Cell.
  void setCell(const core::Cell &cell);
  /// @brief Updates active trajectory dataset.
  void setTrajectory(std::shared_ptr<const core::Trajectory> trajectory);
  /// @brief Applies an evaluated modifier PipelineState to the live 3D scene without resetting
  /// camera.
  void applyPipelineState(const pipeline::PipelineState &state);
  /// @brief Seeks to target zero-based frame index in active trajectory.
  void handleSeekFrame(int frame_index);
  /// @brief Steps forward or backward through trajectory frames.
  void handleStepFrame(bool forward);
  /// @brief Sets the active trajectory sub-range loop window [start_frame, end_frame].
  void handleSetLoopRange(int start_frame, int end_frame);
  /// @brief Returns the active trajectory loop range [start_frame, end_frame].
  [[nodiscard]] std::pair<int, int> loopRange() const noexcept {
    const std::scoped_lock lock(mutex_);
    return {loop_start_frame_, loop_end_frame_};
  }
  /// @brief Updates the covalent radius scaling factor used for bond generation.
  void updateBondCutoffScale(double cutoff_scale);
  /// @brief Recomputes 3D scene bonds using the current BondCutoffMatrix and cutoff scale.
  void refreshBonds();
  /// @brief Sets or updates the trajectory-wide per-frame distribution store.
  void setDistributionStore(std::shared_ptr<const analysis::PerFrameDistributionStore> store);
  /// @brief Returns active per-frame distribution store if available.
  [[nodiscard]] std::shared_ptr<const analysis::PerFrameDistributionStore>
  distributionStore() const noexcept {
    const std::scoped_lock lock(mutex_);
    return distribution_store_;
  }
  /// @brief Selects active distribution metric displayed in 3D viewer mini-chart HUD.
  void handleSelectDistributionMetric(int metric_index);
  /// @brief Toggles visibility of the distribution mini-chart HUD.
  void handleToggleDistributionHUD(bool visible);
  /// @brief Queries whether the distribution mini-graph HUD is currently visible.
  [[nodiscard]] bool isDistributionHUDVisible() const noexcept {
    const std::scoped_lock lock(mutex_);
    return dist_hud_visible_;
  }
  /// @brief Sets custom plot configuration / limits for a distribution metric on the HUD.
  void setMetricPlotLimits(analysis::DistributionMetric metric,
                           const render3d::MiniPlotConfig &config);
  /// @brief Renders and synchronizes the active frame mini-chart with the Slint UI.
  void syncDistributionHUDToWindow();

  // --- Render Studio, Quad View & Exports ---

  /// @brief Exports a high-resolution offscreen 3D viewport snapshot to a PNG file.
  [[nodiscard]] bool exportSnapshotPng(const std::string &filepath, int scale_idx = 1,
                                       int bg_mode = 0, std::uint32_t *out_width = nullptr,
                                       std::uint32_t *out_height = nullptr);
  /// @brief Exports all frames of the loaded trajectory as a PNG-sequence ZIP or Animated GIF.
  [[nodiscard]] bool exportTrajectoryAnimation(const std::string &filepath, bool as_gif,
                                               int fps = 15, int bg_mode = 0,
                                               std::size_t *out_frames = nullptr);
  /// @brief Toggles 2x2 Quad multi-viewport mode (Perspective + XY/XZ/YZ synced ortho).
  void handleToggleQuadView(bool enabled);
  /// @brief Runs PublicationRayTracer asynchronously and displays preview in the live 3D viewport.
  void handleRayTracePreview(int spp, int ao_samples, float ao_strength, float roughness,
                             float dof_aperture);
  /// @brief Runs PublicationRayTracer asynchronously at scale x viewport and saves a PNG figure.
  void handleRayTraceExportPng(const std::string &filepath, int scale, int spp, int ao_samples,
                               float ao_strength, float roughness, float dof_aperture);
  /// @brief Appends the current camera pose as a new keyframe on the animation timeline.
  void handleAddCameraKeyframe();
  /// @brief Generates a smooth 360-degree turntable orbit timeline from the current camera.
  void handleMakeOrbitTimeline(float duration_sec);
  /// @brief Clears all keyframes from the animation timeline.
  void handleClearCameraTimeline();
  /// @brief Exports a smooth Catmull-Rom camera timeline movie to MP4, WebM, or RawRGBA.
  void handleExportVideo(const std::string &filepath, int codec, int fps, float duration_sec);
  /// @brief Exports the active 3D surface mesh or DXA line network to VTK, OBJ, or glTF 2.0.
  [[nodiscard]] bool exportMesh3D(const std::string &filepath, int format);

  // --- Phase Search & Descriptor Bridge ---

  /// @brief Enables or disables phase search halo visualization.
  void setPhaseSearchEnabled(bool enabled);
  /// @brief Queries whether phase search halo visualization is active.
  [[nodiscard]] bool isPhaseSearchEnabled() const noexcept;
  /// @brief Sets the active Steinhardt order parameter descriptor.
  void setPhaseDescriptor(PhaseDescriptor descriptor);
  /// @brief Gets current active Steinhardt order parameter descriptor.
  [[nodiscard]] PhaseDescriptor phaseDescriptor() const noexcept;
  /// @brief Applies a crystal structure preset and auto-configures thresholds.
  void setCrystalPreset(CrystalPreset preset);
  /// @brief Gets current crystal preset mode.
  [[nodiscard]] CrystalPreset crystalPreset() const noexcept;
  /// @brief Sets filtering threshold boundaries [min_threshold, max_threshold].
  void setPhaseThresholds(float min_threshold, float max_threshold);
  /// @brief Gets current lower scalar threshold.
  [[nodiscard]] float phaseMinThreshold() const noexcept;
  /// @brief Gets current upper scalar threshold.
  [[nodiscard]] float phaseMaxThreshold() const noexcept;
  /// @brief Sets scientific colormap for halo gradient.
  void setPhaseColormap(plotters::ColormapType colormap);
  /// @brief Gets active colormap type.
  [[nodiscard]] plotters::ColormapType phaseColormap() const noexcept;
  /// @brief Sets halo alpha glow intensity [0.1, 1.0].
  void setPhaseHaloIntensity(float intensity);
  /// @brief Gets current halo intensity factor.
  [[nodiscard]] float phaseHaloIntensity() const noexcept;
  /// @brief Sets halo radius multiplier ratio [1.0, 5.0].
  void setPhaseHaloRadiusRatio(float ratio);
  /// @brief Gets current halo radius ratio.
  [[nodiscard]] float phaseHaloRadiusRatio() const noexcept;
  /// @brief Toggles ghosting/dimming of atoms outside threshold boundaries.
  void setPhaseDimNonMatching(bool dim);
  /// @brief Queries whether non-matching atom dimming is enabled.
  [[nodiscard]] bool isPhaseDimNonMatching() const noexcept;
  /// @brief Toggles hiding/culling of atoms outside threshold boundaries.
  void setPhaseHideNonMatching(bool hide);
  /// @brief Queries whether non-matching atom hiding is enabled.
  [[nodiscard]] bool isPhaseHideNonMatching() const noexcept;
  /// @brief Gets snapshot copy of entire phase search configuration bundle.
  [[nodiscard]] PhaseSearchSettings phaseSearchSettings() const noexcept;
  /// @brief Retrieves latest computed 1D distribution histogram.
  [[nodiscard]] PhaseHistogram phaseHistogram() const;
  /// @brief Enables or disables 2D joint distribution filtering mode.
  void setPhase2DMode(bool is_2d);
  /// @brief Queries whether 2D phase search mode is active.
  [[nodiscard]] bool isPhase2DMode() const noexcept;
  /// @brief Sets active Y-axis descriptor for 2D mode.
  void setPhaseDescriptorY(PhaseDescriptor desc_y);
  /// @brief Gets active Y-axis order descriptor.
  [[nodiscard]] PhaseDescriptor phaseDescriptorY() const noexcept;
  /// @brief Sets 2D bounding box thresholds [min_x, max_x] x [min_y, max_y].
  void setPhaseThresholds2D(float min_x, float max_x, float min_y, float max_y);
  /// @brief Gets current lower scalar threshold on Y.
  [[nodiscard]] float phaseMinThresholdY() const noexcept;
  /// @brief Gets current upper scalar threshold on Y.
  [[nodiscard]] float phaseMaxThresholdY() const noexcept;
  /// @brief Retrieves latest computed 64x64 2D joint distribution heatmap.
  [[nodiscard]] PhaseHeatmap2D phaseHeatmap() const;
  /// @brief Exports the active 2D heatmap to a PNG image file.
  bool exportHeatmapPng(const std::string &filepath = "");
  /// @brief Pushes current phase search settings, colormap texture, and histogram telemetry to UI.
  void syncPhaseSearchToWindow();
  /// @brief Accesses reference to the frame phase descriptors LRU cache.
  [[nodiscard]] PhaseDescriptorsLRUCache &lruCache() noexcept { return phase_service_->lruCache(); }
  /// @brief Accesses const reference to the frame phase descriptors LRU cache.
  [[nodiscard]] const PhaseDescriptorsLRUCache &lruCache() const noexcept {
    return phase_service_->lruCache();
  }
  /// @brief Synchronously computes or retrieves phase descriptors for a frame.
  [[nodiscard]] std::shared_ptr<const FramePhaseDescriptors>
  getOrComputeDescriptors(std::size_t frame_index);
  /// @brief Synchronously computes or retrieves Steinhardt parameters for a frame.
  [[nodiscard]] std::shared_ptr<const calculators::SteinhardtCalculator::SteinhardtParams>
  getOrComputeSteinhardt(std::size_t frame_index);

private:
  void requestPhaseCalculation(std::size_t frame_index);
  [[nodiscard]] bool canAdvancePlaybackFrameLocked(bool forward) const;
  void startCameraAnimationLocked(const math::Vector3<float> &target, float distance,
                                  float azimuth_deg, float elevation_deg);
  void cancelCameraAnimationLocked();
  void updateScenePhaseVisuals();
  void updateScenePhaseVisualsLocked();
  void applyAtomInspectionHighlightLocked();
  void applyMeasurementHighlightLocked();
  void applyRadialBrushHighlightLocked(std::size_t &matched_atoms);
  void applyElementVisibilityLocked();
  void applySlabClippingLocked();
  void applySceneOverlaysLocked();
  void syncSceneOverlaysToWindow();
  void syncRenderStudioToWindow(bool busy, const std::string &status_text);
  void applyCoreAtomColoringLocked();
  void applyPolyhedraLocked();
  void applyMotionTrailsLocked();
  void syncInspectedAtomToWindow();
  void syncMeasurementToWindow();
  void syncCameraBookmarksToWindow();
  [[nodiscard]] const analysis::BondCutoffMatrix *activeBondCutoffsLocked() const noexcept {
    return options_.bond_cutoffs.empty() ? nullptr : &options_.bond_cutoffs;
  }
  void syncElementLegendToWindow();

  template <typename F> void safeInvokeOnWindow(F &&action) {
    if (std::this_thread::get_id() == main_thread_id_) {
      action();
    } else {
      slint::invoke_from_event_loop([alive = alive_, callback = std::forward<F>(action)] mutable {
        if (alive && alive->load()) {
          callback();
        }
      });
    }
  }

  ::AppWindow &window_;
  [[maybe_unused]] const ProgramOptions &options_;

  std::shared_ptr<std::atomic<bool>> alive_;
  std::unique_ptr<Structure3DRenderPipeline> render_pipeline_;
  std::unique_ptr<PhaseSearchService> phase_service_;
  std::shared_ptr<render3d::Scene3D> scene_;
  std::shared_ptr<render3d::Scene3D> published_scene_;
  bool scene_dirty_{true};
  render3d::Camera3D camera_;
  render3d::TrajectoryStreamer streamer_;
  render3d::ViewportDimensions viewport_dims_{.width = 800, .height = 600};

  bool is_active_{false};
  bool render_bonds_{true};
  bool render_wireframe_{true};
  bool in_cell_mode_{true};
  bool depth_cueing_{true};
  bool ssao_enabled_{true};
  bool is_interacting_{false};
  std::array<int, 3> supercell_dims_{1, 1, 1};
  CameraAnimState camera_anim_{};
  std::unordered_set<std::string> hidden_elements_;
  double bond_cutoff_scale_{1.05};
  float bond_radius_{0.12F};
  core::Cell current_cell_;
  std::shared_ptr<const core::Trajectory> current_trajectory_;

  std::shared_ptr<const analysis::PerFrameDistributionStore> distribution_store_;
  analysis::DistributionMetric active_dist_metric_{analysis::DistributionMetric::RDF};
  std::array<render3d::MiniPlotConfig, 4> metric_plot_configs_{};
  bool dist_hud_visible_{true};

  std::optional<std::size_t> picked_atom_index_;
  int isolate_shell_mode_{0};
  std::vector<std::size_t> measured_atom_indices_;
  SlabClipConfig slab_clip_{};
  SceneOverlaysConfig overlays_cfg_{};
  std::vector<render3d::ArrowInstance> cached_pipeline_arrows_;
  render3d::CameraTimeline camera_timeline_;
  bool quad_view_enabled_{false};
  std::string perf_badge_{"Ready"};
  std::atomic<bool> studio_busy_{false};
  std::jthread studio_worker_;
  std::optional<double> radial_brush_r_;
  std::vector<CameraBookmark> camera_bookmarks_;
  int next_bookmark_id_{1};
  int loop_start_frame_{0};
  int loop_end_frame_{-1};
  int rep_preset_{0};
  int atom_color_mode_{0};
  int viewport_bg_mode_{0};
  int lighting_preset_{0};
  bool motion_trails_enabled_{false};

  mutable std::mutex mutex_;
  std::thread::id main_thread_id_{std::this_thread::get_id()};
};

} // namespace correlation::app
