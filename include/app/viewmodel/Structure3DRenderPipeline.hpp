/**
 * @file Structure3DRenderPipeline.hpp
 * @brief Background asynchronous rendering pipeline and LOD controller for 3D structure
 * visualization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "app/viewmodel/PhaseSearchTypes.hpp"
#include "render3d/Camera3D.hpp"
#include "render3d/IRenderEngine.hpp"
#include "render3d/LodController.hpp"
#include "render3d/Scene3D.hpp"
#include <slint.h>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <string>
#include <thread>

namespace correlation::app {

/**
 * @struct RenderPipelineSnapshot
 * @brief Thread-safe capture of parameters required to render a 3D structure frame.
 */
struct RenderPipelineSnapshot {
  render3d::Camera3D camera;                ///< Camera viewing transform snapshot.
  std::shared_ptr<render3d::Scene3D> scene; ///< Molecular scene geometry to render.
  bool is_active{false};                    ///< Viewport active visibility flag.
  bool render_bonds{true};                  ///< Covalent bond rendering toggle.
  bool render_wireframe{true};              ///< Unit cell wireframe toggle.
  bool depth_cueing{true};                  ///< Atmospheric depth cueing toggle.
  bool ssao_enabled{true};                  ///< Screen-space ambient occlusion toggle.
  bool is_interacting{false};               ///< True during active user orbit/pan drag.
  bool quad_view_enabled{false};            ///< True to render 2x2 Quad multi-viewport layout.
  render3d::RgbaColor background_color{.r = 25, .g = 25, .b = 31, .a = 255};
  render3d::LightingPreset lighting_preset{render3d::LightingPreset::Studio};

  // GPU Halo Highlight configuration
  bool gpu_halos_enabled{false};
  PhaseDescriptor phase_descriptor{PhaseDescriptor::Q6Bar};
  float phase_min_threshold{0.46F};
  float phase_max_threshold{0.58F};
  float phase_halo_ratio{2.70F};
  float phase_halo_intensity{0.85F};
  std::array<float, 4> phase_halo_color{1.0F, 0.84F, 0.0F, 1.0F};
  bool phase_dim_non_matching{false};
  bool phase_hide_non_matching{false};
};

/**
 * @class Structure3DRenderPipeline
 * @brief Manages background 3D offscreen rendering worker thread, LOD evaluation, and Slint image
 * dispatch.
 */
class Structure3DRenderPipeline {
public:
  using FrameDispatchedCallback = std::function<void(const slint::Image &)>;
  using TelemetryCallback = std::function<void(double frame_ms, render3d::LodLevel lod, bool quad)>;

  /**
   * @brief Sets an optional throttled frame-timing / LOD telemetry callback.
   */
  void setTelemetryCallback(TelemetryCallback callback);

  /**
   * @brief Constructs pipeline and starts background rendering worker thread.
   * @param[in] callback Callback invoked with rendered Slint image on Slint event loop.
   * @param[in] alive Liveness flag to avoid dispatching after parent controller destruction.
   * @param[in] engine Optional custom IRenderEngine instance (defaults to auto backend).
   */
  explicit Structure3DRenderPipeline(FrameDispatchedCallback callback,
                                     std::shared_ptr<std::atomic<bool>> alive = nullptr,
                                     std::unique_ptr<render3d::IRenderEngine> engine = nullptr);

  /**
   * @brief Destructor. Signals stop condition and joins worker thread safely.
   */
  ~Structure3DRenderPipeline();

  Structure3DRenderPipeline(const Structure3DRenderPipeline &) = delete;
  Structure3DRenderPipeline &operator=(const Structure3DRenderPipeline &) = delete;
  Structure3DRenderPipeline(Structure3DRenderPipeline &&) = delete;
  Structure3DRenderPipeline &operator=(Structure3DRenderPipeline &&) = delete;

  /**
   * @brief Initializes the rendering engine and framebuffer with dimensions.
   * @param[in] dimensions Viewport dimensions in pixels.
   */
  void initialize(const render3d::ViewportDimensions &dimensions);

  /**
   * @brief Resizes the underlying framebuffer and viewport.
   * @param[in] dimensions New viewport dimensions.
   */
  void resize(const render3d::ViewportDimensions &dimensions);

  /**
   * @brief Updates active render parameters and triggers an asynchronous frame redraw.
   * @param[in] snapshot Snapshot bundle containing camera, scene, and feature toggles.
   * @param[in] immediate If true, signals worker without debounce delay.
   */
  void updateSnapshot(const RenderPipelineSnapshot &snapshot, bool immediate = false);

  /**
   * @brief Schedules an asynchronous 3D frame redraw with currently stored parameters.
   * @param[in] immediate If true, signals worker without debounce delay.
   */
  void requestRender(bool immediate = false);

  /**
   * @brief Current viewport pixel dimensions.
   * @return Viewport dimensions.
   */
  [[nodiscard]] render3d::ViewportDimensions dimensions() const noexcept;

  /**
   * @brief Checks if the pipeline viewport is currently active.
   * @return True if active.
   */
  [[nodiscard]] bool isActive() const noexcept;

  /**
   * @brief Sets viewport active status.
   * @param[in] active True if viewport is visible and receiving updates.
   */
  void setActive(bool active) noexcept;

  /**
   * @brief Human-readable name of the active rendering backend.
   * @return Backend name string, or "None" if uninitialized.
   */
  [[nodiscard]] std::string backendName() const;

  /**
   * @brief Human-readable name of the active rendering device (GPU or CPU).
   * @return Device name string, or "None" if uninitialized.
   */
  [[nodiscard]] std::string deviceName() const;

  /**
   * @brief Checks whether the active rendering backend is GPU-accelerated.
   * @return True if hardware-accelerated (e.g. Vulkan GPU), false otherwise.
   */
  [[nodiscard]] bool isHardwareAccelerated() const noexcept;

  /**
   * @brief Renders a high-resolution offscreen snapshot without disturbing the live viewport.
   * @param[in] snapshot Render configuration and scene snapshot.
   * @param[in] dims Target snapshot pixel dimensions.
   * @param[in] bg_color Clear/background color (use a=0 for transparent).
   * @return Contiguous RGBA8 pixel buffer (empty on failure).
   */
  [[nodiscard]] static std::vector<std::uint8_t>
  renderSnapshotOffscreen(const RenderPipelineSnapshot &snapshot,
                          const render3d::ViewportDimensions &dims,
                          const render3d::RgbaColor &bg_color);

private:
  void renderLoop();
  [[nodiscard]] bool waitForNextSnapshot(RenderPipelineSnapshot &out_snapshot,
                                         render3d::ViewportDimensions &out_dims,
                                         bool &out_need_reinit);
  void renderSingleFrame(const RenderPipelineSnapshot &snapshot,
                         const render3d::ViewportDimensions &target_dims);
  void dispatchFrame(const std::uint8_t *pixel_data, std::uint32_t width, std::uint32_t height);

  FrameDispatchedCallback callback_;
  TelemetryCallback telemetry_callback_;
  std::chrono::steady_clock::time_point last_telemetry_time_;
  std::shared_ptr<std::atomic<bool>> alive_;
  render3d::ViewportDimensions viewport_dims_{.width = 800, .height = 600};
  render3d::LodController lod_controller_;
  std::unique_ptr<render3d::IRenderEngine> engine_;

  mutable std::mutex mutex_;
  std::condition_variable cv_;
  RenderPipelineSnapshot current_snapshot_;
  std::chrono::steady_clock::time_point last_interaction_time_;
  bool render_pending_{false};
  bool reinit_pending_{false};
  std::atomic<bool> stop_worker_{false};
  std::jthread render_worker_;
};

} // namespace correlation::app
