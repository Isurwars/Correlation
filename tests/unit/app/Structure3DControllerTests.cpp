/**
 * @file Structure3DControllerTests.cpp
 * @brief Unit tests for Structure3DController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/core/AppOptions.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <optional>
#include <stdexcept>
#include <thread>

#ifdef _WIN32
#define NOMINMAX
#include <Windows.h>

using correlation::real_t;
#endif

namespace correlation::app {
namespace {

core::Cell createTestCell(float offset = 0.0F) {
  core::Cell cell(correlation::math::Vector3<real_t>{15.0F, 0.0F, 0.0F},
                  correlation::math::Vector3<real_t>{0.0F, 15.0F, 0.0F},
                  correlation::math::Vector3<real_t>{0.0F, 0.0F, 15.0F});
  cell.addAtom("Si", correlation::math::Vector3<real_t>{offset, 0.0F, 0.0F});
  cell.addAtom("O", correlation::math::Vector3<real_t>{1.6F + offset, 0.0F, 0.0F});
  cell.addAtom("O", correlation::math::Vector3<real_t>{0.0F, 1.6F + offset, 0.0F});
  return cell;
}

class Structure3DControllerTests : public ::testing::Test {
public:
  [[nodiscard]] AppWindow &window() {
    if (!window_.has_value()) {
      throw std::runtime_error("Window is not initialized");
    }
    return **window_;
  }

protected:
  void SetUp() override {
#ifndef _WIN32
    setenv("SLINT_BACKEND", "software", 1);
#else
    _putenv_s("SLINT_BACKEND", "software");
#endif
    window_.emplace(AppWindow::create());
  }

private:
  std::optional<slint::ComponentHandle<AppWindow>> window_;
};

TEST_F(Structure3DControllerTests, InitializationAndDefaults) {
  const ProgramOptions options;
  const Structure3DController controller(window(), options);

  EXPECT_FALSE(controller.is3DModeActive());
  EXPECT_EQ(controller.scene(), nullptr);
  EXPECT_GT(controller.camera().fov(), 0.0F);
}

TEST_F(Structure3DControllerTests, ViewportResize) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  controller.handleViewportResized(1024.0F, 768.0F);
  EXPECT_NEAR(controller.camera().aspectRatio(), 1024.0F / 768.0F, 0.01F);

  // Resize below minimum threshold should be ignored
  const float aspect_before = controller.camera().aspectRatio();
  controller.handleViewportResized(5.0F, 5.0F);
  EXPECT_FLOAT_EQ(controller.camera().aspectRatio(), aspect_before);
}

TEST_F(Structure3DControllerTests, CameraNavigation) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const float initial_azimuth = controller.camera().azimuth();
  controller.handleRotate(15.0F, 10.0F);
  EXPECT_NE(controller.camera().azimuth(), initial_azimuth);

  const auto initial_target = controller.camera().target();
  controller.handlePan(5.0F, -5.0F);
  EXPECT_NE(controller.camera().target().x(), initial_target.x());

  const float initial_distance = controller.camera().distance();
  controller.handleZoom(1.5F);
  EXPECT_LT(controller.camera().distance(), initial_distance);
}

TEST_F(Structure3DControllerTests, SetCellAndResetView) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell = createTestCell();
  controller.setCell(cell);

  ASSERT_NE(controller.scene(), nullptr);
  EXPECT_EQ(controller.scene()->atoms().size(), 3UL);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 0);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_total_frames(), 1);

  controller.handleResetView();
  EXPECT_GT(controller.camera().distance(), 0.0F);
}

TEST_F(Structure3DControllerTests, FeatureToggles) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  controller.handleToggleBonds(false);
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_bonds_enabled());

  controller.handleToggleBonds(true);
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_bonds_enabled());

  controller.handleToggleWireframe(false);
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_wireframe_enabled());

  controller.handleToggleWireframe(true);
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_wireframe_enabled());

  // In-cell mode defaults to true
  EXPECT_TRUE(controller.isInCell());
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_in_cell());

  controller.handleToggleInCell(false);
  EXPECT_FALSE(controller.isInCell());
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_in_cell());

  controller.handleToggleInCell(true);
  EXPECT_TRUE(controller.isInCell());
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_in_cell());

  // Isometric mode defaults to false (Perspective)
  EXPECT_FALSE(controller.isIsometric());
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_isometric());

  controller.handleToggleProjection(true);
  EXPECT_TRUE(controller.isIsometric());
  EXPECT_TRUE(controller.camera().isOrthographic());
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_isometric());

  controller.handleToggleProjection(false);
  EXPECT_FALSE(controller.isIsometric());
  EXPECT_FALSE(controller.camera().isOrthographic());
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_isometric());
}

TEST_F(Structure3DControllerTests, TrajectoryNavigation) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell1 = createTestCell(0.0F);
  const auto cell2 = createTestCell(0.5F);
  const auto traj = std::make_shared<core::Trajectory>(std::vector<core::Cell>{cell1, cell2}, 1.0F);

  controller.setTrajectory(traj);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_total_frames(), 2);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 0);
  ASSERT_NE(controller.scene(), nullptr);
  ASSERT_FALSE(controller.scene()->bonds().empty());
  EXPECT_NEAR(controller.scene()->bonds()[0].start.x(), 0.0F, 1e-4F);

  // Stepping forward updates both frame index and bond positions to frame 1
  controller.handleStepFrame(true);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 1);
  ASSERT_FALSE(controller.scene()->bonds().empty());
  EXPECT_NEAR(controller.scene()->bonds()[0].start.x(), 0.5F, 1e-4F);

  // Stepping backward restores frame 0 and updates bonds back to frame 0
  controller.handleStepFrame(false);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 0);
  ASSERT_FALSE(controller.scene()->bonds().empty());
  EXPECT_NEAR(controller.scene()->bonds()[0].start.x(), 0.0F, 1e-4F);

  // Seeking directly to frame 1 updates bond positions
  controller.handleSeekFrame(1);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 1);
  ASSERT_FALSE(controller.scene()->bonds().empty());
  EXPECT_NEAR(controller.scene()->bonds()[0].start.x(), 0.5F, 1e-4F);

  // Scaling cutoff updates bonds in scene
  controller.updateBondCutoffScale(1.5);
  ASSERT_FALSE(controller.scene()->bonds().empty());
}

TEST_F(Structure3DControllerTests, ActivationAndRendering) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell = createTestCell();
  controller.setCell(cell);

  controller.set3DModeActive(true);
  EXPECT_TRUE(controller.is3DModeActive());

  controller.requestRender(true);

  // Allow background worker thread to process at least one frame
  std::this_thread::sleep_for(std::chrono::milliseconds(50));

  controller.set3DModeActive(false);
  EXPECT_FALSE(controller.is3DModeActive());
}

TEST_F(Structure3DControllerTests, ConcurrentResizeAndTrajectoryRenderDoesNotCrash) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);

  const auto cell1 = createTestCell(0.0F);
  const auto cell2 = createTestCell(0.5F);
  const auto traj = std::make_shared<core::Trajectory>(std::vector<core::Cell>{cell1, cell2}, 1.0F);

  controller.setTrajectory(traj);
  controller.set3DModeActive(true);

  for (int i = 0; i < 20; ++i) {
    const float width = 640.0F + static_cast<float>((i % 5) * 32);
    const float height = 480.0F + static_cast<float>((i % 5) * 24);
    controller.handleViewportResized(width, height);
    controller.handleSeekFrame(i % 2);
    controller.requestRender(true);
    std::this_thread::sleep_for(std::chrono::milliseconds(2));
  }

  controller.set3DModeActive(false);
  EXPECT_FALSE(controller.is3DModeActive());
}

TEST_F(Structure3DControllerTests, SlabClippingAndResetCullsAndRestoresAtoms) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.setCell(createTestCell());

  ASSERT_NE(controller.scene(), nullptr);
  ASSERT_GE(controller.scene()->atoms().size(), 2U);

  controller.setSlabClipConfig(SlabClipConfig{
      .enabled = true,
      .x_min = 0.0F,
      .x_max = 0.05F,
      .y_min = 0.0F,
      .y_max = 1.0F,
      .z_min = 0.0F,
      .z_max = 1.0F,
  });

  const auto &atoms_after_clip = controller.scene()->atoms();
  const bool any_culled = std::ranges::any_of(
      atoms_after_clip, [](const auto &atom) { return atom.dim_factor <= 0.0F; });
  EXPECT_TRUE(any_culled);

  controller.resetSlabClip();
  EXPECT_FALSE(controller.slabClipConfig().enabled);
  const bool all_visible = std::ranges::all_of(
      controller.scene()->atoms(), [](const auto &atom) { return atom.dim_factor > 0.0F; });
  EXPECT_TRUE(all_visible);
}

TEST_F(Structure3DControllerTests, RadialBrushAndCameraHudUpdateWindowState) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.setCell(createTestCell());

  controller.handleRotate(15.0F, 10.0F);
  const auto hud = window().global<Structure3DState>().get_structure_3d_camera_hud();
  EXPECT_GT(hud.scale_bar_px, 0.0F);
  EXPECT_FALSE(std::string_view(hud.scale_bar_label.data()).empty());

  controller.setRadialBrushDistance(1.5);
  EXPECT_FALSE(std::string_view(
                   window().global<Structure3DState>().get_structure_3d_radial_brush_text().data())
                   .empty());

  controller.setRadialBrushDistance(std::nullopt);
  EXPECT_TRUE(std::string_view(
                  window().global<Structure3DState>().get_structure_3d_radial_brush_text().data())
                  .empty());
}

TEST_F(Structure3DControllerTests, DepthCueingToggleAndElementVisibility) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.setCell(createTestCell());

  EXPECT_TRUE(controller.isDepthCueingEnabled());
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_depth_cueing());
  controller.handleToggleDepthCueing(false);
  EXPECT_FALSE(controller.isDepthCueingEnabled());
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_depth_cueing());

  // Element legend populated with O (2) and Si (1)
  const auto legend = window().global<Structure3DState>().get_structure_3d_element_legend();
  ASSERT_NE(legend, nullptr);
  EXPECT_EQ(legend->row_count(), 2UL);
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_has_hidden_elements());

  // Hide O atoms; Si (index 0) stays visible, O (indices 1, 2) become hidden
  controller.handleToggleElementVisibility("O");
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_has_hidden_elements());
  EXPECT_GT(controller.scene()->atoms()[0].dim_factor, 0.0F);
  EXPECT_FLOAT_EQ(controller.scene()->atoms()[1].dim_factor, 0.0F);
  EXPECT_FLOAT_EQ(controller.scene()->atoms()[2].dim_factor, 0.0F);

  // Restore all elements
  controller.handleShowAllElements();
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_has_hidden_elements());
  EXPECT_GT(controller.scene()->atoms()[1].dim_factor, 0.0F);
}

TEST_F(Structure3DControllerTests, HiResSnapshotExportWritesValidPng) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.handleViewportResized(320.0F, 240.0F);
  controller.setCell(createTestCell());

  const auto tmp_png = std::filesystem::temp_directory_path() / "correlation_3d_snap_test.png";
  std::error_code err_code;
  std::filesystem::remove(tmp_png, err_code);

  std::uint32_t out_w = 0;
  std::uint32_t out_h = 0;
  EXPECT_TRUE(controller.exportSnapshotPng(tmp_png.string(), 0, 1, &out_w, &out_h));
  EXPECT_EQ(out_w, 320U);
  EXPECT_EQ(out_h, 240U);

  std::ifstream in_file(tmp_png, std::ios::binary);
  ASSERT_TRUE(in_file.is_open());
  std::array<char, 4> magic{};
  in_file.read(magic.data(), static_cast<std::streamsize>(magic.size()));
  EXPECT_EQ(static_cast<unsigned char>(magic[0]), 0x89U);
  EXPECT_EQ(magic[1], 'P');
  EXPECT_EQ(magic[2], 'N');
  EXPECT_EQ(magic[3], 'G');
  in_file.close();
  EXPECT_TRUE(std::filesystem::remove(tmp_png, err_code));
}

TEST_F(Structure3DControllerTests, VisualSupercellSsaoAndTrajectoryAnimationExport) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.handleViewportResized(320.0F, 240.0F);

  const auto traj = std::make_shared<core::Trajectory>();
  traj->addFrame(createTestCell(0.0F));
  traj->addFrame(createTestCell(0.4F));
  controller.setTrajectory(traj);

  // Verify SSAO toggle
  EXPECT_TRUE(controller.isSsaoEnabled());
  controller.handleToggleSsao(false);
  EXPECT_FALSE(controller.isSsaoEnabled());
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_ssao_enabled());

  // Verify visual supercell replication (2x1x1 doubles atom count without mutating source Cell)
  const auto tiled = controller.scene()->buildVisualSupercell(2, 1, 1);
  ASSERT_NE(tiled, nullptr);
  EXPECT_EQ(tiled->atoms().size(), controller.scene()->atoms().size() * 2UL);

  controller.handleSetVisualSupercell(2, 1, 1);
  EXPECT_EQ(controller.visualSupercellDims()[0], 2);
  controller.handleResetVisualSupercell();
  EXPECT_EQ(controller.visualSupercellDims()[0], 1);

  // Verify PNG-sequence ZIP export (PK magic header)
  const auto tmp_zip = std::filesystem::temp_directory_path() / "correlation_traj_test.zip";
  const auto tmp_gif = std::filesystem::temp_directory_path() / "correlation_traj_test.gif";
  std::error_code err_code;
  std::filesystem::remove(tmp_zip, err_code);
  std::filesystem::remove(tmp_gif, err_code);

  std::size_t exported_frames = 0;
  EXPECT_TRUE(
      controller.exportTrajectoryAnimation(tmp_zip.string(), false, 15, 0, &exported_frames));
  EXPECT_EQ(exported_frames, 2UL);
  {
    std::ifstream zip_in(tmp_zip, std::ios::binary);
    ASSERT_TRUE(zip_in.is_open());
    std::array<char, 2> magic{};
    zip_in.read(magic.data(), 2);
    EXPECT_EQ(magic[0], 'P');
    EXPECT_EQ(magic[1], 'K');
  }

  // Verify Animated GIF89a export (GIF89a header)
  exported_frames = 0;
  EXPECT_TRUE(
      controller.exportTrajectoryAnimation(tmp_gif.string(), true, 15, 0, &exported_frames));
  EXPECT_EQ(exported_frames, 2UL);
  {
    std::ifstream gif_in(tmp_gif, std::ios::binary);
    ASSERT_TRUE(gif_in.is_open());
    std::array<char, 6> magic{};
    gif_in.read(magic.data(), 6);
    EXPECT_EQ(std::string_view(magic.data(), 6), "GIF89a");
  }

  EXPECT_TRUE(std::filesystem::remove(tmp_zip, err_code));
  EXPECT_TRUE(std::filesystem::remove(tmp_gif, err_code));
}

TEST_F(Structure3DControllerTests, CameraPresetFlipsToNegativeAxisOnSecondClick) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.setCell(createTestCell());

  // First click on Z preset (0) -> +Z (+89 deg elevation)
  controller.handleSetCameraPreset(0);
  std::this_thread::sleep_for(std::chrono::milliseconds(250));
  controller.tickCameraAnimation();
  EXPECT_NEAR(controller.camera().elevation(), 89.0F, 0.5F);

  // Second click on Z preset (0) while aligned -> flips to -Z (-89 deg elevation)
  controller.handleSetCameraPreset(0);
  std::this_thread::sleep_for(std::chrono::milliseconds(250));
  controller.tickCameraAnimation();
  EXPECT_NEAR(controller.camera().elevation(), -89.0F, 0.5F);

  // Rapid double-click on Y preset (1) flips mid-animation to -Y (180 deg azimuth)
  controller.handleSetCameraPreset(1);
  controller.handleSetCameraPreset(1);
  std::this_thread::sleep_for(std::chrono::milliseconds(250));
  controller.tickCameraAnimation();
  EXPECT_NEAR(std::abs(controller.camera().azimuth()), 180.0F, 0.5F);
  EXPECT_NEAR(controller.camera().elevation(), 0.0F, 0.5F);
}

TEST_F(Structure3DControllerTests, IsolateShellCameraBookmarksLoopRangeAndSlabGuides) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.handleViewportResized(320.0F, 240.0F);

  const auto traj = std::make_shared<core::Trajectory>();
  traj->addFrame(createTestCell(0.0F));
  traj->addFrame(createTestCell(0.2F));
  traj->addFrame(createTestCell(0.4F));
  traj->addFrame(createTestCell(0.6F));
  controller.setTrajectory(traj);

  // Camera bookmarks: save, recall, delete
  EXPECT_EQ(controller.cameraBookmarkCount(), 0UL);
  controller.handleRotate(25.0F, 15.0F);
  controller.handleSaveCameraBookmark();
  EXPECT_EQ(controller.cameraBookmarkCount(), 1UL);
  controller.handleRecallCameraBookmark(1);
  controller.handleDeleteCameraBookmark(1);
  EXPECT_EQ(controller.cameraBookmarkCount(), 0UL);

  // Loop sub-range clamping on step
  controller.handleSetLoopRange(1, 2);
  const auto [loop_lo, loop_hi] = controller.loopRange();
  EXPECT_EQ(loop_lo, 1);
  EXPECT_EQ(loop_hi, 2);
  controller.handleSeekFrame(1);
  controller.handleStepFrame(true);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 2);
  controller.handleStepFrame(true);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_current_frame(), 1);

  // Isolate shell mode clamps to [0, 2]
  controller.handleSetIsolateShellMode(1);
  EXPECT_EQ(controller.isolateShellMode(), 1);
  controller.handleSetIsolateShellMode(5);
  EXPECT_EQ(controller.isolateShellMode(), 2);
  controller.handleSetIsolateShellMode(0);
  EXPECT_EQ(controller.isolateShellMode(), 0);

  // Hover picking and clear do not crash
  controller.handleHoverAtom(0.5F, 0.5F);
  controller.clearHoverAtom();
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_hovered_atom().valid);

  // Slab clipping emits 12 wireframe guide box edges
  controller.setSlabClipConfig(SlabClipConfig{
      .enabled = true,
      .x_min = 0.1F,
      .x_max = 0.9F,
      .y_min = 0.0F,
      .y_max = 1.0F,
      .z_min = 0.0F,
      .z_max = 1.0F,
  });
  ASSERT_NE(controller.scene(), nullptr);
  EXPECT_GE(controller.scene()->guideLines().size(), 12UL);
}

TEST_F(Structure3DControllerTests, RepresentationPresetsCoreColoringTrailsAndMiniHud) {
  const ProgramOptions options;
  Structure3DController controller(window(), options);
  controller.handleViewportResized(320.0F, 240.0F);

  const auto traj = std::make_shared<core::Trajectory>();
  traj->addFrame(createTestCell(0.0F));
  traj->addFrame(createTestCell(0.3F));
  traj->addFrame(createTestCell(0.6F));
  controller.setTrajectory(traj);

  // Representation presets: SpaceFilling disables bonds, BallAndStick re-enables
  controller.handleSetRepresentationPreset(1);
  EXPECT_EQ(controller.representationPreset(), 1);
  EXPECT_FALSE(window().global<Structure3DState>().get_structure_3d_bonds_enabled());
  controller.handleSetRepresentationPreset(2);
  EXPECT_EQ(controller.representationPreset(), 2);
  EXPECT_TRUE(window().global<Structure3DState>().get_structure_3d_bonds_enabled());
  controller.handleSetRepresentationPreset(3);
  EXPECT_EQ(controller.representationPreset(), 3);
  controller.handleSetRepresentationPreset(0);

  // Direct core atom coloring modes (CPK -> CN -> Displacement -> Z-Height -> CPK)
  controller.handleSetAtomColorMode(1);
  EXPECT_EQ(controller.atomColorMode(), 1);
  controller.handleSetAtomColorMode(2);
  EXPECT_EQ(controller.atomColorMode(), 2);
  controller.handleSetAtomColorMode(3);
  EXPECT_EQ(controller.atomColorMode(), 3);
  controller.handleSetAtomColorMode(0);
  EXPECT_EQ(controller.atomColorMode(), 0);

  // WYSIWYG background & lighting presets
  controller.handleSetViewportBackground(1);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_viewport_bg(), 1);
  controller.handleSetLightingPreset(1);
  EXPECT_EQ(window().global<Structure3DState>().get_structure_3d_lighting_preset(), 1);

  // Motion trails emit polyline guide segments on frame > 0
  controller.handleSeekFrame(2);
  controller.handleToggleMotionTrails(true);
  EXPECT_TRUE(controller.isMotionTrailsEnabled());
  ASSERT_NE(controller.scene(), nullptr);
  EXPECT_FALSE(controller.scene()->guideLines().empty());
  controller.handleToggleMotionTrails(false);

  // Mini-HUD click triggers and clears radial shell brushing
  controller.handleMiniHudClick(0.25F);
  EXPECT_FALSE(std::string_view(
                   window().global<Structure3DState>().get_structure_3d_radial_brush_text().data())
                   .empty());
  controller.handleMiniHudClick(-1.0F);
  EXPECT_TRUE(std::string_view(
                  window().global<Structure3DState>().get_structure_3d_radial_brush_text().data())
                  .empty());
}

} // namespace
} // namespace correlation::app
