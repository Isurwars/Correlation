/**
 * @file MultiViewportTimelineTests.cpp
 * @brief Unit tests for CameraTimeline Catmull-Rom interpolation, 2x2 Quad MultiViewportRenderer,
 * and VideoExporter streaming.
 */

#include "core/Cell.hpp"
#include "render3d/CameraTimeline.hpp"
#include "render3d/MultiViewportRenderer.hpp"
#include "render3d/Scene3D.hpp"
#include "render3d/VideoExporter.hpp"

#include <gtest/gtest.h>

#include <chrono>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <string>
#include <vector>

using namespace correlation;
using namespace correlation::render3d;

TEST(CameraTimelineTests, CatmullRomInterpolatesSmoothOrbitAndEndpoints) {
  const auto orbit = CameraTimeline::makeOrbit({5.0F, 5.0F, 5.0F}, 18.0F, 20.0F, 4.0, 1.0F);
  EXPECT_EQ(orbit.keyframeCount(), 9U);
  EXPECT_DOUBLE_EQ(orbit.durationSec(), 4.0);

  const Camera3D start_cam = orbit.evaluate(0.0, 800.0F, 600.0F);
  const Camera3D q1_cam = orbit.evaluate(1.0, 800.0F, 600.0F);
  const Camera3D mid_cam = orbit.evaluate(2.0, 800.0F, 600.0F);
  const Camera3D end_cam = orbit.evaluate(4.0, 800.0F, 600.0F);

  EXPECT_NEAR(start_cam.azimuth(), 0.0F, 1e-3F);
  EXPECT_NEAR(q1_cam.azimuth(), 90.0F, 1e-2F);
  EXPECT_NEAR(mid_cam.azimuth(), 180.0F, 1e-2F);
  EXPECT_NEAR(end_cam.azimuth(), 0.0F, 1e-2F); // 360 deg wraps cleanly to 0 deg in Camera3D
  EXPECT_NEAR(mid_cam.distance(), 18.0F, 1e-2F);
  EXPECT_NEAR(mid_cam.elevation(), 20.0F, 1e-2F);
}

TEST(MultiViewportTests, Quad2x2CompositesFourSyncedViewsWithDividers) {
  core::Cell cell;
  cell.addAtom("Cu",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Fe",
               {static_cast<real_t>(2.2), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  const auto scene = Scene3D::fromCell(cell, 1.05, true, false);

  Camera3D primary;
  primary.setTarget({1.1F, 0.0F, 0.0F});
  primary.setDistance(8.0F);
  primary.setOrientation(35.0F, 25.0F);

  MultiViewportOptions opts;
  opts.layout = ViewportLayout::Quad2x2;
  opts.divider_px = 2U;
  opts.divider_color = {.r = 99, .g = 88, .b = 77, .a = 255};

  const auto img = MultiViewportRenderer::render(*scene, primary, 130U, 130U, opts);
  EXPECT_EQ(img.pane_count, 4U);
  EXPECT_EQ(img.rgba_pixels.size(), 130UL * 130UL * 4UL);

  // Center pixel (64, 64) lies on the 2px divider strip
  const std::size_t div_off = ((std::size_t{64U} * std::size_t{130U}) + std::size_t{64U}) * 4U;
  EXPECT_EQ(img.rgba_pixels[div_off + 0U], 99U);
  EXPECT_EQ(img.rgba_pixels[div_off + 1U], 88U);
  EXPECT_EQ(img.rgba_pixels[div_off + 2U], 77U);
}

TEST(VideoExporterTests, StreamsRawRgbaAnimationFramesCleanly) {
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto out_path = std::filesystem::temp_directory_path() /
                        ("correlation_video_test_" + std::to_string(stamp) + ".rgba");

  VideoExportOptions opts;
  opts.width = 16U;
  opts.height = 12U;
  opts.fps = 24U;
  opts.codec = VideoCodec::RawRgbaSequence;

  const std::vector<std::uint8_t> frame_buf(16UL * 12UL * 4UL, 128U);
  const auto report = VideoExporter::exportAnimation(
      out_path, 5U, [&](std::size_t /*frame*/) { return std::span<const std::uint8_t>(frame_buf); },
      opts);

  ASSERT_TRUE(report.has_value()) << report.error();
  EXPECT_EQ(report->frames_written, 5U);
  EXPECT_EQ(report->bytes_written, 5UL * 16UL * 12UL * 4UL);
  EXPECT_TRUE(std::filesystem::exists(out_path));
  std::filesystem::remove(out_path);
}
