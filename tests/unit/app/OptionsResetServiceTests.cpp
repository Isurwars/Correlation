/**
 * @file OptionsResetServiceTests.cpp
 * @brief Unit tests for OptionsResetService.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/core/AppOptions.hpp"
#include "app/services/OptionsResetService.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "core/Cell.hpp"

#include <format>
#include <gtest/gtest.h>
#include <optional>

#ifdef _WIN32
#define NOMINMAX
#include <Windows.h>
#endif

namespace correlation::app {
namespace {

class OptionsResetServiceTests : public ::testing::Test {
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

TEST_F(OptionsResetServiceTests, ResetRDFAppliesMaterialSpecificDefaults) {
  auto &win = window();

  // Amorphous / Default (material_type == 0)
  auto opts = win.get_analysis_options();
  opts.material_type = 0;
  opts.r_max = "100.0";
  opts.r_bin_width = "5.0";
  win.set_analysis_options(opts);

  OptionsResetService::resetRDF(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_max, "20.00");
  EXPECT_EQ(opts.r_bin_width, "0.02");

  // Liquid (material_type == 1)
  opts.material_type = 1;
  win.set_analysis_options(opts);
  OptionsResetService::resetRDF(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_max, "16.00");
  EXPECT_EQ(opts.r_bin_width, "0.05");

  // Crystal (material_type == 2)
  opts.material_type = 2;
  win.set_analysis_options(opts);
  OptionsResetService::resetRDF(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_max, "20.00");
  EXPECT_EQ(opts.r_bin_width, "0.002");
}

TEST_F(OptionsResetServiceTests, ResetRDFAndSQAdaptivelyClampForSmallPeriodicCell) {
  auto &win = window();
  const correlation::core::Cell small_cell(
      {static_cast<real_t>(12.0), static_cast<real_t>(12.0), static_cast<real_t>(12.0),
       static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});

  // Liquid: clamped to 0.5 * 12.0 = 6.00 Å
  auto opts = win.get_analysis_options();
  opts.material_type = 1;
  win.set_analysis_options(opts);
  OptionsResetService::resetRDF(win, &small_cell);
  OptionsResetService::resetSQ(win, &small_cell);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_max, "6.00");
  EXPECT_EQ(opts.r_int_max, "6.00");

  // Crystalline: not clamped to L_min/2 (supercell replication handles long range)
  opts.material_type = 2;
  win.set_analysis_options(opts);
  OptionsResetService::resetRDF(win, &small_cell);
  OptionsResetService::resetSQ(win, &small_cell);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_max, "20.00");
  EXPECT_EQ(opts.r_int_max, "15.00");
}

TEST_F(OptionsResetServiceTests, ResetAngleAppliesDefaults) {
  auto &win = window();

  auto opts = win.get_analysis_options();
  opts.material_type = 0;
  win.set_analysis_options(opts);

  OptionsResetService::resetAngle(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.angle_bin_width, "0.25");
  EXPECT_EQ(opts.dihedral_bin_width, "0.25");

  // Crystal
  opts.material_type = 2;
  win.set_analysis_options(opts);
  OptionsResetService::resetAngle(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.angle_bin_width, "0.10");
  EXPECT_EQ(opts.dihedral_bin_width, "0.10");
}

TEST_F(OptionsResetServiceTests, ResetSQAppliesDefaults) {
  auto &win = window();

  auto opts = win.get_analysis_options();
  opts.material_type = 0;
  win.set_analysis_options(opts);

  OptionsResetService::resetSQ(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.q_max, "20.00");
  EXPECT_EQ(opts.r_int_max, "12.00");
  EXPECT_EQ(opts.q_bin_width, "0.02");

  opts.material_type = 1;
  win.set_analysis_options(opts);
  OptionsResetService::resetSQ(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_int_max, "14.00");
  EXPECT_EQ(opts.q_bin_width, "0.05");

  opts.material_type = 2;
  win.set_analysis_options(opts);
  OptionsResetService::resetSQ(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.r_int_max, "15.00");
  EXPECT_EQ(opts.q_bin_width, "0.002");
}

TEST_F(OptionsResetServiceTests, ResetXRDAppliesDefaults) {
  auto &win = window();

  OptionsResetService::resetXRD(win);
  const auto opts = win.get_analysis_options();
  EXPECT_EQ(opts.xrd_radiation_preset, 0);
  EXPECT_EQ(opts.xrd_lambda, "1.5406");
  EXPECT_EQ(opts.xrd_theta_min, "10.0");
  EXPECT_EQ(opts.xrd_theta_max, "140.0");
  EXPECT_EQ(opts.xrd_bin_width, "0.10");
}

TEST_F(OptionsResetServiceTests, ResetRingsAndSmoothingAndAdvanced) {
  auto &win = window();

  OptionsResetService::resetRings(win);
  auto opts = win.get_analysis_options();
  EXPECT_EQ(opts.max_ring_size, slint::SharedString(std::to_string(AppDefaults::MAX_RING_SIZE)));

  OptionsResetService::resetSmoothing(win);
  opts = win.get_analysis_options();
  EXPECT_TRUE(opts.smoothing_enabled);
  EXPECT_EQ(opts.smoothing_kernel, 0);
  EXPECT_EQ(opts.smoothing_sigma,
            slint::SharedString(std::format("{:.2f}", AppDefaults::SMOOTHING_SIGMA)));

  OptionsResetService::resetAdvanced(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.lef_cutoff, slint::SharedString(std::format("{:.2f}", AppDefaults::LEF_CUTOFF)));
  EXPECT_EQ(opts.lef_sigma, slint::SharedString(std::format("{:.2f}", AppDefaults::LEF_SIGMA)));
  EXPECT_EQ(opts.hyper_samples, "10000");
}

TEST_F(OptionsResetServiceTests, ResetTrajectoryWithZeroAndNonZeroFrames) {
  auto &win = window();
  const correlation::app::TrajectoryLoader loader;

  // Frame count 0
  OptionsResetService::resetTrajectory(win, loader);
  const auto opts = win.get_analysis_options();
  EXPECT_EQ(opts.min_frame, "1");
  EXPECT_EQ(opts.max_frame, "End");
  EXPECT_EQ(opts.frame_stride, "1");
}

TEST_F(OptionsResetServiceTests, ResetExportSettingsAndMaterialType) {
  auto &win = window();

  OptionsResetService::resetExportSettings(win);
  const auto cfg = win.get_export_config();
  EXPECT_EQ(cfg.size_preset, 0);
  EXPECT_EQ(cfg.palette, 0);
  EXPECT_EQ(cfg.font_scale, "1.0");
  EXPECT_TRUE(cfg.show_legend);
  EXPECT_TRUE(cfg.show_grid);
  EXPECT_FALSE(cfg.show_markers);

  auto opts = win.get_analysis_options();
  opts.material_type = 2;
  win.set_analysis_options(opts);
  OptionsResetService::resetMaterialType(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.material_type, 0);
}

TEST_F(OptionsResetServiceTests, SetXRDPresetAppliesCorrectWavelengths) {
  auto &win = window();

  OptionsResetService::setXRDPreset(win, 0); // Cu-Ka
  EXPECT_EQ(win.get_analysis_options().xrd_lambda, "1.5406");

  OptionsResetService::setXRDPreset(win, 1); // Mo-Ka
  EXPECT_EQ(win.get_analysis_options().xrd_lambda, "0.7107");

  OptionsResetService::setXRDPreset(win, 2); // Co-Ka
  EXPECT_EQ(win.get_analysis_options().xrd_lambda, "1.7890");

  OptionsResetService::setXRDPreset(win, 3); // Cr-Ka
  EXPECT_EQ(win.get_analysis_options().xrd_lambda, "2.2897");
}

TEST_F(OptionsResetServiceTests, ResetMLIPRestoresDefaults) {
  auto &win = window();
  auto opts = win.get_analysis_options();
  opts.mlip_backend = 2;
  opts.mlip_model_path = "/tmp/custom.model";
  opts.mlip_device = "cuda:0";
  opts.mlip_cutoff = "6.5";
  win.set_analysis_options(opts);

  OptionsResetService::resetMLIP(win);
  opts = win.get_analysis_options();
  EXPECT_EQ(opts.mlip_backend, 0);
  EXPECT_EQ(opts.mlip_model_path, "");
  EXPECT_EQ(opts.mlip_device, "cpu");
  EXPECT_EQ(opts.mlip_cutoff, "0.0");
}

} // namespace
} // namespace correlation::app
