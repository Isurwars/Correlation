/**
 * @file OptionsResetService.cpp
 * @brief Implementation of OptionsResetService.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/OptionsResetService.hpp"
#include "app/core/AppOptions.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "core/Cell.hpp"

#include <array>
#include <format>
#include <string>

namespace correlation::app {

namespace {

[[nodiscard]] std::array<real_t, 3>
extractPerpWidths(const correlation::core::Cell *cell) noexcept {
  if (cell == nullptr) {
    return {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)};
  }
  return cell->perpendicularWidths();
}

} // namespace

void OptionsResetService::resetRDF(AppWindow &window, const correlation::core::Cell *cell) {
  auto opts = window.get_analysis_options();
  const auto defaults = AppDefaults::forMaterialType(opts.material_type);
  const auto [r_max, _] = AppDefaults::clampRadialCutoffs(defaults.r_max, defaults.r_int_max,
                                                          opts.material_type, extractPerpWidths(cell));
  opts.r_max = slint::SharedString(std::format("{:.2f}", r_max));
  if (opts.material_type == 2) {
    opts.r_bin_width = slint::SharedString(std::format("{:.3f}", defaults.r_bin_width));
  } else {
    opts.r_bin_width = slint::SharedString(std::format("{:.2f}", defaults.r_bin_width));
  }
  window.set_analysis_options(opts);
}

void OptionsResetService::resetAngle(AppWindow &window) {
  auto opts = window.get_analysis_options();
  const auto defaults = AppDefaults::forMaterialType(opts.material_type);
  opts.angle_bin_width = slint::SharedString(std::format("{:.2f}", defaults.angle_bin_width));
  opts.dihedral_bin_width = slint::SharedString(std::format("{:.2f}", defaults.dihedral_bin_width));
  window.set_analysis_options(opts);
}

void OptionsResetService::resetSQ(AppWindow &window, const correlation::core::Cell *cell) {
  auto opts = window.get_analysis_options();
  const auto defaults = AppDefaults::forMaterialType(opts.material_type);
  const auto [_, r_int_max] = AppDefaults::clampRadialCutoffs(
      defaults.r_max, defaults.r_int_max, opts.material_type, extractPerpWidths(cell));
  opts.q_max = slint::SharedString(std::format("{:.2f}", defaults.q_max));
  opts.r_int_max = slint::SharedString(std::format("{:.2f}", r_int_max));
  opts.sq_exact_direct = false;
  if (opts.material_type == 2) {
    opts.q_bin_width = slint::SharedString(std::format("{:.3f}", defaults.q_bin_width));
  } else {
    opts.q_bin_width = slint::SharedString(std::format("{:.2f}", defaults.q_bin_width));
  }
  window.set_analysis_options(opts);
}

void OptionsResetService::resetXRD(AppWindow &window) {
  auto opts = window.get_analysis_options();
  const auto defaults = AppDefaults::forMaterialType(opts.material_type);
  opts.xrd_radiation_preset = 0;
  opts.xrd_lambda = slint::SharedString(std::format("{:.4f}", AppDefaults::XRD_LAMBDA));
  opts.xrd_theta_min = slint::SharedString(std::format("{:.1f}", AppDefaults::XRD_THETA_MIN));
  opts.xrd_theta_max = slint::SharedString(std::format("{:.1f}", AppDefaults::XRD_THETA_MAX));
  opts.xrd_bin_width = slint::SharedString(std::format("{:.2f}", defaults.xrd_bin_width));
  window.set_analysis_options(opts);
}

void OptionsResetService::resetRings(AppWindow &window) {
  auto opts = window.get_analysis_options();
  opts.max_ring_size = slint::SharedString(std::to_string(ProgramOptions{}.max_ring_size));
  window.set_analysis_options(opts);
}

void OptionsResetService::resetSmoothing(AppWindow &window) {
  auto opts = window.get_analysis_options();
  const auto defaults = AppDefaults::forMaterialType(opts.material_type);
  opts.smoothing_enabled = ProgramOptions{}.smoothing;
  opts.smoothing_kernel = static_cast<int>(AppDefaults::SMOOTHING_KERNEL);
  opts.smoothing_sigma = slint::SharedString(std::format("{:.2f}", defaults.smoothing_sigma));
  window.set_analysis_options(opts);
}

void OptionsResetService::resetAdvanced(AppWindow &window) {
  auto opts = window.get_analysis_options();
  const auto defaults = AppDefaults::forMaterialType(opts.material_type);
  opts.lef_cutoff = slint::SharedString(std::format("{:.2f}", defaults.lef_cutoff));
  opts.lef_sigma = slint::SharedString(std::format("{:.2f}", AppDefaults::LEF_SIGMA));
  opts.hyper_samples = slint::SharedString(std::to_string(ProgramOptions{}.hyper_samples));
  opts.vacf_max_lag = slint::SharedString(std::to_string(AppDefaults::VACF_MAX_LAG));
  opts.vdos_window = static_cast<int>(AppDefaults::VDOS_WINDOW);
  opts.vdos_zero_pad = slint::SharedString(std::to_string(AppDefaults::VDOS_ZERO_PAD));
  window.set_analysis_options(opts);
}

void OptionsResetService::resetMLIP(AppWindow &window) {
  auto opts = window.get_analysis_options();
  opts.mlip_backend = 0;
  opts.mlip_model_path = "";
  opts.mlip_device = "cpu";
  opts.mlip_cutoff = "0.0";
  window.set_analysis_options(opts);
}

void OptionsResetService::resetTrajectory(AppWindow &window, const TrajectoryLoader &loader) {
  auto opts = window.get_analysis_options();
  if (loader.getFrameCount() > 0) {
    opts.time_step = slint::SharedString(std::format("{:.2f}", loader.getRecommendedTimeStep()));
    opts.min_frame = "1";
    opts.max_frame = slint::SharedString(std::to_string(loader.getFrameCount()));
  } else {
    opts.time_step = slint::SharedString(std::format("{:.2f}", AppDefaults::TIME_STEP));
    opts.min_frame = "1";
    opts.max_frame = "End";
  }
  opts.frame_stride = "1";
  window.set_analysis_options(opts);
}

void OptionsResetService::resetExportSettings(AppWindow &window) {
  ExportConfig cfg;
  cfg.size_preset = 0;
  cfg.palette = 0;
  cfg.font_scale = "1.0";
  cfg.line_width = "3.0";
  cfg.marker_size = "3.5";
  cfg.show_legend = true;
  cfg.show_grid = true;
  cfg.show_markers = false;
  cfg.fill_area = false;
  cfg.manual_ticks = false;
  cfg.x_major_step = "1.0";
  cfg.y_major_step = "0.5";
  cfg.minor_subdivisions = 0;
  window.set_export_config(cfg);
}

void OptionsResetService::resetMaterialType(AppWindow &window) {
  auto opts = window.get_analysis_options();
  opts.material_type = 0;
  window.set_analysis_options(opts);
}

void OptionsResetService::setXRDPreset(AppWindow &window, int preset_idx) {
  auto opts = window.get_analysis_options();
  opts.xrd_radiation_preset = preset_idx;
  switch (preset_idx) {
  case 0: // Cu-Ka
    opts.xrd_lambda = "1.5406";
    break;
  case 1: // Mo-Ka
    opts.xrd_lambda = "0.7107";
    break;
  case 2: // Co-Ka
    opts.xrd_lambda = "1.7890";
    break;
  case 3: // Cr-Ka
    opts.xrd_lambda = "2.2897";
    break;
  case 4: // Custom
  default:
    break;
  }
  window.set_analysis_options(opts);
}

} // namespace correlation::app
