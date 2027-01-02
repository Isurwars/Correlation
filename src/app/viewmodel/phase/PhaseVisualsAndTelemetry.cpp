/**
 * @file PhaseVisualsAndTelemetry.cpp
 * @brief 3D scene halo coloring, dimming/hiding visuals, and 1D/2D phase telemetry builders.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PhaseSearchService.hpp"
#include "app/viewmodel/phase/PhaseInternalHelpers.hpp"
#include "plotters/ColormapService.hpp"
#include "render3d/Scene3D.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <vector>

namespace correlation::app {

using phase_detail::extractDescriptorValues;
using phase_detail::hasRequiredDescriptors;
using phase_detail::K_LUT_SIZE;
using phase_detail::K_PARALLEL_ATOM_THRESHOLD;

namespace {

void resetPhaseVisuals(std::span<render3d::AtomInstance> atoms) noexcept {
  if (atoms.size() >= K_PARALLEL_ATOM_THRESHOLD) {
    tbb::parallel_for(tbb::blocked_range<std::size_t>(0, atoms.size()),
                      [&atoms](const tbb::blocked_range<std::size_t> &range) {
                        for (std::size_t i = range.begin(); i < range.end(); ++i) {
                          atoms[i].halo_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
                          atoms[i].dim_factor = 1.0F;
                        }
                      });
    return;
  }
  for (auto &atom : atoms) {
    atom.halo_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
    atom.dim_factor = 1.0F;
  }
}

struct PhaseVisualContext {
  float min_x{0.0F};
  float max_x{0.0F};
  float min_y{0.0F};
  float max_y{0.0F};
  float inv_diff_x{0.0F};
  float halo_radius_ratio{1.0F};
  float non_matching_dim{1.0F};
  std::array<render3d::RgbaColor, K_LUT_SIZE> color_lut{};
  bool is_2d{false};
};

[[nodiscard]] std::array<render3d::RgbaColor, K_LUT_SIZE>
buildColormapLut(plotters::ColormapType colormap, std::uint8_t alpha_byte) noexcept {
  std::array<render3d::RgbaColor, K_LUT_SIZE> lut{};
  constexpr double K_INV_MAX = 1.0 / static_cast<double>(K_LUT_SIZE - 1);
  for (std::size_t i = 0; i < K_LUT_SIZE; ++i) {
    const auto sampled =
        plotters::ColormapService::sample(static_cast<double>(i) * K_INV_MAX, colormap);
    lut.at(i) = render3d::RgbaColor{
        .r = sampled.r,
        .g = sampled.g,
        .b = sampled.b,
        .a = alpha_byte,
    };
  }
  return lut;
}

[[nodiscard]] float computeNonMatchingDimFactor(const PhaseSearchSettings &settings) noexcept {
  if (settings.hide_non_matching) {
    return 0.0F;
  }
  return settings.dim_non_matching ? settings.dim_factor : 1.0F;
}

[[nodiscard]] float computeLargeCellHaloBoost(const render3d::Scene3D &scene) noexcept {
  const float box_diag = math::norm(scene.boundsMax() - scene.boundsMin());
  if (box_diag <= 40.0F) {
    return 1.0F;
  }
  return std::clamp(1.0F + 0.35F * std::log2(box_diag / 40.0F), 1.0F, 2.0F);
}

[[nodiscard]] bool isPhaseMatch(float val_x, const PhaseVisualContext &ctx,
                                std::span<const real_t> values_y, std::size_t index) noexcept {
  const bool match_x = (val_x >= ctx.min_x && val_x <= ctx.max_x);
  if (!match_x) {
    return false;
  }
  if (ctx.is_2d && !values_y.empty()) {
    const auto val_y = static_cast<float>(values_y[index]);
    return (val_y >= ctx.min_y && val_y <= ctx.max_y);
  }
  return true;
}

void applyAtomVisual(render3d::AtomInstance &atom, float val_x, bool matches,
                     const PhaseVisualContext &ctx) noexcept {
  if (matches) {
    const float norm_t = (ctx.inv_diff_x > 0.0F)
                             ? std::clamp((val_x - ctx.min_x) * ctx.inv_diff_x, 0.0F, 1.0F)
                             : 0.5F;
    const auto lut_idx = static_cast<std::size_t>(norm_t * static_cast<float>(K_LUT_SIZE - 1));
    atom.halo_color = ctx.color_lut.at(lut_idx);
    atom.halo_radius_ratio = ctx.halo_radius_ratio;
    atom.dim_factor = 1.0F;
  } else {
    atom.halo_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
    atom.dim_factor = ctx.non_matching_dim;
  }
}

} // namespace

void PhaseSearchService::applyVisualsToScene(render3d::Scene3D &scene, std::size_t active_frame) {
  bool notify_worker = false;
  {
    const std::scoped_lock lock(phase_mutex_);
    const auto descriptors = lru_cache_.peek(active_frame);
    if (phase_settings_.enabled &&
        (!descriptors || !hasRequiredDescriptors(*descriptors, phase_settings_))) {
      requested_phase_frame_.store(static_cast<int64_t>(active_frame));
      notify_worker = true;
    }
    applyPhaseVisualsToSceneInternal(scene, descriptors.get());
    if (!phase_settings_.enabled || descriptors != nullptr) {
      if (phase_settings_.is_2d_mode) {
        latest_heatmap_ = computePhaseHeatmap(descriptors.get());
      } else {
        latest_histogram_ = computePhaseHistogram(descriptors.get());
      }
    }
  }
  if (notify_worker) {
    phase_cv_.notify_one();
  }
}

void PhaseSearchService::applyPhaseVisualsToSceneInternal(
    render3d::Scene3D &scene, const FramePhaseDescriptors *descriptors) {
  scene.setAtomScale(phase_settings_.atom_scale);
  auto &atoms = scene.atoms();
  if (!phase_settings_.enabled || descriptors == nullptr) {
    resetPhaseVisuals(atoms);
    return;
  }

  const auto values_x = extractDescriptorValues(*descriptors, phase_settings_.descriptor);
  if (values_x.size() != atoms.size()) {
    return;
  }

  const bool is_2d = phase_settings_.is_2d_mode;
  const auto values_y = is_2d ? extractDescriptorValues(*descriptors, phase_settings_.descriptor_y)
                              : std::span<const real_t>{};

  const float halo_alpha = std::clamp(phase_settings_.halo_intensity, 0.0F, 1.0F);
  const auto alpha_byte = static_cast<std::uint8_t>(std::round(halo_alpha * 255.0F));
  const float effective_halo_ratio =
      phase_settings_.halo_radius_ratio * computeLargeCellHaloBoost(scene);
  const float diff_x = phase_settings_.max_threshold - phase_settings_.min_threshold;

  const PhaseVisualContext ctx{
      .min_x = phase_settings_.min_threshold,
      .max_x = phase_settings_.max_threshold,
      .min_y = phase_settings_.min_threshold_y,
      .max_y = phase_settings_.max_threshold_y,
      .inv_diff_x = (diff_x > 1e-6F) ? (1.0F / diff_x) : 0.0F,
      .halo_radius_ratio = effective_halo_ratio,
      .non_matching_dim = computeNonMatchingDimFactor(phase_settings_),
      .color_lut = buildColormapLut(phase_settings_.colormap, alpha_byte),
      .is_2d = is_2d,
  };

  if (atoms.size() >= K_PARALLEL_ATOM_THRESHOLD) {
    tbb::parallel_for(
        tbb::blocked_range<std::size_t>(0, atoms.size()),
        [&atoms, &values_x, &values_y, &ctx](const tbb::blocked_range<std::size_t> &range) {
          for (std::size_t i = range.begin(); i < range.end(); ++i) {
            const auto val_x = static_cast<float>(values_x[i]);
            const bool matches = isPhaseMatch(val_x, ctx, values_y, i);
            applyAtomVisual(atoms[i], val_x, matches, ctx);
          }
        });
    return;
  }

  for (std::size_t i = 0; i < atoms.size(); ++i) {
    const auto val_x = static_cast<float>(values_x[i]);
    const bool matches = isPhaseMatch(val_x, ctx, values_y, i);
    applyAtomVisual(atoms[i], val_x, matches, ctx);
  }
}

PhaseHistogram
PhaseSearchService::computePhaseHistogram(const FramePhaseDescriptors *descriptors) const {
  PhaseHistogram hist;
  constexpr std::size_t K_BIN_COUNT = 50;
  hist.counts.assign(K_BIN_COUNT, 0);
  hist.bin_centers.resize(K_BIN_COUNT);

  const auto [domain_min, domain_max] = getDescriptorDomain(phase_settings_.descriptor);
  hist.min_val = domain_min;
  hist.max_val = domain_max;
  const float domain_span = std::max(domain_max - domain_min, 1e-6F);
  hist.bin_width = domain_span / static_cast<float>(K_BIN_COUNT);

  for (std::size_t i = 0; i < K_BIN_COUNT; ++i) {
    hist.bin_centers[i] = domain_min + (static_cast<float>(i) + 0.5F) * hist.bin_width;
  }

  if (descriptors == nullptr) {
    return hist;
  }

  const auto values = extractDescriptorValues(*descriptors, phase_settings_.descriptor);
  hist.total_atom_count = static_cast<std::uint32_t>(values.size());

  const float min_thresh = phase_settings_.min_threshold;
  const float max_thresh = phase_settings_.max_threshold;

  for (const auto val_raw : values) {
    const auto val = static_cast<float>(val_raw);
    if (val >= min_thresh && val <= max_thresh) {
      ++hist.matching_atom_count;
    }
    const auto bin_idx =
        static_cast<std::size_t>(std::clamp(std::floor((val - domain_min) / hist.bin_width), 0.0F,
                                            static_cast<float>(K_BIN_COUNT - 1)));
    ++hist.counts[bin_idx];
  }

  return hist;
}

PhaseHeatmap2D
PhaseSearchService::computePhaseHeatmap(const FramePhaseDescriptors *descriptors) const {
  constexpr std::size_t K_GRID = PhaseHeatmap2D::K_GRID_SIZE;
  PhaseHeatmap2D heatmap{};
  heatmap.counts.assign(K_GRID * K_GRID, 0);

  const auto [domain_min_x, domain_max_x] = getDescriptorDomain(phase_settings_.descriptor);
  const auto [domain_min_y, domain_max_y] = getDescriptorDomain(phase_settings_.descriptor_y);

  heatmap.min_x = domain_min_x;
  heatmap.max_x = domain_max_x;
  heatmap.min_y = domain_min_y;
  heatmap.max_y = domain_max_y;
  const float span_x = std::max(domain_max_x - domain_min_x, 1e-6F);
  const float span_y = std::max(domain_max_y - domain_min_y, 1e-6F);
  heatmap.bin_width_x = span_x / static_cast<float>(K_GRID);
  heatmap.bin_width_y = span_y / static_cast<float>(K_GRID);

  if (descriptors == nullptr) {
    return heatmap;
  }

  const auto values_x = extractDescriptorValues(*descriptors, phase_settings_.descriptor);
  const auto values_y = extractDescriptorValues(*descriptors, phase_settings_.descriptor_y);
  if (values_x.size() != values_y.size()) {
    return heatmap;
  }

  heatmap.total_atom_count = static_cast<std::uint32_t>(values_x.size());
  const float min_x_thresh = phase_settings_.min_threshold;
  const float max_x_thresh = phase_settings_.max_threshold;
  const float min_y_thresh = phase_settings_.min_threshold_y;
  const float max_y_thresh = phase_settings_.max_threshold_y;

  for (std::size_t i = 0; i < values_x.size(); ++i) {
    const auto v_x = static_cast<float>(values_x[i]);
    const auto v_y = static_cast<float>(values_y[i]);

    if (v_x >= min_x_thresh && v_x <= max_x_thresh && v_y >= min_y_thresh && v_y <= max_y_thresh) {
      ++heatmap.matching_atom_count;
    }

    const auto bin_x =
        static_cast<std::size_t>(std::clamp(std::floor((v_x - domain_min_x) / heatmap.bin_width_x),
                                            0.0F, static_cast<float>(K_GRID - 1)));
    const auto bin_y =
        static_cast<std::size_t>(std::clamp(std::floor((v_y - domain_min_y) / heatmap.bin_width_y),
                                            0.0F, static_cast<float>(K_GRID - 1)));

    const std::size_t cell_idx = bin_y * K_GRID + bin_x;
    if (cell_idx < heatmap.counts.size()) {
      ++heatmap.counts[cell_idx];
      heatmap.max_count = std::max(heatmap.max_count, heatmap.counts[cell_idx]);
    }
  }

  return heatmap;
}

} // namespace correlation::app
