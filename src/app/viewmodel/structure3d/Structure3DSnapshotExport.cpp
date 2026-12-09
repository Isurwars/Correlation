/**
 * @file Structure3DSnapshotExport.cpp
 * @brief High-resolution PNG snapshots, trajectory GIF/ZIP animations, and 3D mesh export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/Structure3DController.hpp"
#include "app/viewmodel/TrajectoryExportManager.hpp"
#include "render3d/RenderEngineFactory.hpp"
#include "writers/MeshExporter.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <miniz.h>
#include <string>
#include <unordered_set>
#include <vector>

namespace correlation::app {

namespace {

void applyExportSceneFilters(render3d::Scene3D &frame_scene, const core::Cell &cell,
                             const std::unordered_set<std::string> &hidden_elements,
                             const SlabClipConfig &clip_cfg) {
  if (!hidden_elements.empty()) {
    const auto &cell_atoms = cell.atoms();
    auto &scene_atoms = frame_scene.atoms();
    const std::size_t cnt = std::min(cell_atoms.size(), scene_atoms.size());
    for (std::size_t idx = 0; idx < cnt; ++idx) {
      if (hidden_elements.contains(cell_atoms[idx].element().symbol)) {
        scene_atoms[idx].dim_factor = 0.0F;
        scene_atoms[idx].halo_color.a = 0;
      }
    }
  }
  if (!clip_cfg.enabled) {
    return;
  }
  const auto &min_b = frame_scene.boundsMin();
  const auto &max_b = frame_scene.boundsMax();
  const float span_x = std::max(max_b.x() - min_b.x(), 1e-4F);
  const float span_y = std::max(max_b.y() - min_b.y(), 1e-4F);
  const float span_z = std::max(max_b.z() - min_b.z(), 1e-4F);
  for (auto &atom : frame_scene.atoms()) {
    const auto &pos = atom.position;
    if (pos.x() < min_b.x() + clip_cfg.x_min * span_x ||
        pos.x() > min_b.x() + clip_cfg.x_max * span_x ||
        pos.y() < min_b.y() + clip_cfg.y_min * span_y ||
        pos.y() > min_b.y() + clip_cfg.y_max * span_y ||
        pos.z() < min_b.z() + clip_cfg.z_min * span_z ||
        pos.z() > min_b.z() + clip_cfg.z_max * span_z) {
      atom.dim_factor = 0.0F;
      atom.halo_color.a = 0;
    }
  }
}

} // namespace

bool Structure3DController::exportTrajectoryAnimation(const std::string &filepath, bool as_gif,
                                                      int fps, int bg_mode,
                                                      std::size_t *out_frames) {
  if (filepath.empty()) {
    return false;
  }
  std::shared_ptr<const core::Trajectory> traj;
  render3d::Camera3D cam_copy;
  render3d::ViewportDimensions dims{};
  bool bonds = true;
  bool wire = true;
  bool in_cell = true;
  bool depth_cue = true;
  bool ssao = true;
  double cutoff_scale = 1.15;
  std::array<int, 3> super_dims{1, 1, 1};
  std::unordered_set<std::string> hidden_copy;
  SlabClipConfig clip_copy{};
  {
    const std::scoped_lock lock(mutex_);
    traj = current_trajectory_;
    cam_copy = camera_;
    dims = viewport_dims_;
    bonds = render_bonds_;
    wire = render_wireframe_;
    in_cell = in_cell_mode_;
    depth_cue = depth_cueing_;
    ssao = ssao_enabled_;
    cutoff_scale = bond_cutoff_scale_;
    super_dims = supercell_dims_;
    hidden_copy = hidden_elements_;
    clip_copy = slab_clip_;
  }
  if (!traj || traj->getFrameCount() == 0) {
    return false;
  }

  dims.width = std::clamp(dims.width, 320U, 1280U);
  dims.height = std::clamp(dims.height, 240U, 960U);
  cam_copy.setViewport(static_cast<float>(dims.width), static_cast<float>(dims.height));

  auto temp_engine =
      render3d::RenderEngineFactory::createEngine(render3d::BackendPreference::Auto, dims);
  if (temp_engine == nullptr) {
    return false;
  }

  render3d::RgbaColor bg_color{.r = 25, .g = 25, .b = 31, .a = 255};
  if (bg_mode == 1) {
    bg_color = render3d::RgbaColor{.r = 255, .g = 255, .b = 255, .a = 255};
  } else if (bg_mode == 2 && !as_gif) {
    bg_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
  }
  temp_engine->setFeatureVisibility(bonds, wire);
  temp_engine->setRenderStyle(render3d::RenderStyleConfig{
      .depth_cueing = depth_cue,
      .ssao_enabled = ssao,
      .background_color = bg_color,
  });
  temp_engine->setCamera(cam_copy);

  const std::size_t total = traj->getFrameCount();
  std::size_t start_frame = 0;
  std::size_t end_frame = total > 0 ? total - 1 : 0;
  {
    const std::scoped_lock lock(mutex_);
    if (loop_start_frame_ > 0 && std::cmp_less(loop_start_frame_, total)) {
      start_frame = static_cast<std::size_t>(loop_start_frame_);
    }
    if (loop_end_frame_ >= 0 && std::cmp_less(loop_end_frame_, total)) {
      end_frame = std::max(start_frame, static_cast<std::size_t>(loop_end_frame_));
    }
  }
  const std::size_t frame_span = (end_frame >= start_frame) ? (end_frame - start_frame + 1) : 0;
  std::vector<std::vector<std::uint8_t>> rendered_frames;
  rendered_frames.reserve(frame_span);

  const analysis::BondCutoffMatrix *bond_cutoffs = nullptr;
  float export_bond_radius = 0.12F;
  {
    const std::scoped_lock lock(mutex_);
    bond_cutoffs = activeBondCutoffsLocked();
    export_bond_radius = bond_radius_;
  }

  for (std::size_t frame_idx = start_frame; frame_idx <= end_frame; ++frame_idx) {
    const auto &cell = traj->getFrame(frame_idx);
    const auto frame_scene =
        render3d::Scene3D::fromCell(cell, cutoff_scale, bonds, in_cell, bond_cutoffs);
    frame_scene->setBondRadius(export_bond_radius);
    if (phase_service_ != nullptr && phase_service_->isEnabled()) {
      static_cast<void>(phase_service_->getOrComputeDescriptors(frame_idx));
      phase_service_->applyVisualsToScene(*frame_scene, frame_idx);
    }
    applyExportSceneFilters(*frame_scene, cell, hidden_copy, clip_copy);
    const auto render_scene =
        (super_dims[0] > 1 || super_dims[1] > 1 || super_dims[2] > 1)
            ? frame_scene->buildVisualSupercell(super_dims[0], super_dims[1], super_dims[2])
            : frame_scene;
    temp_engine->setScene(render_scene);
    const auto span = temp_engine->renderFrame();
    if (span.empty()) {
      return false;
    }
    rendered_frames.emplace_back(span.begin(), span.end());
  }

  const auto delay_cs = static_cast<std::uint16_t>(std::clamp(100 / std::max(fps, 1), 2, 100));
  const bool exported = as_gif ? TrajectoryExportManager::exportAnimatedGif(
                                     filepath, rendered_frames, dims.width, dims.height, delay_cs)
                               : TrajectoryExportManager::exportPngSequenceZip(
                                     filepath, rendered_frames, dims.width, dims.height);
  if (exported && out_frames != nullptr) {
    *out_frames = rendered_frames.size();
  }
  return exported;
}

bool Structure3DController::exportSnapshotPng(const std::string &filepath, int scale_idx,
                                              int bg_mode, std::uint32_t *out_width,
                                              std::uint32_t *out_height) {
  if (filepath.empty()) {
    return false;
  }
  constexpr std::array<std::uint32_t, 3> K_SCALES{1U, 2U, 4U};
  const std::uint32_t scale = K_SCALES.at(static_cast<std::size_t>(std::clamp(scale_idx, 0, 2)));
  render3d::ViewportDimensions snap_dims{};
  RenderPipelineSnapshot snapshot{};
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      return false;
    }
    if (scene_dirty_ || published_scene_ == nullptr) {
      if (supercell_dims_[0] > 1 || supercell_dims_[1] > 1 || supercell_dims_[2] > 1) {
        published_scene_ = scene_->buildVisualSupercell(supercell_dims_[0], supercell_dims_[1],
                                                        supercell_dims_[2]);
      } else {
        published_scene_ = std::make_shared<render3d::Scene3D>(*scene_);
      }
      scene_dirty_ = false;
    }
    constexpr std::uint32_t K_MAX_SNAP_DIM = 4096U;
    snap_dims.width = std::clamp(viewport_dims_.width * scale, 320U, K_MAX_SNAP_DIM);
    snap_dims.height = std::clamp(viewport_dims_.height * scale, 240U, K_MAX_SNAP_DIM);
    snapshot = RenderPipelineSnapshot{
        .camera = camera_,
        .scene = published_scene_,
        .is_active = true,
        .render_bonds = render_bonds_,
        .render_wireframe = render_wireframe_,
        .depth_cueing = depth_cueing_,
        .ssao_enabled = ssao_enabled_,
        .is_interacting = false,
    };
  }

  render3d::RgbaColor bg_color{.r = 25, .g = 25, .b = 31, .a = 255};
  if (bg_mode == 1) {
    bg_color = render3d::RgbaColor{.r = 255, .g = 255, .b = 255, .a = 255};
  } else if (bg_mode == 2) {
    bg_color = render3d::RgbaColor{.r = 0, .g = 0, .b = 0, .a = 0};
  }

  const auto rgba =
      Structure3DRenderPipeline::renderSnapshotOffscreen(snapshot, snap_dims, bg_color);
  if (rgba.empty()) {
    return false;
  }

  std::size_t png_len = 0;
  void *png_mem =
      tdefl_write_image_to_png_file_in_memory(rgba.data(), static_cast<int>(snap_dims.width),
                                              static_cast<int>(snap_dims.height), 4, &png_len);
  if (png_mem == nullptr || png_len == 0) {
    return false;
  }

  std::ofstream out(filepath, std::ios::binary);
  if (!out.is_open()) {
    mz_free(png_mem);
    return false;
  }
  out.write(reinterpret_cast<const char *>(png_mem), static_cast<std::streamsize>(png_len));
  mz_free(png_mem);
  if (!out.good()) {
    return false;
  }
  if (out_width != nullptr) {
    *out_width = snap_dims.width;
  }
  if (out_height != nullptr) {
    *out_height = snap_dims.height;
  }
  return true;
}

bool Structure3DController::exportMesh3D(const std::string &filepath, int format) {
  if (filepath.empty()) {
    return false;
  }
  std::vector<render3d::MeshInstance> meshes_copy;
  std::vector<render3d::ArrowInstance> arrows_copy;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      return false;
    }
    meshes_copy = scene_->meshes();
    arrows_copy = scene_->arrows();
  }
  std::expected<void, std::string> res;
  if (!meshes_copy.empty()) {
    const auto &mesh = meshes_copy.front();
    if (format == 1) {
      res = writers::MeshExporter::writeObjMesh(filepath, mesh);
    } else if (format == 2) {
      res = writers::MeshExporter::writeGltfMesh(filepath, mesh);
    } else {
      res = writers::MeshExporter::writeVtkMesh(filepath, mesh);
    }
  } else if (format == 0 && !arrows_copy.empty()) {
    res = writers::MeshExporter::writeVtkLines(filepath, arrows_copy);
  } else {
    safeInvokeOnWindow(
        [this] { window_.set_analysis_status_text("No 3D surface mesh or DXA lines to export."); });
    return false;
  }
  const std::string msg = res.has_value() ? ("Exported 3D geometry to " + filepath)
                                          : ("Mesh export failed: " + res.error());
  safeInvokeOnWindow([this, msg] { window_.set_analysis_status_text(slint::SharedString(msg)); });
  return res.has_value();
}

} // namespace correlation::app
