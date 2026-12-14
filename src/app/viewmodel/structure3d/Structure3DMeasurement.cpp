/**
 * @file Structure3DMeasurement.cpp
 * @brief 3D distance/angle ruler measurement and dual-view radial-shell brushing.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "render3d/RayPicker.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <optional>
#include <string>
#include <vector>

namespace correlation::app {

namespace {

void markShellAroundAtom(const std::vector<render3d::AtomInstance> &atoms, std::size_t ref_idx,
                         float r_lo_sq, float r_hi_sq, std::vector<bool> &in_shell) {
  in_shell[ref_idx] = true;
  const auto &ref_pos = atoms[ref_idx].position;
  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (idx == ref_idx) {
      continue;
    }
    const auto diff = atoms[idx].position - ref_pos;
    const float dist_sq = math::dot(diff, diff);
    if (dist_sq >= r_lo_sq && dist_sq <= r_hi_sq) {
      in_shell[idx] = true;
    }
  }
}

void markAllShellPairs(const std::vector<render3d::AtomInstance> &atoms, float r_lo_sq,
                       float r_hi_sq, std::vector<bool> &in_shell) {
  const std::size_t limit = std::min<std::size_t>(atoms.size(), 2500);
  for (std::size_t outer = 0; outer < limit; ++outer) {
    for (std::size_t inner = outer + 1; inner < limit; ++inner) {
      const auto diff = atoms[inner].position - atoms[outer].position;
      const float dist_sq = math::dot(diff, diff);
      if (dist_sq >= r_lo_sq && dist_sq <= r_hi_sq) {
        in_shell[outer] = true;
        in_shell[inner] = true;
      }
    }
  }
}

} // namespace

void Structure3DController::handleMeasureAtom(float norm_x, float norm_y) {
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ == nullptr) {
      return;
    }
    const auto picked = render3d::pickAtom(camera_, *scene_, norm_x, norm_y);
    if (!picked.has_value()) {
      return;
    }
    if (measured_atom_indices_.size() >= 4) {
      measured_atom_indices_.clear();
    }
    if (measured_atom_indices_.empty() || measured_atom_indices_.back() != *picked) {
      measured_atom_indices_.push_back(*picked);
    }
    updateScenePhaseVisualsLocked();
  }
  syncMeasurementToWindow();
  requestRender(true);
}

void Structure3DController::clearMeasurement() {
  {
    const std::scoped_lock lock(mutex_);
    if (measured_atom_indices_.empty()) {
      return;
    }
    measured_atom_indices_.clear();
    updateScenePhaseVisualsLocked();
  }
  syncMeasurementToWindow();
  requestRender(true);
}

namespace {

[[nodiscard]] float computeDihedralDeg(const math::Vector3<float> &pos0,
                                       const math::Vector3<float> &pos1,
                                       const math::Vector3<float> &pos2,
                                       const math::Vector3<float> &pos3) noexcept {
  const auto bond1 = pos1 - pos0;
  const auto bond2 = pos2 - pos1;
  const auto bond3 = pos3 - pos2;
  const float b2_len = math::norm(bond2);
  if (b2_len < 1e-6F) {
    return 0.0F;
  }
  const auto b2_unit = bond2 * (1.0F / b2_len);
  const auto norm1 = math::cross(bond1, bond2);
  const auto norm2 = math::cross(bond2, bond3);
  const auto ortho = math::cross(norm1, b2_unit);
  const float x_comp = math::dot(norm1, norm2);
  const float y_comp = math::dot(ortho, norm2);
  return std::atan2(y_comp, x_comp) * (180.0F / 3.14159265F);
}

[[nodiscard]] std::optional<std::pair<float, float>>
projectWorldToNorm(const render3d::Camera3D &camera, const math::Vector3<float> &world_pos) {
  const auto clip = camera.viewProjectionMatrix() * render3d::Vector4<float>(world_pos, 1.0F);
  if (clip.w() <= 1e-5F) {
    return std::nullopt;
  }
  const float ndc_x = clip.x() / clip.w();
  const float ndc_y = clip.y() / clip.w();
  if (ndc_x < -1.05F || ndc_x > 1.05F || ndc_y < -1.05F || ndc_y > 1.05F) {
    return std::nullopt;
  }
  return std::pair<float, float>{(ndc_x + 1.0F) * 0.5F, (1.0F - ndc_y) * 0.5F};
}

void appendProjectedLabel(const render3d::Camera3D &camera, const math::Vector3<float> &anchor,
                          const std::string &text, std::vector<MeasurementLabelItem> &out_labels) {
  if (const auto projected = projectWorldToNorm(camera, anchor); projected.has_value()) {
    out_labels.push_back(MeasurementLabelItem{
        .text = slint::SharedString(text),
        .norm_x = std::clamp(projected->first, 0.04F, 0.96F),
        .norm_y = std::clamp(projected->second, 0.06F, 0.94F),
    });
  }
}

} // namespace

void Structure3DController::applyMeasurementHighlightLocked() {
  if (scene_ == nullptr) {
    return;
  }
  if (measured_atom_indices_.empty()) {
    scene_->setGuideLines({});
    return;
  }
  auto &atoms = scene_->atoms();
  constexpr std::array<render3d::RgbaColor, 4> K_RULER_COLORS{{
      {.r = 0, .g = 229, .b = 255, .a = 235},
      {.r = 255, .g = 196, .b = 0, .a = 235},
      {.r = 255, .g = 64, .b = 129, .a = 235},
      {.r = 118, .g = 255, .b = 3, .a = 235},
  }};
  for (std::size_t slot = 0; slot < measured_atom_indices_.size() && slot < K_RULER_COLORS.size();
       ++slot) {
    const std::size_t idx = measured_atom_indices_[slot];
    if (idx < atoms.size()) {
      atoms[idx].halo_color = K_RULER_COLORS.at(slot);
      atoms[idx].halo_radius_ratio = 2.4F;
      atoms[idx].dim_factor = 1.0F;
    }
  }
  std::vector<render3d::LineSegment> guides;
  constexpr render3d::RgbaColor K_GUIDE_COLOR{.r = 0, .g = 229, .b = 255, .a = 255};
  for (std::size_t seg = 0; seg + 1 < measured_atom_indices_.size(); ++seg) {
    const std::size_t idx_a = measured_atom_indices_[seg];
    const std::size_t idx_b = measured_atom_indices_[seg + 1];
    if (idx_a < atoms.size() && idx_b < atoms.size()) {
      guides.push_back(render3d::LineSegment{
          .start = atoms[idx_a].position,
          .end = atoms[idx_b].position,
          .color = K_GUIDE_COLOR,
      });
    }
  }
  scene_->setGuideLines(std::move(guides));
}

void Structure3DController::syncMeasurementToWindow() {
  std::string label;
  std::vector<MeasurementLabelItem> projected_labels;
  {
    const std::scoped_lock lock(mutex_);
    if (scene_ != nullptr && !measured_atom_indices_.empty()) {
      const auto &atoms = scene_->atoms();
      const auto valid = [&atoms](std::size_t slot, const std::vector<std::size_t> &indices) {
        return slot < indices.size() && indices[slot] < atoms.size();
      };
      if (measured_atom_indices_.size() == 1 && valid(0, measured_atom_indices_)) {
        label = std::format("Ruler: Atom #{} — Click 2nd atom",
                            atoms[measured_atom_indices_[0]].id + 1);
      } else if (measured_atom_indices_.size() == 2 && valid(0, measured_atom_indices_) &&
                 valid(1, measured_atom_indices_)) {
        const auto &pos0 = atoms[measured_atom_indices_[0]].position;
        const auto &pos1 = atoms[measured_atom_indices_[1]].position;
        const float dist = math::norm(pos1 - pos0);
        label = std::format("d(1–2) = {:.3f} Å  •  Click 3rd for angle", dist);
        appendProjectedLabel(camera_, (pos0 + pos1) * 0.5F, std::format("{:.2f} Å", dist),
                             projected_labels);
      } else if (measured_atom_indices_.size() == 3 && valid(0, measured_atom_indices_) &&
                 valid(1, measured_atom_indices_) && valid(2, measured_atom_indices_)) {
        const auto &pos0 = atoms[measured_atom_indices_[0]].position;
        const auto &pos1 = atoms[measured_atom_indices_[1]].position;
        const auto &pos2 = atoms[measured_atom_indices_[2]].position;
        const float d12 = math::norm(pos0 - pos1);
        const float d23 = math::norm(pos2 - pos1);
        const float cos_theta = std::clamp(
            math::dot(pos0 - pos1, pos2 - pos1) / std::max(d12 * d23, 1e-6F), -1.0F, 1.0F);
        const float angle_deg = std::acos(cos_theta) * (180.0F / 3.14159265F);
        label = std::format("θ(1–2–3) = {:.2f}°  •  d₁₂ = {:.2f} Å  •  Click 4th for dihedral",
                            angle_deg, d12);
        appendProjectedLabel(camera_, (pos0 + pos1) * 0.5F, std::format("{:.2f} Å", d12),
                             projected_labels);
        appendProjectedLabel(camera_, (pos1 + pos2) * 0.5F, std::format("{:.2f} Å", d23),
                             projected_labels);
        appendProjectedLabel(camera_, pos1, std::format("{:.1f}°", angle_deg), projected_labels);
      } else if (measured_atom_indices_.size() >= 4 && valid(0, measured_atom_indices_) &&
                 valid(1, measured_atom_indices_) && valid(2, measured_atom_indices_) &&
                 valid(3, measured_atom_indices_)) {
        const auto &pos0 = atoms[measured_atom_indices_[0]].position;
        const auto &pos1 = atoms[measured_atom_indices_[1]].position;
        const auto &pos2 = atoms[measured_atom_indices_[2]].position;
        const auto &pos3 = atoms[measured_atom_indices_[3]].position;
        const float dihedral_deg = computeDihedralDeg(pos0, pos1, pos2, pos3);
        const float d23 = math::norm(pos2 - pos1);
        label = std::format("φ(1–2–3–4) = {:.2f}°  •  d₂₃ = {:.2f} Å", dihedral_deg, d23);
        appendProjectedLabel(camera_, (pos1 + pos2) * 0.5F, std::format("φ {:.1f}°", dihedral_deg),
                             projected_labels);
      }
    }
  }
  auto labels_model = std::make_shared<slint::VectorModel<MeasurementLabelItem>>(projected_labels);
  safeInvokeOnWindow([this, label = std::move(label), labels_model = std::move(labels_model)] {
    window_.global<Structure3DState>().set_structure_3d_measurement_text(
        slint::SharedString(label));
    window_.global<Structure3DState>().set_structure_3d_measurement_labels(labels_model);
  });
}

void Structure3DController::setRadialBrushDistance(std::optional<double> r_angstrom) {
  std::string brush_label;
  bool changed = false;
  {
    const std::scoped_lock lock(mutex_);
    if (radial_brush_r_.has_value() != r_angstrom.has_value() ||
        (r_angstrom.has_value() && std::abs(*radial_brush_r_ - *r_angstrom) > 0.02)) {
      radial_brush_r_ = r_angstrom;
      changed = true;
      if (scene_ != nullptr) {
        if (phase_service_ != nullptr) {
          const auto active_frame = streamer_.hasTrajectory() ? streamer_.currentFrameIndex() : 0UL;
          phase_service_->applyVisualsToScene(*scene_, active_frame);
        }
        applyAtomInspectionHighlightLocked();
        std::size_t matched_atoms = 0;
        applyRadialBrushHighlightLocked(matched_atoms);
        applySlabClippingLocked();
        scene_dirty_ = true;
        if (radial_brush_r_.has_value()) {
          brush_label =
              std::format("Shell r = {:.2f} ± 0.15 Å ({} atoms)", *radial_brush_r_, matched_atoms);
        }
      }
    }
  }
  if (!changed) {
    return;
  }
  safeInvokeOnWindow([this, brush_label] {
    window_.global<Structure3DState>().set_structure_3d_radial_brush_text(
        slint::SharedString(brush_label));
  });
  requestRender(false);
}

void Structure3DController::applyRadialBrushHighlightLocked(std::size_t &matched_atoms) {
  matched_atoms = 0;
  if (scene_ == nullptr || !radial_brush_r_.has_value()) {
    return;
  }
  auto &atoms = scene_->atoms();
  if (atoms.empty()) {
    return;
  }
  constexpr float SHELL_HALF_WIDTH = 0.15F;
  const auto target_r = static_cast<float>(*radial_brush_r_);
  const float r_lo = std::max(0.0F, target_r - SHELL_HALF_WIDTH);
  const float r_hi = target_r + SHELL_HALF_WIDTH;
  const float r_lo_sq = r_lo * r_lo;
  const float r_hi_sq = r_hi * r_hi;

  std::vector<bool> in_shell(atoms.size(), false);
  if (picked_atom_index_.has_value() && *picked_atom_index_ < atoms.size()) {
    markShellAroundAtom(atoms, *picked_atom_index_, r_lo_sq, r_hi_sq, in_shell);
  } else {
    markAllShellPairs(atoms, r_lo_sq, r_hi_sq, in_shell);
  }

  for (std::size_t idx = 0; idx < atoms.size(); ++idx) {
    if (in_shell[idx]) {
      ++matched_atoms;
      atoms[idx].halo_color = {.r = 86, .g = 180, .b = 233, .a = 215};
      atoms[idx].halo_radius_ratio = 2.2F;
      atoms[idx].dim_factor = 1.0F;
    } else {
      atoms[idx].dim_factor = std::min(atoms[idx].dim_factor, 0.25F);
    }
  }
}

} // namespace correlation::app
