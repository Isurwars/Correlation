/**
 * @file PhononSceneAdapter.cpp
 * @brief Implementation of PhononSceneAdapter bridging PhononModeAnimator into Scene3D.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/PhononSceneAdapter.hpp"

#include <cmath>
#include <cstddef>

namespace correlation::render3d {

std::expected<size_t, std::string>
PhononSceneAdapter::attachEigenvectorArrows(Scene3D &scene, const core::Cell &cell,
                                            const results::PhononData &phonons,
                                            const PhononArrowOptions &options) {
  if (options.qpoint_index >= phonons.modes_by_qpoint.size()) {
    return std::unexpected("PhononSceneAdapter: qpoint_index out of range.");
  }
  const auto &qmodes = phonons.modes_by_qpoint[options.qpoint_index];
  if (options.mode_index >= qmodes.size()) {
    return std::unexpected("PhononSceneAdapter: mode_index out of range.");
  }
  const auto &eigvecs = qmodes[options.mode_index].eigenvectors;
  if (eigvecs.empty()) {
    return std::unexpected("PhononSceneAdapter: selected phonon mode has no eigenvectors.");
  }

  const size_t natoms = std::min(cell.atomCount(), eigvecs.size());
  size_t attached = 0U;
  for (size_t idx = 0U; idx < natoms; ++idx) {
    const auto vec_x = static_cast<float>(eigvecs[idx][0].real()) * options.arrow_scale;
    const auto vec_y = static_cast<float>(eigvecs[idx][1].real()) * options.arrow_scale;
    const auto vec_z = static_cast<float>(eigvecs[idx][2].real()) * options.arrow_scale;
    const float mag = std::sqrt(vec_x * vec_x + vec_y * vec_y + vec_z * vec_z);
    if (mag < 1e-5F) {
      continue;
    }
    const auto &pos = cell.atoms()[idx].position();
    ArrowInstance arrow{};
    arrow.origin = {static_cast<float>(pos.x()), static_cast<float>(pos.y()),
                    static_cast<float>(pos.z())};
    arrow.vector = {vec_x, vec_y, vec_z};
    arrow.color = {.r = 255, .g = 120, .b = 60, .a = 240};
    scene.addArrow(arrow);
    ++attached;
  }
  return attached;
}

std::expected<std::vector<std::shared_ptr<Scene3D>>, std::string>
PhononSceneAdapter::buildAnimatedScenes(const core::Cell &cell, const results::PhononData &phonons,
                                        const calculators::phonon::ModeAnimationSettings &settings,
                                        bool include_arrows) {
  const auto traj_res = calculators::phonon::PhononModeAnimator::animate(cell, phonons, settings);
  if (!traj_res) {
    return std::unexpected(traj_res.error());
  }

  std::vector<std::shared_ptr<Scene3D>> scenes;
  scenes.reserve(traj_res->getFrameCount());
  for (size_t frame = 0U; frame < traj_res->getFrameCount(); ++frame) {
    const auto &frame_cell = traj_res->getFrame(frame);
    auto scene = Scene3D::fromCell(frame_cell, 1.05, true, false);
    if (include_arrows && settings.supercell == std::array<int, 3>{1, 1, 1}) {
      const PhononArrowOptions arrow_opts{
          .qpoint_index = settings.qpoint_index,
          .mode_index = settings.mode_index,
          .arrow_scale = static_cast<float>(settings.amplitude_a * 2.5),
      };
      if (const auto arrow_res = attachEigenvectorArrows(*scene, frame_cell, phonons, arrow_opts);
          !arrow_res) {
        return std::unexpected(arrow_res.error());
      }
    }
    scenes.push_back(std::move(scene));
  }
  return scenes;
}

} // namespace correlation::render3d
