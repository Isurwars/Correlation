/**
 * @file PhononSceneAdapter.hpp
 * @brief Bridges PhononModeAnimator and harmonic phonon eigenvectors into Scene3D frames and
 *        displacement ArrowInstance overlays for live 3D playback and video export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/phonon/PhononModeAnimator.hpp"
#include "core/Cell.hpp"
#include "render3d/Scene3D.hpp"
#include "results/CalculationResult.hpp"

#include <expected>
#include <memory>
#include <string>
#include <vector>

namespace correlation::render3d {

/**
 * @struct PhononArrowOptions
 * @brief Mode selection and scaling parameters for phonon eigenvector arrow glyphs.
 */
struct PhononArrowOptions {
  size_t qpoint_index{0U};
  size_t mode_index{0U};
  float arrow_scale{1.5F};
};

/**
 * @class PhononSceneAdapter
 * @brief Stateless adapter for phonon eigenmode 3D visualization and animation.
 */
class PhononSceneAdapter {
public:
  /**
   * @brief Appends real-part phonon displacement eigenvector ArrowInstance glyphs to `scene`.
   * @return Number of arrow glyphs attached, or an error string.
   */
  [[nodiscard]] static std::expected<size_t, std::string>
  attachEigenvectorArrows(Scene3D &scene, const core::Cell &cell,
                          const results::PhononData &phonons,
                          const PhononArrowOptions &options = {});

  /**
   * @brief Builds a full oscillation cycle of Scene3D frames (optionally with eigenvector arrows).
   */
  [[nodiscard]] static std::expected<std::vector<std::shared_ptr<Scene3D>>, std::string>
  buildAnimatedScenes(const core::Cell &cell, const results::PhononData &phonons,
                      const calculators::phonon::ModeAnimationSettings &settings = {},
                      bool include_arrows = true);
};

} // namespace correlation::render3d
