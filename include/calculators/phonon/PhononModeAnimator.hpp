/**
 * @file PhononModeAnimator.hpp
 * @brief Generates multi-frame displaced Trajectory animations of harmonic phonon eigenmodes.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "results/CalculationResult.hpp"

#include <array>
#include <expected>
#include <string>

namespace correlation::calculators::phonon {

/**
 * @brief Parameters controlling phonon eigenmode displacement animation.
 */
struct ModeAnimationSettings {
  size_t qpoint_index{0};
  size_t mode_index{0};
  /// Peak atomic displacement amplitude in Angstroms.
  double amplitude_a{0.35};
  /// Number of frames spanning one full oscillation cycle [0, 2*pi).
  int num_frames{24};
  /// Optional supercell replication {na, nb, nc} to visualize non-Gamma (q != 0) modes.
  std::array<int, 3> supercell{1, 1, 1};
};

/**
 * @brief Builds periodic displaced Trajectory frames for a selected phonon eigenmode.
 */
class PhononModeAnimator {
public:
  /**
   * @brief Generates one full oscillation cycle of a phonon mode as a Trajectory.
   *
   * Applies r_i(t) = r_{i,0} + A * Re[e_i * exp(i * (2*pi * q . R - phi_t))] normalized so the
   * maximum atomic displacement equals `settings.amplitude_a`.
   */
  [[nodiscard]] static std::expected<core::Trajectory, std::string>
  animate(const core::Cell &cell, const results::PhononData &phonons,
          const ModeAnimationSettings &settings = {});
};

} // namespace correlation::calculators::phonon
