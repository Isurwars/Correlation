/**
 * @file PhononModeAnimator.cpp
 * @brief Implementation of harmonic phonon eigenmode trajectory animation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/PhononModeAnimator.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

namespace correlation::calculators::phonon {

namespace {

[[nodiscard]] double maxEigenvectorNorm(const results::PhononMode &mode) noexcept {
  double max_n = 0.0;
  for (const auto &vec : mode.eigenvectors) {
    const double n2 = std::norm(vec[0]) + std::norm(vec[1]) + std::norm(vec[2]);
    max_n = std::max(max_n, std::sqrt(n2));
  }
  return max_n;
}

[[nodiscard]] core::Cell buildDisplacedFrame(const core::Cell &base_cell,
                                             const results::PhononMode &mode,
                                             const std::array<double, 3> &qpt,
                                             const std::array<int, 3> &supercell, double phase_rad,
                                             double scale) {
  const auto &lv = base_cell.latticeVectors();
  const math::Vector3<real_t> sa = lv[0] * static_cast<real_t>(supercell[0]);
  const math::Vector3<real_t> sb = lv[1] * static_cast<real_t>(supercell[1]);
  const math::Vector3<real_t> sc = lv[2] * static_cast<real_t>(supercell[2]);

  core::Cell frame(sa, sb, sc);
  const size_t n_base = base_cell.atomCount();
  frame.reserveAtoms(n_base * static_cast<size_t>(supercell[0] * supercell[1] * supercell[2]));

  for (int ia = 0; ia < supercell[0]; ++ia) {
    for (int ib = 0; ib < supercell[1]; ++ib) {
      for (int ic = 0; ic < supercell[2]; ++ic) {
        const math::Vector3<real_t> shift =
            lv[0] * static_cast<real_t>(ia) + lv[1] * static_cast<real_t>(ib) +
            lv[2] * static_cast<real_t>(ic);
        const double q_dot_r =
            2.0 * std::numbers::pi *
            (qpt[0] * static_cast<double>(ia) + qpt[1] * static_cast<double>(ib) +
             qpt[2] * static_cast<double>(ic));
        const std::complex<double> phase_factor = std::polar(1.0, q_dot_r - phase_rad);

        for (size_t i = 0; i < n_base; ++i) {
          const auto &atom = base_cell.atoms()[i];
          const auto &eig = mode.eigenvectors[i];
          const math::Vector3<real_t> disp{
              static_cast<real_t>(scale * (eig[0] * phase_factor).real()),
              static_cast<real_t>(scale * (eig[1] * phase_factor).real()),
              static_cast<real_t>(scale * (eig[2] * phase_factor).real()),
          };
          frame.addAtom(atom.element().symbol, atom.position() + shift + disp);
        }
      }
    }
  }
  return frame;
}

} // namespace

std::expected<core::Trajectory, std::string>
PhononModeAnimator::animate(const core::Cell &cell, const results::PhononData &phonons,
                            const ModeAnimationSettings &settings) {
  if (cell.isEmpty()) {
    return std::unexpected("PhononModeAnimator: base cell is empty.");
  }
  if (settings.num_frames < 1 || settings.amplitude_a < 0.0 || settings.supercell[0] < 1 ||
      settings.supercell[1] < 1 || settings.supercell[2] < 1) {
    return std::unexpected("PhononModeAnimator: invalid animation settings.");
  }
  if (settings.qpoint_index >= phonons.modes_by_qpoint.size()) {
    return std::unexpected("PhononModeAnimator: qpoint_index out of range.");
  }
  const auto &modes = phonons.modes_by_qpoint[settings.qpoint_index];
  if (settings.mode_index >= modes.size()) {
    return std::unexpected("PhononModeAnimator: mode_index out of range.");
  }
  const auto &mode = modes[settings.mode_index];
  if (mode.eigenvectors.size() < cell.atomCount()) {
    return std::unexpected("PhononModeAnimator: mode eigenvectors do not match cell atom count.");
  }

  const double max_norm = maxEigenvectorNorm(mode);
  if (max_norm < 1e-12) {
    return std::unexpected("PhononModeAnimator: mode eigenvector is zero.");
  }
  const double scale = settings.amplitude_a / max_norm;
  const std::array<double, 3> qpt = (settings.qpoint_index < phonons.qpoints.size())
                                        ? phonons.qpoints[settings.qpoint_index]
                                        : std::array<double, 3>{0.0, 0.0, 0.0};

  core::Trajectory traj;
  for (int f = 0; f < settings.num_frames; ++f) {
    const double phi =
        2.0 * std::numbers::pi * static_cast<double>(f) / static_cast<double>(settings.num_frames);
    traj.addFrame(buildDisplacedFrame(cell, mode, qpt, settings.supercell, phi, scale));
  }
  return traj;
}

} // namespace correlation::calculators::phonon
