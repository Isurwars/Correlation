/**
 * @file VaspOutcarReader.hpp
 * @brief Trajectory reader for VASP OUTCAR files (positions, cell, energy, and forces per step).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "readers/BaseReader.hpp"

#include <string>
#include <vector>

namespace correlation::readers {

/**
 * @brief Reads ionic trajectories from VASP OUTCAR files with per-frame energies and forces.
 */
class VaspOutcarReader final : public BaseReader {
public:
  [[nodiscard]] std::string getName() const override { return "VASP OUTCAR"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override { return {".outcar"}; }
  [[nodiscard]] bool isTrajectory() const override { return true; }

  [[nodiscard]] core::Cell readStructure(const std::string &filename,
                                         ProgressCallback progress_callback = nullptr) override;

  [[nodiscard]] core::Trajectory
  readTrajectory(const std::string &filename,
                 ProgressCallback progress_callback = nullptr) override;
};

} // namespace correlation::readers
