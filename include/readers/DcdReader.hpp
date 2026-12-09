/**
 * @file DcdReader.hpp
 * @brief Binary CHARMM / NAMD / LAMMPS Fortran-record DCD trajectory reader.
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
 * @class DcdReader
 * @brief Reads multi-frame binary DCD trajectories (CHARMM/NAMD/LAMMPS) with unit-cell blocks.
 */
class DcdReader : public BaseReader {
public:
  [[nodiscard]] std::string getName() const override { return "DCD Binary Trajectory"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override { return {".dcd"}; }
  [[nodiscard]] bool isTrajectory() const override { return true; }

  [[nodiscard]] correlation::core::Cell
  readStructure(const std::string &filename,
                ProgressCallback progress_callback = nullptr) override;

  [[nodiscard]] correlation::core::Trajectory
  readTrajectory(const std::string &filename,
                 ProgressCallback progress_callback = nullptr) override;
};

} // namespace correlation::readers
