/**
 * @file LammpsDataReader.hpp
 * @brief Reader for LAMMPS `data` / `.lmp` topology and structure files (orthogonal/triclinic
 * boxes, Masses, Atoms across atomic/charge/molecular/full styles, and Velocities).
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
 * @class LammpsDataReader
 * @brief Parses LAMMPS `data` / `.lmp` structure files into a Cell with optional PropertyTable
 * columns ("charge", "mol_id") and velocities.
 */
class LammpsDataReader : public BaseReader {
public:
  [[nodiscard]] std::string getName() const override { return "LAMMPS Data"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override {
    return {".data", ".lmp"};
  }
  [[nodiscard]] bool isTrajectory() const override { return false; }

  [[nodiscard]] correlation::core::Cell
  readStructure(const std::string &filename,
                ProgressCallback progress_callback = nullptr) override;

  [[nodiscard]] correlation::core::Trajectory
  readTrajectory(const std::string &filename,
                 ProgressCallback progress_callback = nullptr) override;
};

} // namespace correlation::readers
