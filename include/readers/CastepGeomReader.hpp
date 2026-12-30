/**
 * @file CastepGeomReader.hpp
 * @brief Trajectory reader for CASTEP `.geom` geometry optimization trajectories.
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
 * @brief Reads CASTEP `.geom` trajectories (Bohr/Hartree -> Angstrom/eV) with per-frame forces.
 */
class CastepGeomReader final : public BaseReader {
public:
  [[nodiscard]] std::string getName() const override { return "CASTEP Geometry"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override { return {".geom"}; }
  [[nodiscard]] bool isTrajectory() const override { return true; }

  [[nodiscard]] core::Cell readStructure(const std::string &filename,
                                         ProgressCallback progress_callback = nullptr) override;

  [[nodiscard]] core::Trajectory
  readTrajectory(const std::string &filename,
                 ProgressCallback progress_callback = nullptr) override;
};

} // namespace correlation::readers
