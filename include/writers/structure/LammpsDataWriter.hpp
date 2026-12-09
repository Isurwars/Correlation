/**
 * @file LammpsDataWriter.hpp
 * @brief Writer for LAMMPS `data` / `.lmp` files (box, Masses, Atoms, optional charges &
 * velocities).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "writers/structure/BaseStructureWriter.hpp"

#include <string>
#include <vector>

namespace correlation::writers::structure {

/**
 * @class LammpsDataWriter
 * @brief Serializes a Cell to LAMMPS `data` format (atomic or charge style with optional
 * velocities).
 */
class LammpsDataWriter : public BaseStructureWriter {
public:
  [[nodiscard]] std::string getName() const override { return "LAMMPS Data"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override { return {"data", "lmp"}; }

  void write(const std::string &filepath, const correlation::core::Cell &cell,
             const StructureWriterOptions &options = {}) const override;
};

} // namespace correlation::writers::structure
