/**
 * @file LammpsDumpWriter.hpp
 * @brief Writer for LAMMPS `.dump` / `.lammpstrj` files including arbitrary PropertyTable columns.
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
 * @class LammpsDumpWriter
 * @brief Serializes a Cell and all attached PropertyTable columns to LAMMPS dump format.
 */
class LammpsDumpWriter : public BaseStructureWriter {
public:
  [[nodiscard]] std::string getName() const override { return "LAMMPS Dump"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override {
    return {"dump", "lammpstrj"};
  }

  void write(const std::string &filepath, const correlation::core::Cell &cell,
             const StructureWriterOptions &options = {}) const override;
};

} // namespace correlation::writers::structure
