/**
 * @file ExtXyzWriter.hpp
 * @brief Extended XYZ (`.extxyz` / `.xyz`) writer serializing Lattice and all PropertyTable
 * columns.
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
 * @class ExtXyzWriter
 * @brief Serializes a Cell with Lattice metadata and all PropertyTable columns to Extended XYZ.
 */
class ExtXyzWriter : public BaseStructureWriter {
public:
  [[nodiscard]] std::string getName() const override { return "Extended XYZ"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override {
    return {"extxyz", "xyz"};
  }

  void write(const std::string &filepath, const correlation::core::Cell &cell,
             const StructureWriterOptions &options = {}) const override;
};

} // namespace correlation::writers::structure
