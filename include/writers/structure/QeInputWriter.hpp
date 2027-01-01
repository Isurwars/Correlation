/**
 * @file QeInputWriter.hpp
 * @brief Writer for Quantum ESPRESSO pw.x structure input files (.pwi / .qe).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "writers/structure/BaseStructureWriter.hpp"

namespace correlation::writers::structure {

/**
 * @brief Writer for Quantum ESPRESSO pw.x input structure files.
 */
class QeInputWriter : public BaseStructureWriter {
public:
  [[nodiscard]] std::string getName() const override { return "Quantum ESPRESSO pw.x"; }
  [[nodiscard]] std::vector<std::string> getExtensions() const override { return {"pwi", "qe"}; }

  void write(const std::string &filepath, const correlation::core::Cell &cell,
             const StructureWriterOptions &options = {}) const override;
};

} // namespace correlation::writers::structure
