/**
 * @file ExtXyzWriter.cpp
 * @brief Implementation of Extended XYZ writer preserving Lattice and all PropertyTable columns.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "writers/structure/ExtXyzWriter.hpp"
#include "core/PropertyTable.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <fstream>
#include <iomanip>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::writers::structure {

const bool EXTXYZ_WRITER_REGISTERED =
    StructureWriterFactory::registerTypeSafe<ExtXyzWriter>("ExtXyzWriter");

namespace {

[[nodiscard]] char extXyzTypeCode(core::PropertyType type) noexcept {
  if (type == core::PropertyType::Int32 || type == core::PropertyType::UInt8) {
    return 'I';
  }
  return 'R';
}

} // namespace

void ExtXyzWriter::write(const std::string &filepath, const correlation::core::Cell &cell,
                         const StructureWriterOptions & /*options*/) const {
  std::ofstream out(filepath, std::ios::trunc);
  if (!out) {
    throw std::runtime_error("Failed to open Extended XYZ file for writing: " + filepath);
  }

  const auto &atoms = cell.atoms();
  const auto &lat = cell.latticeVectors();
  const auto &props = cell.properties();
  std::vector<const core::PropertyColumn *> extra_cols;
  for (const auto &col_name : props.columnNames()) {
    if (const auto *col = props.find(col_name); col != nullptr && col->rowCount() == atoms.size()) {
      extra_cols.push_back(col);
    }
  }

  out << atoms.size() << "\n";
  out << std::fixed << std::setprecision(8);
  out << "Lattice=\"" << static_cast<double>(lat[0].x()) << " " << static_cast<double>(lat[0].y())
      << " " << static_cast<double>(lat[0].z()) << " " << static_cast<double>(lat[1].x()) << " "
      << static_cast<double>(lat[1].y()) << " " << static_cast<double>(lat[1].z()) << " "
      << static_cast<double>(lat[2].x()) << " " << static_cast<double>(lat[2].y()) << " "
      << static_cast<double>(lat[2].z()) << "\" Properties=species:S:1:pos:R:3";
  for (const auto *col : extra_cols) {
    out << ":" << col->name() << ":" << extXyzTypeCode(col->type()) << ":" << col->componentCount();
  }
  out << " pbc=\"T T T\"\n";

  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto &pos = atoms[idx].position();
    out << atoms[idx].element().symbol << " " << static_cast<double>(pos.x()) << " "
        << static_cast<double>(pos.y()) << " " << static_cast<double>(pos.z());
    for (const auto *col : extra_cols) {
      for (std::size_t comp = 0U; comp < col->componentCount(); ++comp) {
        out << " " << col->formatValue(idx, comp);
      }
    }
    out << "\n";
  }
}

} // namespace correlation::writers::structure
