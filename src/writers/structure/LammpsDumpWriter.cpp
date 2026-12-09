/**
 * @file LammpsDumpWriter.cpp
 * @brief Implementation of LAMMPS `.dump` / `.lammpstrj` writer with PropertyTable columns.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "writers/structure/LammpsDumpWriter.hpp"
#include "core/PropertyTable.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::writers::structure {

const bool LAMMPS_DUMP_WRITER_REGISTERED =
    StructureWriterFactory::registerTypeSafe<LammpsDumpWriter>("LammpsDumpWriter");

void LammpsDumpWriter::write(const std::string &filepath, const correlation::core::Cell &cell,
                             const StructureWriterOptions & /*options*/) const {
  std::ofstream out(filepath, std::ios::trunc);
  if (!out) {
    throw std::runtime_error("Failed to open LAMMPS dump file for writing: " + filepath);
  }

  const auto &atoms = cell.atoms();
  const auto &lat = cell.latticeVectors();
  std::map<std::string, int> sym_to_type;
  int next_type = 1;
  for (const auto &atom : atoms) {
    if (!sym_to_type.contains(atom.element().symbol)) {
      sym_to_type.emplace(atom.element().symbol, next_type++);
    }
  }

  const auto &props = cell.properties();
  std::vector<const core::PropertyColumn *> extra_cols;
  for (const auto &col_name : props.columnNames()) {
    if (const auto *col = props.find(col_name); col != nullptr && col->rowCount() == atoms.size()) {
      extra_cols.push_back(col);
    }
  }

  out << "ITEM: TIMESTEP\n0\n";
  out << "ITEM: NUMBER OF ATOMS\n" << atoms.size() << "\n";
  out << std::fixed << std::setprecision(8);
  out << "ITEM: BOX BOUNDS pp pp pp\n";
  out << "0.0 " << static_cast<double>(lat[0].x()) << "\n";
  out << "0.0 " << static_cast<double>(lat[1].y()) << "\n";
  out << "0.0 " << static_cast<double>(lat[2].z()) << "\n";
  out << "ITEM: ATOMS id type element x y z";
  for (const auto *col : extra_cols) {
    if (col->componentCount() == 1U) {
      out << " " << col->name();
    } else {
      for (std::size_t comp = 0U; comp < col->componentCount(); ++comp) {
        out << " " << col->name() << "_" << comp;
      }
    }
  }
  out << "\n";

  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto &pos = atoms[idx].position();
    const std::string &sym = atoms[idx].element().symbol;
    out << (idx + 1U) << " " << sym_to_type.at(sym) << " " << sym << " "
        << static_cast<double>(pos.x()) << " " << static_cast<double>(pos.y()) << " "
        << static_cast<double>(pos.z());
    for (const auto *col : extra_cols) {
      for (std::size_t comp = 0U; comp < col->componentCount(); ++comp) {
        out << " " << col->formatValue(idx, comp);
      }
    }
    out << "\n";
  }
}

} // namespace correlation::writers::structure
