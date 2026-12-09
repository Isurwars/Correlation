/**
 * @file LammpsDataWriter.cpp
 * @brief Implementation of LAMMPS `data` / `.lmp` writer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "writers/structure/LammpsDataWriter.hpp"
#include "core/PropertyTable.hpp"
#include "physics/PhysicalData.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::writers::structure {

const bool LAMMPS_DATA_WRITER_REGISTERED =
    StructureWriterFactory::registerTypeSafe<LammpsDataWriter>("LammpsDataWriter");

void LammpsDataWriter::write(const std::string &filepath, const correlation::core::Cell &cell,
                             const StructureWriterOptions &options) const {
  std::ofstream out(filepath, std::ios::trunc);
  if (!out) {
    throw std::runtime_error("Failed to open LAMMPS data file for writing: " + filepath);
  }

  const auto &atoms = cell.atoms();
  std::map<std::string, int> sym_to_type;
  std::vector<std::string> ordered_syms;
  for (const auto &atom : atoms) {
    const std::string &sym = atom.element().symbol;
    if (!sym_to_type.contains(sym)) {
      const int next_id = static_cast<int>(ordered_syms.size()) + 1;
      sym_to_type.emplace(sym, next_id);
      ordered_syms.push_back(sym);
    }
  }

  const auto &lat = cell.latticeVectors();
  const auto xhi = static_cast<double>(lat[0].x());
  const auto yhi = static_cast<double>(lat[1].y());
  const auto zhi = static_cast<double>(lat[2].z());
  const auto tilt_xy = static_cast<double>(lat[1].x());
  const auto tilt_xz = static_cast<double>(lat[2].x());
  const auto tilt_yz = static_cast<double>(lat[2].y());
  const bool triclinic =
      std::abs(tilt_xy) > 1e-6 || std::abs(tilt_xz) > 1e-6 || std::abs(tilt_yz) > 1e-6;

  out << (options.title.empty() ? "LAMMPS data file written by Correlation" : options.title)
      << "\n\n";
  out << atoms.size() << " atoms\n";
  out << ordered_syms.size() << " atom types\n\n";

  out << std::fixed << std::setprecision(8);
  out << "0.0 " << xhi << " xlo xhi\n";
  out << "0.0 " << yhi << " ylo yhi\n";
  out << "0.0 " << zhi << " zlo zhi\n";
  if (triclinic) {
    out << tilt_xy << " " << tilt_xz << " " << tilt_yz << " xy xz yz\n";
  }

  out << "\nMasses\n\n";
  for (std::size_t idx = 0U; idx < ordered_syms.size(); ++idx) {
    double mass = 1.0;
    if (const auto *elem_data = physics::detail::find(ordered_syms[idx]); elem_data != nullptr) {
      mass = static_cast<double>(elem_data->mass);
    }
    out << (idx + 1U) << " " << std::setprecision(6) << mass << " # " << ordered_syms[idx] << "\n";
  }

  const auto *charge_col = cell.properties().find("charge");
  const bool has_charge = charge_col != nullptr && charge_col->rowCount() == atoms.size();
  out << "\nAtoms # " << (has_charge ? "charge" : "atomic") << "\n\n";
  out << std::setprecision(8);
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto &pos = atoms[idx].position();
    const int type_id = sym_to_type.at(atoms[idx].element().symbol);
    out << (idx + 1U) << " " << type_id << " ";
    if (has_charge) {
      out << charge_col->formatValue(idx, 0U) << " ";
    }
    out << static_cast<double>(pos.x()) << " " << static_cast<double>(pos.y()) << " "
        << static_cast<double>(pos.z()) << "\n";
  }

  if (cell.hasVelocities()) {
    out << "\nVelocities\n\n";
    for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
      const auto vel = cell.atomVelocity(idx);
      out << (idx + 1U) << " " << static_cast<double>(vel.x()) << " "
          << static_cast<double>(vel.y()) << " " << static_cast<double>(vel.z()) << "\n";
    }
  }
}

} // namespace correlation::writers::structure
