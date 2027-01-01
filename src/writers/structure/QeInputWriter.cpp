/**
 * @file QeInputWriter.cpp
 * @brief Implementation of the Quantum ESPRESSO pw.x structure file writer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "writers/structure/QeInputWriter.hpp"
#include "decks/PpMetadataRegistry.hpp"
#include "physics/PhysicalData.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <cmath>
#include <format>
#include <fstream>
#include <stdexcept>
#include <string>

namespace correlation::writers::structure {

const bool QE_INPUT_REGISTERED =
    StructureWriterFactory::registerTypeSafe<QeInputWriter>("QeInputWriter");

namespace {

void validateCellForQe(const core::Cell &cell, const std::string &filepath) {
  if (static_cast<double>(cell.volume()) <= 1e-9) {
    throw std::runtime_error(
        std::format("Cannot write QE input to '{}': cell volume is degenerate.", filepath));
  }
  if (cell.isEmpty()) {
    throw std::runtime_error(
        std::format("Cannot write QE input to '{}': cell contains no atoms.", filepath));
  }
}

void writeAtomicPositions(std::ostream &out, const core::Cell &cell, bool use_fractional) {
  if (use_fractional) {
    out << "ATOMIC_POSITIONS {crystal}\n";
    const auto &inv_lat = cell.inverseLatticeVectors();
    for (const auto &atom : cell.atomSpan()) {
      const auto frac = inv_lat * atom.position();
      out << std::format("  {:4s} {:14.9f} {:14.9f} {:14.9f}\n", atom.element().symbol,
                         static_cast<double>(frac.x()), static_cast<double>(frac.y()),
                         static_cast<double>(frac.z()));
    }
    return;
  }
  out << "ATOMIC_POSITIONS {angstrom}\n";
  for (const auto &atom : cell.atomSpan()) {
    const auto &pos = atom.position();
    out << std::format("  {:4s} {:14.9f} {:14.9f} {:14.9f}\n", atom.element().symbol,
                       static_cast<double>(pos.x()), static_cast<double>(pos.y()),
                       static_cast<double>(pos.z()));
  }
}

} // namespace

void QeInputWriter::write(const std::string &filepath, const core::Cell &cell,
                          const StructureWriterOptions &options) const {
  validateCellForQe(cell, filepath);

  std::ofstream out(filepath);
  if (!out.is_open()) {
    throw std::runtime_error(std::format("Failed to open '{}' for writing QE input.", filepath));
  }

  const auto rec = decks::PpMetadataRegistry::recommendQeCutoffs(cell);
  out << "&CONTROL\n"
      << "  calculation = 'scf'\n"
      << "  prefix = 'pwscf'\n"
      << "  pseudo_dir = './pseudo'\n"
      << "  outdir = './out'\n"
      << "/\n\n";

  out << "&SYSTEM\n"
      << "  ibrav = 0\n"
      << std::format("  nat = {}\n", cell.atomCount())
      << std::format("  ntyp = {}\n", cell.elementSpan().size())
      << std::format("  ecutwfc = {:.1f}\n", rec.ecutwfc_ry)
      << std::format("  ecutrho = {:.1f}\n", rec.ecutrho_ry) << "/\n\n";

  out << "&ELECTRONS\n"
      << "  conv_thr = 1.0d-8\n"
      << "/\n\n";

  out << "ATOMIC_SPECIES\n";
  for (const auto &entry : rec.species_entries) {
    const double mass = physics::getAtomicMass(entry.symbol);
    out << std::format("  {:4s} {:10.5f} {}\n", entry.symbol, mass > 0.0 ? mass : 1.0,
                       entry.filename);
  }
  out << "\nCELL_PARAMETERS {angstrom}\n";
  const auto &lat = cell.latticeVectors();
  for (std::size_t row = 0; row < 3; ++row) {
    out << std::format("  {:16.10f} {:16.10f} {:16.10f}\n", static_cast<double>(lat[row][0]),
                       static_cast<double>(lat[row][1]), static_cast<double>(lat[row][2]));
  }
  out << "\n";
  writeAtomicPositions(out, cell, options.fractional);
  out << "\nK_POINTS {automatic}\n"
      << "  4 4 4 0 0 0\n";
}

} // namespace correlation::writers::structure
