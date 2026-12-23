/**
 * @file SymmetryCommand.cpp
 * @brief Implementation of the `correlation-cli symmetry` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/SymmetryCommand.hpp"
#include "core/kspace/KPathGenerator.hpp"
#include "core/symmetry/SymmetryService.hpp"
#include "readers/FileReader.hpp"

#include <iomanip>
#include <iostream>

namespace correlation::cli {

namespace {

void printSymmetrySummary(const core::Cell &cell, const core::symmetry::SymmetryDataset &ds,
                          bool show_wyckoffs) {
  std::cout << "Space group:     " << ds.international_symbol << " (#" << ds.spacegroup_number
            << ")\n"
            << "Hall symbol:     " << ds.hall_symbol << " (#" << ds.hall_number << ")\n"
            << "Point group:     " << ds.pointgroup_symbol << "\n"
            << "Crystal system:  " << core::symmetry::SymmetryService::toString(ds.crystal_system)
            << "\n"
            << "Bravais lattice: " << core::symmetry::SymmetryService::toString(ds.bravais_lattice)
            << "\n"
            << "Symmetry ops:    " << ds.operations.size() << "\n"
            << "Atoms in cell:   " << cell.atomCount() << "\n";

  if (show_wyckoffs) {
    std::cout << "Wyckoff sites:\n";
    for (size_t i = 0; i < ds.wyckoffs.size() && i < cell.atomCount(); ++i) {
      std::cout << "  [" << i << "] " << cell.atoms()[i].element().symbol << "  " << ds.wyckoffs[i]
                << " (equiv: " << ds.equivalent_atoms[i] << ")\n";
    }
  }
}

void printKPathSummary(const core::kspace::KPath &kpath) {
  std::cout << "\nHigh-symmetry k-path (" << kpath.extended_label << "):\n  ";
  for (size_t i = 0; i < kpath.tick_positions.size(); ++i) {
    if (i > 0) {
      std::cout << " -> ";
    }
    std::cout << kpath.tick_positions[i].second;
  }
  std::cout << "\nSpecial points (fractional reciprocal):\n" << std::fixed << std::setprecision(4);
  for (const auto &[label, coords] : kpath.special_points) {
    std::cout << "  " << std::setw(4) << std::left << label << " (" << coords[0] << ", "
              << coords[1] << ", " << coords[2] << ")\n";
  }
}

} // namespace

int executeSymmetry(const SymmetryOptions &opts) {
  try {
    const auto cell_res = readers::readStructureExpected(opts.input_file);
    if (!cell_res) {
      std::cerr << "Error: " << cell_res.error() << "\n";
      return 1;
    }

    const core::Cell &cell = *cell_res;
    const auto ds_res =
        core::symmetry::SymmetryService::analyze(cell, opts.symprec, opts.angle_tolerance);
    if (!ds_res) {
      std::cerr << "Error: " << ds_res.error() << "\n";
      return 1;
    }

    printSymmetrySummary(cell, *ds_res, opts.show_wyckoffs);

    if (opts.show_kpath) {
      const auto kp_res =
          core::kspace::KPathGenerator::generate(cell, opts.kpath_points, opts.symprec);
      if (!kp_res) {
        std::cerr << "Error: " << kp_res.error() << "\n";
        return 1;
      }
      printKPathSummary(*kp_res);
    }
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
}

} // namespace correlation::cli
