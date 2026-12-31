/**
 * @file BuildCommand.hpp
 * @brief CLI subcommand `correlation-cli build` for atomistic structure builders
 *        (supercells, slabs, point defects, amorphous boxes, and strain).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <array>
#include <cstdint>
#include <string>

namespace correlation::cli {

/**
 * @brief Options for the `correlation-cli build` subcommand.
 */
struct BuildCommandOptions {
  std::string input_file;  ///< Optional input structure file (not required for --amorphous).
  std::string output_file; ///< Output structure file path (required).
  std::string to_format;   ///< Optional destination format override (e.g. poscar, cell, cif).
  std::array<int, 3> supercell{0, 0, 0}; ///< Diagonal supercell replication (na nb nc).
  std::array<int, 3> slab_miller{0, 0, 0}; ///< Miller indices (h k l) for slab cleaving.
  int slab_layers{4};
  double slab_vacuum_a{12.0};
  int vacancy_index{-1};       ///< 0-based atom index to remove as a vacancy.
  std::string substitute_spec; ///< "idx:Elem" (e.g. "0:Ge") substitution spec.
  std::string interstitial_spec; ///< "Elem:fx,fy,fz" or "Elem:auto" interstitial spec.
  std::string amorphous_spec;    ///< "El1:N1,El2:N2" composition for amorphous box packing.
  double amorphous_density{2.2}; ///< Target mass density (g/cm^3) for amorphous packing.
  double amorphous_min_dist{1.5};
  std::uint64_t seed{42U};
  double isotropic_strain{0.0}; ///< Optional isotropic linear strain (e.g. 0.02 for +2%).
};

/**
 * @brief Executes the `correlation-cli build` subcommand.
 * @return 0 on success, non-zero on error.
 */
int executeBuild(const BuildCommandOptions &opts);

} // namespace correlation::cli
