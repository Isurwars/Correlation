/**
 * @file DeckCommand.hpp
 * @brief CLI subcommand `correlation-cli deck` for generating CASTEP, VASP, and LAMMPS input decks.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <string>

namespace correlation::cli {

/**
 * @brief Options for the `correlation-cli deck` subcommand.
 */
struct DeckCommandOptions {
  std::string input_file;          ///< Source atomic structure file (required).
  std::string output_dir{"deck"};  ///< Destination directory for generated files.
  std::string code{"vasp"};        ///< Target code: vasp, castep, or lammps.
  std::string preset{"static"};    ///< Preset name (static/relax/bands/dos/phonon/aimd/min/nvt/npt/melt).
  std::string seed_name{"run"};    ///< Base filename seed for CASTEP/LAMMPS.
  double cutoff_ev{520.0};         ///< Plane-wave cutoff energy in eV.
  double kspacing{0.04};           ///< Reciprocal-space k-point spacing (1/Angstrom).
  double temperature_k{300.0};     ///< Target thermostat temperature in Kelvin.
  std::string potcar_root;         ///< Optional local VASP_PP_PATH root for POTCAR assembly.
  std::string potcar_profile{"recommended"}; ///< POTCAR profile: standard, recommended, gw.
};

/**
 * @brief Executes the `correlation-cli deck` subcommand.
 * @return 0 on success, non-zero on error.
 */
int executeDeck(const DeckCommandOptions &opts);

} // namespace correlation::cli
