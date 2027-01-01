/**
 * @file DeckCommand.cpp
 * @brief Implementation of the `correlation-cli deck` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/DeckCommand.hpp"
#include "decks/DftDeckDispatcher.hpp"
#include "decks/DftTaskSpec.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "decks/PotcarAssembler.hpp"
#include "readers/FileReader.hpp"

#include <algorithm>
#include <cctype>
#include <iostream>
#include <string>

namespace correlation::cli {

namespace {

[[nodiscard]] std::string toLowerCopy(std::string_view input) {
  std::string out(input);
  std::ranges::transform(out, out.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return out;
}

[[nodiscard]] decks::VaspPreset parseVaspPreset(std::string_view name) {
  const std::string low = toLowerCopy(name);
  if (low == "relax" || low == "geomopt" || low == "opt") {
    return decks::VaspPreset::Relax;
  }
  if (low == "bands" || low == "band") {
    return decks::VaspPreset::BandStructure;
  }
  if (low == "dos") {
    return decks::VaspPreset::Dos;
  }
  if (low == "phonon" || low == "phonons") {
    return decks::VaspPreset::Phonon;
  }
  if (low == "aimd" || low == "md") {
    return decks::VaspPreset::AIMD;
  }
  return decks::VaspPreset::Static;
}

[[nodiscard]] decks::CastepPreset parseCastepPreset(std::string_view name) {
  const std::string low = toLowerCopy(name);
  if (low == "relax" || low == "geomopt" || low == "opt") {
    return decks::CastepPreset::GeometryOptimization;
  }
  if (low == "bands" || low == "band") {
    return decks::CastepPreset::BandStructure;
  }
  if (low == "dos") {
    return decks::CastepPreset::Dos;
  }
  if (low == "phonon" || low == "phonons") {
    return decks::CastepPreset::Phonon;
  }
  if (low == "aimd" || low == "md") {
    return decks::CastepPreset::AIMD;
  }
  return decks::CastepPreset::SinglePoint;
}

[[nodiscard]] decks::LammpsPreset parseLammpsPreset(std::string_view name) {
  const std::string low = toLowerCopy(name);
  if (low == "nvt") {
    return decks::LammpsPreset::NVT;
  }
  if (low == "npt") {
    return decks::LammpsPreset::NPT;
  }
  if (low == "melt" || low == "meltquench") {
    return decks::LammpsPreset::MeltQuench;
  }
  return decks::LammpsPreset::Minimize;
}

[[nodiscard]] std::expected<decks::InputDeck, std::string>
buildDeckForCode(const core::Cell &cell, const DeckCommandOptions &opts, const std::string &code) {
  if (code == "vasp") {
    decks::VaspDeckSpec spec{};
    spec.preset = parseVaspPreset(opts.preset);
    spec.encut_ev = opts.cutoff_ev;
    spec.kpoint_spacing = opts.kspacing;
    spec.md_temperature_k = opts.temperature_k;
    return decks::VaspDeckGenerator::generate(cell, spec);
  }
  if (code == "castep") {
    decks::CastepDeckSpec spec{};
    spec.seed_name = opts.seed_name;
    spec.preset = parseCastepPreset(opts.preset);
    spec.cutoff_energy_ev = opts.cutoff_ev;
    spec.kpoint_mp_spacing = opts.kspacing;
    spec.md_temperature_k = opts.temperature_k;
    return decks::CastepDeckGenerator::generate(cell, spec);
  }
  if (code == "qe" || code == "quantum_espresso" || code == "dmol" || code == "dmol3") {
    decks::DftTaskSpec spec{};
    spec.code = (code == "dmol" || code == "dmol3") ? decks::DftCode::DMol3
                                                    : decks::DftCode::QuantumEspresso;
    spec.seed_name = opts.seed_name;
    if (const auto parsed_task = decks::parseDftTaskType(opts.preset); parsed_task) {
      spec.task = *parsed_task;
    }
    spec.cutoff_energy_ev = opts.cutoff_ev;
    spec.kpoint_spacing_inv_a = opts.kspacing;
    spec.md_temperature_k = opts.temperature_k;
    return decks::DftDeckDispatcher::generate(cell, spec);
  }
  if (code == "lammps") {
    decks::LammpsDeckSpec spec{};
    spec.seed_name = opts.seed_name;
    spec.preset = parseLammpsPreset(opts.preset);
    spec.temperature_k = opts.temperature_k;
    return decks::LammpsDeckGenerator::generate(cell, spec);
  }
  return std::unexpected("unsupported --code '" + opts.code +
                         "' (expected vasp, castep, qe, dmol3, or lammps)");
}

} // namespace

int executeDeck(const DeckCommandOptions &opts) {
  try {
    const auto cell_res = readers::readStructureExpected(opts.input_file);
    if (!cell_res) {
      std::cerr << "Error: " << cell_res.error() << "\n";
      return 1;
    }

    const std::string code = toLowerCopy(opts.code);
    const auto deck_res = buildDeckForCode(*cell_res, opts, code);

    if (!deck_res) {
      std::cerr << "Error: " << deck_res.error() << "\n";
      return 1;
    }
    if (const auto write_res = deck_res->writeToDirectory(opts.output_dir); !write_res) {
      std::cerr << "Error: " << write_res.error() << "\n";
      return 1;
    }
    std::cout << "Generated " << deck_res->files.size() << " " << code << " deck file(s) in '"
              << opts.output_dir << "'\n";

    if (code == "vasp" && !opts.potcar_root.empty()) {
      std::vector<std::string> species;
      for (const auto &atom : cell_res->atoms()) {
        const std::string &sym = atom.element().symbol;
        if (std::ranges::find(species, sym) == species.end()) {
          species.push_back(sym);
        }
      }
      const std::string prof_low = toLowerCopy(opts.potcar_profile);
      decks::PotcarProfile profile = decks::PotcarProfile::Recommended;
      if (prof_low == "standard") {
        profile = decks::PotcarProfile::Standard;
      } else if (prof_low == "gw") {
        profile = decks::PotcarProfile::GW;
      }
      const auto pot_path = std::filesystem::path(opts.output_dir) / "POTCAR";
      const auto pot_res =
          decks::PotcarAssembler::assembleToFile(species, pot_path, opts.potcar_root, profile);
      if (!pot_res) {
        std::cerr << "Error: " << pot_res.error() << "\n";
        return 1;
      }
      std::cout << "Assembled local POTCAR (" << pot_res->resolved_dirs.size()
                << " species, max ENMAX=" << pot_res->max_enmax_ev << " eV)\n";
    }
    return 0;
  } catch (const std::exception &e) {
    std::cerr << "Error: " << e.what() << "\n";
    return 1;
  }
}

} // namespace correlation::cli
