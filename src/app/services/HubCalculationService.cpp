/**
 * @file HubCalculationService.cpp
 * @brief Implementation of HubCalculationService for the Calculation Hub GUI panel.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/HubCalculationService.hpp"
#include "analysis/thermo/ThermoAnalyzer.hpp"
#include "calculators/electronic/BandGapCalculator.hpp"
#include "calculators/phonon/PhononThermodynamics.hpp"
#include "core/symmetry/SymmetryService.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <iomanip>
#include <sstream>

namespace correlation::app {

namespace {

[[nodiscard]] std::string formatDouble(double value, int precision) {
  std::ostringstream oss;
  oss << std::fixed << std::setprecision(precision) << value;
  return oss.str();
}

[[nodiscard]] std::string originToString(results::CodeOrigin origin) {
  switch (origin) {
  case results::CodeOrigin::CASTEP:
    return "CASTEP";
  case results::CodeOrigin::LAMMPS:
    return "LAMMPS";
  case results::CodeOrigin::VASP:
    return "VASP";
  case results::CodeOrigin::QuantumEspresso:
    return "Quantum ESPRESSO";
  case results::CodeOrigin::CP2K:
    return "CP2K";
  case results::CodeOrigin::MLIP:
    return "MLIP";
  case results::CodeOrigin::Unknown:
    return "Unknown";
  }
  return "Unknown";
}

[[nodiscard]] std::string crystalSystemToString(core::symmetry::CrystalSystem sys) {
  switch (sys) {
  case core::symmetry::CrystalSystem::Triclinic:
    return "Triclinic";
  case core::symmetry::CrystalSystem::Monoclinic:
    return "Monoclinic";
  case core::symmetry::CrystalSystem::Orthorhombic:
    return "Orthorhombic";
  case core::symmetry::CrystalSystem::Tetragonal:
    return "Tetragonal";
  case core::symmetry::CrystalSystem::Trigonal:
    return "Trigonal";
  case core::symmetry::CrystalSystem::Hexagonal:
    return "Hexagonal";
  case core::symmetry::CrystalSystem::Cubic:
    return "Cubic";
  }
  return "Unknown";
}

[[nodiscard]] std::string summarizeBands(const results::ElectronicBands &bands) {
  const auto gap_res = calculators::electronic::BandGapCalculator::calculate(bands);
  if (!gap_res.has_value()) {
    return "Unavailable";
  }
  if (gap_res->is_metal) {
    return "Metallic";
  }
  return formatDouble(gap_res->band_gap_ev, 3) + " eV (" +
         (gap_res->is_direct ? "direct)" : "indirect)");
}

[[nodiscard]] std::string summarizePhonons(const results::PhononData &phonons) {
  const size_t nmodes =
      phonons.modes_by_qpoint.empty() ? 0U : phonons.modes_by_qpoint.front().size();
  const auto thermo = calculators::phonon::PhononThermodynamics::calculate(phonons, {300.0});
  if (!thermo.has_value() || thermo->points.empty()) {
    return std::to_string(nmodes) + " modes";
  }
  const auto &pt300 = thermo->points.front();
  return std::to_string(nmodes) + " modes, Cv(300K)=" +
         formatDouble(pt300.heat_capacity_j_per_mol_k, 1) + " J/mol·K";
}

[[nodiscard]] std::string summarizeThermo(const std::vector<results::ThermoSeries> &runs) {
  if (runs.empty()) {
    return "—";
  }
  const auto &first_run = runs.front();
  std::string out = std::to_string(runs.size()) + " run(s), " +
                    std::to_string(first_run.rowCount()) + " rows";
  const auto stats = analysis::thermo::ThermoAnalyzer::analyzeSeries(first_run, true);
  if (stats.has_value() && !stats->empty()) {
    out += ", eq@" + std::to_string(stats->front().equilibration_index);
  }
  return out;
}

[[nodiscard]] decks::CastepPreset mapCastepPreset(int preset_index) noexcept {
  switch (preset_index) {
  case 1:
    return decks::CastepPreset::GeometryOptimization;
  case 2:
    return decks::CastepPreset::BandStructure;
  case 3:
    return decks::CastepPreset::Dos;
  case 4:
    return decks::CastepPreset::Phonon;
  case 5:
    return decks::CastepPreset::AIMD;
  default:
    return decks::CastepPreset::SinglePoint;
  }
}

[[nodiscard]] decks::LammpsPreset mapLammpsPreset(int preset_index) noexcept {
  switch (preset_index) {
  case 1:
    return decks::LammpsPreset::NVT;
  case 2:
    return decks::LammpsPreset::NPT;
  case 3:
    return decks::LammpsPreset::MeltQuench;
  default:
    return decks::LammpsPreset::Minimize;
  }
}

} // namespace

HubProjectSummary
HubCalculationService::summarizeResult(const results::CalculationResult &result) {
  HubProjectSummary summary;
  summary.has_result = true;
  summary.origin_label = originToString(result.origin);
  summary.source_path = result.source_path;
  summary.converged_label = result.converged ? "Converged" : "Not Converged";

  if (result.total_energy_ev.has_value()) {
    summary.total_energy_ev = formatDouble(result.total_energy_ev.value(), 4) + " eV";
  }
  if (result.fermi_energy_ev.has_value()) {
    summary.fermi_energy_ev = formatDouble(result.fermi_energy_ev.value(), 3) + " eV";
  }
  if (result.bands.has_value()) {
    summary.band_gap_summary = summarizeBands(result.bands.value());
  }
  if (result.phonons.has_value()) {
    summary.phonon_summary = summarizePhonons(result.phonons.value());
  }
  if (!result.thermo_runs.empty()) {
    summary.thermo_summary = summarizeThermo(result.thermo_runs);
  }

  summary.status_message = "Loaded " + summary.origin_label + " calculation.";
  return summary;
}

std::expected<HubProjectSummary, std::string>
HubCalculationService::loadAndSummarize(const std::filesystem::path &path) {
  if (path.empty()) {
    return std::unexpected("HubCalculationService: path is empty.");
  }

  const auto &factory = results::parsers::ResultParserFactory::instance();
  auto parsed = std::filesystem::is_directory(path) ? factory.parseDirectory(path)
                                                    : factory.parseFile(path);
  if (!parsed.has_value()) {
    return std::unexpected(parsed.error());
  }
  return summarizeResult(parsed.value());
}

std::expected<std::string, std::string>
HubCalculationService::summarizeSymmetry(const core::Cell &cell) {
  const auto sym = core::symmetry::SymmetryService::analyze(cell);
  if (!sym.has_value()) {
    return std::unexpected(sym.error());
  }
  return sym->international_symbol + " (#" + std::to_string(sym->spacegroup_number) + "), " +
         crystalSystemToString(sym->crystal_system);
}

std::expected<std::string, std::string>
HubCalculationService::generateDeck(const core::Cell &cell, const HubDeckRequest &request,
                                    const std::filesystem::path &output_dir) {
  if (cell.isEmpty()) {
    return std::unexpected("HubCalculationService: load a structure before generating a deck.");
  }
  if (output_dir.empty()) {
    return std::unexpected("HubCalculationService: output directory is empty.");
  }

  std::expected<decks::InputDeck, std::string> deck_res;
  if (request.code_index == 0) {
    decks::CastepDeckSpec spec;
    spec.seed_name = request.seed_name.empty() ? "run" : request.seed_name;
    spec.preset = mapCastepPreset(request.preset_index);
    spec.cutoff_energy_ev = request.cutoff_energy_ev;
    spec.kpoint_mp_spacing = request.kpoint_mp_spacing;
    spec.md_temperature_k = request.temperature_k;
    deck_res = decks::CastepDeckGenerator::generate(cell, spec);
  } else {
    decks::LammpsDeckSpec spec;
    spec.seed_name = request.seed_name.empty() ? "run" : request.seed_name;
    spec.preset = mapLammpsPreset(request.preset_index);
    spec.temperature_k = request.temperature_k;
    deck_res = decks::LammpsDeckGenerator::generate(cell, spec);
  }

  if (!deck_res.has_value()) {
    return std::unexpected(deck_res.error());
  }
  if (const auto write_res = deck_res->writeToDirectory(output_dir); !write_res.has_value()) {
    return std::unexpected(write_res.error());
  }
  return "Wrote " + std::to_string(deck_res->files.size()) + " file(s) to " + output_dir.string();
}

} // namespace correlation::app
