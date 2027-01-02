/**
 * @file HubCalculationService.cpp
 * @brief Implementation of HubCalculationService for the Calculation Hub GUI panel.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/HubCalculationService.hpp"
#include "decks/DftDeckDispatcher.hpp"
#include "decks/DftPreflightValidator.hpp"
#include "decks/DftTaskSpec.hpp"
#include "analysis/thermo/EosWorkflow.hpp"
#include "analysis/thermo/ThermoAnalyzer.hpp"
#include "calculators/electronic/BandGapCalculator.hpp"
#include "calculators/phonon/InfraredRamanCalculator.hpp"
#include "calculators/phonon/PhononThermodynamics.hpp"
#include "calculators/volumetric/WorkFunctionCalculator.hpp"
#include "core/symmetry/SymmetryService.hpp"
#include "decks/InputDeckGenerators.hpp"
#include "physics/PhysicalData.hpp"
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
  case results::CodeOrigin::DMol3:
    return "DMol3";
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
  return std::to_string(nmodes) +
         " modes, Cv(300K)=" + formatDouble(pt300.heat_capacity_j_per_mol_k, 1) + " J/mol·K";
}

[[nodiscard]] std::vector<double>
resolveAtomicMasses(const std::optional<core::Trajectory> &trajectory, std::size_t count) {
  std::vector<double> masses(count, 1.0);
  if (!trajectory.has_value() || trajectory->getFrameCount() == 0U) {
    return masses;
  }
  const auto &atoms = trajectory->getFrames().front().atoms();
  if (atoms.size() != count) {
    return masses;
  }
  for (std::size_t idx = 0U; idx < count; ++idx) {
    if (const auto mass_opt = physics::findAtomicMass(atoms[idx].element().symbol);
        mass_opt.has_value() && static_cast<double>(*mass_opt) > 0.0) {
      masses[idx] = static_cast<double>(*mass_opt);
    }
  }
  return masses;
}

[[nodiscard]] std::string summarizeDielectric(const results::DielectricData &diel,
                                              const std::optional<results::PhononData> &phonons,
                                              const std::optional<core::Trajectory> &trajectory) {
  std::string out;
  if (diel.epsilon_electronic.has_value()) {
    const auto &eps = *diel.epsilon_electronic;
    const double avg = (eps[0][0] + eps[1][1] + eps[2][2]) / 3.0;
    out = "eps_inf=" + formatDouble(avg, 2);
  }
  if (diel.born_charges.empty()) {
    return out;
  }
  if (!out.empty()) {
    out += ", ";
  }
  out += std::to_string(diel.born_charges.size()) +
         " Z* (ASR=" + formatDouble(diel.bornAcousticSumRuleResidual(), 3) + ")";
  if (!phonons.has_value()) {
    return out;
  }
  const auto masses = resolveAtomicMasses(trajectory, diel.born_charges.size());
  const auto ir_res =
      calculators::phonon::InfraredRamanCalculator::calculate(*phonons, diel, masses);
  if (!ir_res.has_value()) {
    return out;
  }
  size_t ir_active = 0U;
  for (const double intensity : ir_res->ir_intensities) {
    if (intensity > 1e-3) {
      ++ir_active;
    }
  }
  out += ", " + std::to_string(ir_active) + " IR-active";
  return out;
}

[[nodiscard]] std::string summarizeThermo(const std::vector<results::ThermoSeries> &runs) {
  if (runs.empty()) {
    return "—";
  }
  const auto &first_run = runs.front();
  std::string out =
      std::to_string(runs.size()) + " run(s), " + std::to_string(first_run.rowCount()) + " rows";
  const auto stats = analysis::thermo::ThermoAnalyzer::analyzeSeries(first_run, true);
  if (stats.has_value() && !stats->empty()) {
    out += ", eq@" + std::to_string(stats->front().equilibration_index);
  }
  return out;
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

[[nodiscard]] decks::DftTaskSpec toDftTaskSpec(const HubDeckRequest &request) {
  decks::DftTaskSpec spec{};
  if (request.code_index == 0) {
    spec.code = decks::DftCode::CASTEP;
  } else if (request.code_index == 2) {
    spec.code = decks::DftCode::VASP;
  } else if (request.code_index == 3) {
    spec.code = decks::DftCode::QuantumEspresso;
  } else {
    spec.code = decks::DftCode::DMol3;
  }
  switch (request.preset_index) {
  case 1:
    spec.task = decks::DftTaskType::Relax;
    break;
  case 2:
    spec.task = decks::DftTaskType::BandStructure;
    break;
  case 3:
    spec.task = decks::DftTaskType::Dos;
    break;
  case 4:
    spec.task = decks::DftTaskType::Phonon;
    break;
  case 5:
    spec.task = decks::DftTaskType::AIMD;
    break;
  default:
    spec.task = decks::DftTaskType::SinglePoint;
    break;
  }
  if (request.xc_index == 1) {
    spec.xc = decks::XcFunctional::PBEsol;
  } else if (request.xc_index == 2) {
    spec.xc = decks::XcFunctional::SCAN;
  } else if (request.xc_index == 3) {
    spec.xc = decks::XcFunctional::HSE06;
  }
  if (request.disp_index == 1) {
    spec.dispersion = decks::DispersionCorrection::D3BJ;
  } else if (request.disp_index == 2) {
    spec.dispersion = decks::DispersionCorrection::TS;
  }
  spec.spin = request.spin_polarized ? decks::SpinMode::Collinear : decks::SpinMode::NonPolarized;
  spec.seed_name = request.seed_name.empty() ? "run" : request.seed_name;
  spec.cutoff_energy_ev = request.cutoff_energy_ev;
  spec.kpoint_spacing_inv_a = request.kpoint_mp_spacing;
  spec.md_temperature_k = request.temperature_k;
  if (!request.dmol_basis.empty()) {
    spec.dmol.basis_set = request.dmol_basis;
  }
  return spec;
}

[[nodiscard]] std::expected<decks::InputDeck, std::string>
buildRequestedDeck(const core::Cell &cell, const HubDeckRequest &request) {
  if (request.code_index == 1) {
    decks::LammpsDeckSpec spec;
    spec.seed_name = request.seed_name.empty() ? "run" : request.seed_name;
    spec.preset = mapLammpsPreset(request.preset_index);
    spec.temperature_k = request.temperature_k;
    return decks::LammpsDeckGenerator::generate(cell, spec);
  }
  return decks::DftDeckDispatcher::generate(cell, toDftTaskSpec(request));
}

} // namespace

HubProjectSummary HubCalculationService::summarizeResult(const results::CalculationResult &result) {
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
  if (result.dos.has_value()) {
    const auto &dos = *result.dos;
    summary.dos_summary = std::to_string(dos.energies_ev.size()) + " pts, " +
                          std::to_string(dos.num_spins) + " spin" +
                          (dos.num_ions > 0 ? ", " + std::to_string(dos.num_ions) + " ions" : "");
  }
  if (result.projections.has_value()) {
    const auto &proj = *result.projections;
    const double kilobytes = static_cast<double>(proj.memoryBytes()) / 1024.0;
    summary.fat_bands_summary =
        std::to_string(proj.num_kpoints) + "k x " + std::to_string(proj.num_bands) + "b x " +
        std::to_string(proj.num_ions) + "i (" + formatDouble(kilobytes, 1) + " KB)";
  }
  if (result.phonons.has_value()) {
    summary.phonon_summary = summarizePhonons(result.phonons.value());
  }
  if (result.dielectric.has_value()) {
    if (std::string d_str =
            summarizeDielectric(*result.dielectric, result.phonons, result.trajectory);
        !d_str.empty()) {
      summary.dielectric_summary = std::move(d_str);
    }
  }
  if (result.nmr.has_value() && !result.nmr->atoms.empty()) {
    summary.nmr_summary =
        std::to_string(result.nmr->atoms.size()) + " sites (" + result.nmr->shielding_units + ")";
  }
  if (!result.thermo_runs.empty()) {
    summary.thermo_summary = summarizeThermo(result.thermo_runs);
  }

  summary.status_message = "Loaded " + summary.origin_label + " calculation.";
  return summary;
}

std::expected<HubProjectSummary, std::string>
HubCalculationService::loadAndSummarize(const std::filesystem::path &path) {
  const auto full = loadFullResult(path);
  if (!full.has_value()) {
    return std::unexpected(full.error());
  }
  return full->summary;
}

std::expected<HubLoadedResult, std::string>
HubCalculationService::loadFullResult(const std::filesystem::path &path) {
  if (path.empty()) {
    return std::unexpected("HubCalculationService: path is empty.");
  }

  const auto &factory = results::parsers::ResultParserFactory::instance();
  auto parsed =
      std::filesystem::is_directory(path) ? factory.parseDirectory(path) : factory.parseFile(path);
  if (!parsed.has_value()) {
    return std::unexpected(parsed.error());
  }
  auto res_ptr = std::make_shared<results::CalculationResult>(std::move(parsed.value()));
  HubLoadedResult loaded{};
  loaded.summary = summarizeResult(*res_ptr);
  loaded.result = std::move(res_ptr);
  return loaded;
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

std::expected<HubDeckPreview, std::string>
HubCalculationService::previewDeck(const core::Cell &cell, const HubDeckRequest &request) {
  if (cell.isEmpty()) {
    return std::unexpected("Load a structure first to validate and preview a deck.");
  }
  HubDeckPreview preview{};
  if (request.code_index != 1) {
    const auto spec = toDftTaskSpec(request);
    const auto report = decks::DftPreflightValidator::validate(cell, spec);
    if (report.hasErrors()) {
      preview.has_error = true;
      preview.preflight_summary = "Error: " + report.diagnostics.front().message;
      return preview;
    }
    preview.preflight_summary = report.hasWarnings()
                                    ? ("OK with warning: " + report.diagnostics.front().message)
                                    : "OK (0 errors, 0 warnings)";
  } else {
    preview.preflight_summary = "LAMMPS deck ready";
  }

  const auto deck_res = buildRequestedDeck(cell, request);
  if (!deck_res.has_value()) {
    return std::unexpected(deck_res.error());
  }
  preview.files = deck_res->files;
  if (!deck_res->files.empty()) {
    const auto &[fname, body] = *deck_res->files.begin();
    std::istringstream stream(body);
    std::ostringstream snippet;
    snippet << "# " << fname << " (" << deck_res->files.size() << " files)\n";
    std::string line;
    for (int count = 0; count < 16 && std::getline(stream, line); ++count) {
      snippet << line << '\n';
    }
    preview.preview_text = snippet.str();
  }
  return preview;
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

  const auto deck_res = buildRequestedDeck(cell, request);
  if (!deck_res.has_value()) {
    return std::unexpected(deck_res.error());
  }
  if (const auto write_res = deck_res->writeToDirectory(output_dir); !write_res.has_value()) {
    return std::unexpected(write_res.error());
  }
  return "Wrote " + std::to_string(deck_res->files.size()) + " file(s) to " + output_dir.string();
}

std::expected<std::string, std::string>
HubCalculationService::fitEosDirectory(const std::filesystem::path &root_dir, int model_index) {
  auto model = analysis::thermo::EosModel::BirchMurnaghan3;
  if (model_index == 1) {
    model = analysis::thermo::EosModel::Vinet;
  } else if (model_index == 2) {
    model = analysis::thermo::EosModel::Murnaghan;
  }
  const auto res = analysis::thermo::EosWorkflow::fitDirectory(root_dir, model);
  if (!res) {
    return std::unexpected(res.error());
  }
  const auto &fit = res->fit;
  return "V0=" + formatDouble(fit.v0_a3, 2) + " A^3, B0=" + formatDouble(fit.b0_gpa, 1) +
         " GPa, B0'=" + formatDouble(fit.b0_prime, 2);
}

std::expected<std::string, std::string>
HubCalculationService::computeWorkFunction(const std::filesystem::path &potential_path,
                                           size_t axis) {
  const auto &factory = results::parsers::ResultParserFactory::instance();
  const auto parsed = factory.parseFile(potential_path);
  if (!parsed || parsed->grids.empty()) {
    return std::unexpected(parsed ? "No volumetric grid in file." : parsed.error());
  }
  double efermi = parsed->fermi_energy_ev.value_or(0.0);
  if (!parsed->fermi_energy_ev.has_value()) {
    const auto dir = potential_path.parent_path();
    for (const auto *companion : {"OUTCAR", "vasprun.xml", "DOSCAR"}) {
      const auto cand = dir / companion;
      if (std::filesystem::exists(cand)) {
        if (auto comp = factory.parseFile(cand); comp && comp->fermi_energy_ev.has_value()) {
          efermi = *comp->fermi_energy_ev;
          break;
        }
      }
    }
  }
  calculators::volumetric::WorkFunctionOptions opts{};
  opts.axis = axis;
  const auto wf_res = calculators::volumetric::WorkFunctionCalculator::calculate(
      parsed->grids.front(), efermi, opts);
  if (!wf_res) {
    return std::unexpected(wf_res.error());
  }
  return "Phi=" + formatDouble(wf_res->work_function_ev, 3) +
         " eV (V_vac=" + formatDouble(wf_res->vacuum_level_ev, 2) + " eV)";
}

} // namespace correlation::app
