/**
 * @file ClosedLoopCommands.cpp
 * @brief Implementation of `converge`, `hull`, and `active-learn` CLI subcommands.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/ClosedLoopCommands.hpp"
#include "utils/NumberParse.hpp"
#include "utils/TextParse.hpp"

#include "analysis/thermo/ConvexHullAnalyzer.hpp"
#include "decks/ConvergenceWorkflow.hpp"
#include "decks/HpcJobBatcher.hpp"
#include "readers/FileReader.hpp"
#include "simulation/ActiveLearningSelector.hpp"

#include <cctype>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <vector>

namespace correlation::cli {

namespace {

[[nodiscard]] std::map<std::string, double> parseFormula(const std::string &formula) {
  std::map<std::string, double> comp;
  std::size_t idx = 0U;
  while (idx < formula.size()) {
    if (std::isupper(static_cast<unsigned char>(formula[idx])) == 0) {
      ++idx;
      continue;
    }
    std::string sym(1U, formula[idx]);
    ++idx;
    while (idx < formula.size() && std::islower(static_cast<unsigned char>(formula[idx])) != 0) {
      sym.push_back(formula[idx]);
      ++idx;
    }
    std::string num;
    while (idx < formula.size() &&
           (std::isdigit(static_cast<unsigned char>(formula[idx])) != 0 || formula[idx] == '.')) {
      num.push_back(formula[idx]);
      ++idx;
    }
    const double count =
        num.empty() ? 1.0 : correlation::utils::parseDouble(num).value_or(0.0);
    comp[sym] += count;
  }
  return comp;
}

[[nodiscard]] std::expected<std::vector<analysis::thermo::PhaseEntry>, std::string>
loadHullCsv(const std::string &path) {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("Failed to open CSV file: " + path);
  }
  std::vector<analysis::thermo::PhaseEntry> entries;
  std::string line;
  while (std::getline(input, line)) {
    if (!line.empty() && line.back() == '\r') {
      line.pop_back();
    }
    if (line.empty() || line.starts_with('#')) {
      continue;
    }
    std::istringstream iss(line);
    std::string name;
    std::string formula;
    std::string energy_str;
    if (!std::getline(iss, name, ',') || !std::getline(iss, formula, ',') ||
        !std::getline(iss, energy_str)) {
      continue;
    }
    if (name == "name" || energy_str == "total_energy_ev") {
      continue;
    }
    const auto energy =
        correlation::utils::parseDouble(correlation::utils::trimView(energy_str));
    if (!energy) {
      continue;
    }
    entries.push_back(analysis::thermo::PhaseEntry{
        .name = name,
        .composition = parseFormula(formula),
        .total_energy_ev = *energy,
    });
  }
  return entries;
}

} // namespace

int executeConverge(const ConvergeCommandOptions &opts) {
  if (opts.kind != "encut" && opts.kind != "kspacing") {
    std::cerr << "Error: invalid --kind '" << opts.kind << "' (expected 'encut' or 'kspacing').\n";
    return 1;
  }
  const auto kind = (opts.kind == "kspacing") ? decks::ConvergenceSweepKind::KpointSpacing
                                              : decks::ConvergenceSweepKind::CutoffEnergy;
  const auto res = decks::ConvergenceWorkflow::analyzeDirectory(opts.root_dir, kind,
                                                                opts.tolerance_mev, opts.seed);
  if (!res.has_value()) {
    std::cerr << "Error: " << res.error() << "\n";
    return 1;
  }
  std::cout << std::fixed << std::setprecision(4);
  std::cout << "Param\tE/atom (eV)\tdE (meV/atom)\tMaxF (eV/A)\tDir\n";
  for (const auto &point : res->points) {
    std::cout << point.parameter_value << "\t" << point.energy_per_atom_ev << "\t"
              << point.delta_energy_mev_per_atom << "\t" << point.max_force_ev_a << "\t"
              << point.source_dir << "\n";
  }
  if (res->converged_value.has_value()) {
    std::cout << "Converged at: " << res->converged_value.value() << " (tol=" << opts.tolerance_mev
              << " meV/atom, ref=" << res->reference_value << ")\n";
  } else {
    std::cout << "Not converged within " << opts.tolerance_mev << " meV/atom.\n";
  }
  return 0;
}

int executeHull(const HullCommandOptions &opts) {
  const auto entries_res = loadHullCsv(opts.csv_file);
  if (!entries_res.has_value()) {
    std::cerr << "Error: " << entries_res.error() << "\n";
    return 1;
  }
  const auto res =
      analysis::thermo::ConvexHullAnalyzer::analyze(entries_res.value(), opts.stability_tol_ev);
  if (!res.has_value()) {
    std::cerr << "Error: " << res.error() << "\n";
    return 1;
  }
  std::cout << std::fixed << std::setprecision(5);
  std::cout << "Phase\tE_form (eV/at)\tE_hull (eV/at)\tStable\n";
  for (const auto &entry : res->entries) {
    std::cout << entry.name << "\t" << entry.formation_energy_ev_per_atom << "\t"
              << entry.energy_above_hull_ev_per_atom << "\t" << (entry.is_stable ? "yes" : "no")
              << "\n";
  }
  return 0;
}

int executeActiveLearn(const ActiveLearnCommandOptions &opts) {
  if (opts.deck_code != "vasp" && opts.deck_code != "castep") {
    std::cerr << "Error: invalid --code '" << opts.deck_code
              << "' (expected 'vasp' or 'castep').\n";
    return 1;
  }
  if (opts.scheduler != "slurm" && opts.scheduler != "pbs" && opts.scheduler != "none") {
    std::cerr << "Error: invalid --scheduler '" << opts.scheduler
              << "' (expected 'slurm', 'pbs', or 'none').\n";
    return 1;
  }
  try {
    const core::Trajectory traj =
        readers::readTrajectory(opts.trajectory_file, readers::FileType::Unknown, nullptr);
    simulation::ActiveLearningOptions al_opts{};
    al_opts.strategy = simulation::SelectionStrategy::StructuralDiversityFPS;
    al_opts.num_select = opts.num_select;
    al_opts.deck_code = (opts.deck_code == "castep") ? simulation::ActiveLearningDeckCode::CASTEP
                                                     : simulation::ActiveLearningDeckCode::VASP;

    const auto sel = simulation::ActiveLearningSelector::select(traj, nullptr, al_opts);
    if (!sel.has_value()) {
      std::cerr << "Error: " << sel.error() << "\n";
      return 1;
    }
    const auto dirs = simulation::ActiveLearningSelector::exportDecks(traj, sel->selected,
                                                                      opts.output_dir, al_opts);
    if (!dirs.has_value()) {
      std::cerr << "Error: " << dirs.error() << "\n";
      return 1;
    }
    if (opts.scheduler != "none") {
      decks::HpcJobSpec job{};
      job.scheduler =
          (opts.scheduler == "pbs") ? decks::HpcScheduler::PBS : decks::HpcScheduler::Slurm;
      job.job_name = "al_batch";
      job.run_command =
          (opts.deck_code == "castep") ? "mpirun castep.mpi structure" : "srun vasp_std";
      if (const auto batch =
              decks::HpcJobBatcher::writeBatchScript(opts.output_dir, dirs.value(), job);
          !batch.has_value()) {
        std::cerr << "Warning: " << batch.error() << "\n";
      }
    }
    std::cout << "Exported " << dirs->size() << " active-learning deck(s) to " << opts.output_dir
              << "\n";
    return 0;
  } catch (const std::exception &ex) {
    std::cerr << "Error: " << ex.what() << "\n";
    return 1;
  }
}

} // namespace correlation::cli
