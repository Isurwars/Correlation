/**
 * @file WorkFunctionCommand.cpp
 * @brief Implementation of the `correlation-cli workfunction` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/WorkFunctionCommand.hpp"

#include "calculators/volumetric/WorkFunctionCalculator.hpp"
#include "results/parsers/ResultParserFactory.hpp"
#include "utils/NumberParse.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace correlation::cli {

namespace {

[[nodiscard]] size_t parseAxis(std::string_view axis) noexcept {
  if (axis == "a" || axis == "A" || axis == "x" || axis == "X" || axis == "0") {
    return 0U;
  }
  if (axis == "b" || axis == "B" || axis == "y" || axis == "Y" || axis == "1") {
    return 1U;
  }
  return 2U;
}

[[nodiscard]] std::optional<double> resolveFermi(const WorkFunctionCommandOptions &opts,
                                                 const std::filesystem::path &pot_path) {
  if (opts.efermi != "auto") {
    return utils::parseDouble(opts.efermi);
  }
  const auto dir = pot_path.parent_path();
  const auto &factory = results::parsers::ResultParserFactory::instance();
  for (const auto *companion : {"OUTCAR", "vasprun.xml", "DOSCAR"}) {
    const auto cand = dir / companion;
    if (std::filesystem::exists(cand)) {
      if (auto parsed = factory.parseFile(cand); parsed && parsed->fermi_energy_ev.has_value()) {
        return parsed->fermi_energy_ev;
      }
    }
  }
  return std::nullopt;
}

} // namespace

int executeWorkFunction(const WorkFunctionCommandOptions &opts) {
  const std::filesystem::path path(opts.input_file);
  const auto parsed = results::parsers::ResultParserFactory::instance().parseFile(path);
  if (!parsed || parsed->grids.empty()) {
    std::cerr << "Error: " << (parsed ? "no volumetric grid in file" : parsed.error()) << '\n';
    return 1;
  }

  const auto efermi = resolveFermi(opts, path);
  if (!efermi.has_value()) {
    std::cerr << "Error: could not determine Fermi energy automatically; pass --efermi <eV>.\n";
    return 1;
  }

  calculators::volumetric::WorkFunctionOptions wf_opts{};
  wf_opts.axis = parseAxis(opts.axis);
  wf_opts.macro_window_a = opts.macro_window_a;

  const auto res = calculators::volumetric::WorkFunctionCalculator::calculate(parsed->grids.front(),
                                                                              *efermi, wf_opts);
  if (!res) {
    std::cerr << "Error: " << res.error() << '\n';
    return 1;
  }

  std::cout << std::fixed << std::setprecision(4) << "Work Function Analysis\n"
            << "  E_Fermi        = " << res->fermi_energy_ev << " eV\n"
            << "  V_vacuum       = " << res->vacuum_level_ev << " +/- " << res->vacuum_std_ev
            << " eV\n"
            << "  Work function  = " << res->work_function_ev << " eV\n"
            << "  Vacuum window  = [" << res->vacuum_window_start_a << ", "
            << res->vacuum_window_end_a << "] A\n";
  if (res->work_function_alt_ev.has_value()) {
    std::cout << "  Alt surface Phi= " << *res->work_function_alt_ev
              << " eV (dipole step = " << res->dipole_asymmetry_ev << " eV)\n";
  }

  if (!opts.output_csv.empty()) {
    std::ofstream ofs(opts.output_csv);
    if (!ofs.is_open()) {
      std::cerr << "Error: cannot open CSV output: " << opts.output_csv << '\n';
      return 1;
    }
    ofs << "position_a,planar_avg_ev,macro_avg_ev\n";
    ofs << std::setprecision(8);
    for (size_t i = 0U; i < res->planar.positions_a.size(); ++i) {
      ofs << res->planar.positions_a[i] << ',' << res->planar.planar_average[i] << ','
          << res->planar.macroscopic_average[i] << '\n';
    }
  }
  return 0;
}

} // namespace correlation::cli
