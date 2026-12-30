/**
 * @file EosCommand.cpp
 * @brief Implementation of the `correlation-cli eos` subcommand.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/EosCommand.hpp"

#include "analysis/thermo/EosWorkflow.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <iomanip>
#include <iostream>

namespace correlation::cli {

namespace {

[[nodiscard]] analysis::thermo::EosModel parseModel(std::string name) {
  std::ranges::transform(name, name.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  if (name == "vinet") {
    return analysis::thermo::EosModel::Vinet;
  }
  if (name == "murnaghan") {
    return analysis::thermo::EosModel::Murnaghan;
  }
  return analysis::thermo::EosModel::BirchMurnaghan3;
}

} // namespace

int executeEos(const EosCommandOptions &opts) {
  const auto model = parseModel(opts.model);
  const auto res = analysis::thermo::EosWorkflow::fitDirectory(opts.root_dir, model, opts.seed);
  if (!res) {
    std::cerr << "Error: " << res.error() << '\n';
    return 1;
  }

  const auto &fit = res->fit;
  std::cout << std::fixed << std::setprecision(6) << "EOS Fit (" << opts.model << ", "
            << res->points.size() << " points)\n"
            << "  E0       = " << fit.e0_ev << " +/- " << fit.e0_stderr_ev << " eV\n"
            << "  V0       = " << fit.v0_a3 << " +/- " << fit.v0_stderr_a3 << " A^3\n"
            << "  B0       = " << fit.b0_gpa << " +/- " << fit.b0_stderr_gpa << " GPa\n"
            << "  B0'      = " << fit.b0_prime << " +/- " << fit.b0p_stderr << '\n'
            << "  RMS      = " << fit.residual_rms_ev << " eV\n";
  if (fit.ill_conditioned) {
    std::cerr << "Warning: EOS fit appears ill-conditioned; verify strain range.\n";
  }

  if (!opts.output_csv.empty()) {
    std::ofstream ofs(opts.output_csv);
    if (!ofs.is_open()) {
      std::cerr << "Error: cannot open CSV output: " << opts.output_csv << '\n';
      return 1;
    }
    ofs << "directory,volume_a3,energy_ev,fitted_ev,residual_ev\n";
    ofs << std::setprecision(10);
    for (size_t idx = 0U; idx < res->points.size(); ++idx) {
      const double vol = res->points[idx].volume_a3;
      const double energy = res->points[idx].energy_ev;
      const double fitted = fit.evaluate(vol);
      ofs << res->source_directories[idx] << ',' << vol << ',' << energy << ',' << fitted << ','
          << (energy - fitted) << '\n';
    }
  }
  return 0;
}

} // namespace correlation::cli
