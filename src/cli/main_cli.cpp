/**
 * @file main_cli.cpp
 * @brief Headless CLI entry point for Correlation.
 *
 * Provides a command-line interface to the analysis engine without requiring
 * a GUI or display server. Uses AppBackend directly, bypassing Slint.
 *
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/core/AppOptions.hpp"
#include "app/services/AnalysisDispatcher.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "cli/CliParser.hpp"

#include "calculators/CalculatorFactory.hpp"
#include "calculators/CalculatorGroups.hpp"

#include <algorithm>
#include <iostream>
#include <set>
#include <sstream>
#include <string>

namespace {

[[nodiscard]] bool
isDefaultDisabledCalculator(const correlation::calculators::BaseCalculator *calc) noexcept {
  if (calc == nullptr) {
    return false;
  }
  const auto name = calc->getName();
  const auto short_name = calc->getShortName();

  // Enable only Radial (g(r)), Planar Angle Distribution (PAD), Structure Factor (S(Q)), and
  // XRD by default
  const bool is_default_enabled =
      (short_name == "RDF" || name == "Radial Distribution Function" || short_name == "PAD" ||
       name == "Plane Angle Distribution" || short_name == "SQ" ||
       name == "Static Structure Factor" || short_name == "XRD" || name == "X-Ray Diffraction" ||
       name == "X-Ray Diffraction Pattern");
  return !is_default_enabled;
}

auto trim(std::string str) -> std::string {
  str.erase(0, str.find_first_not_of(" \t"));
  str.erase(str.find_last_not_of(" \t") + 1);
  return str;
}

auto toLower(std::string str) -> std::string {
  std::ranges::transform(str, str.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return str;
}

void populateActiveCalculators(const correlation::cli::CliOptions &cli,
                               correlation::app::ProgramOptions &opts) {
  const auto &factory_calcs =
      correlation::calculators::CalculatorFactory::instance().getCalculators();

  std::set<std::string> disabled_groups;
  if (!cli.disable_groups.empty()) {
    std::istringstream str_stream(cli.disable_groups);
    std::string group_name;
    while (std::getline(str_stream, group_name, ',')) {
      group_name = toLower(trim(group_name));
      if (!group_name.empty()) {
        disabled_groups.insert(group_name);
      }
    }
  }

  for (const auto &calc : factory_calcs) {
    const std::string_view calc_group = calc->getGroup();
    const bool is_disabled =
        std::ranges::any_of(disabled_groups, [calc_group](const std::string &token) {
          return correlation::calculators::groups::matchesGroupToken(calc_group, token);
        });
    bool const active =
        (!is_disabled) && (!isDefaultDisabledCalculator(calc.get())) && calc->isConfigured();
    opts.active_calculators[std::string(calc->getName())] = active;
    opts.active_calculators[std::string(calc->getShortName())] = active;
  }
}

[[nodiscard]] std::optional<int> dispatchSubcommand(const correlation::cli::CliOptions &cli) {
  if (cli.is_convert_command) {
    return correlation::cli::executeConvert(cli.convert_options);
  }
  if (cli.is_symmetry_command) {
    return correlation::cli::executeSymmetry(cli.symmetry_options);
  }
  if (cli.is_eos_command) {
    return correlation::cli::executeEos(cli.eos_options);
  }
  if (cli.is_workfunction_command) {
    return correlation::cli::executeWorkFunction(cli.workfunction_options);
  }
  if (cli.is_converge_command) {
    return correlation::cli::executeConverge(cli.converge_options);
  }
  if (cli.is_hull_command) {
    return correlation::cli::executeHull(cli.hull_options);
  }
  if (cli.is_active_learn_command) {
    return correlation::cli::executeActiveLearn(cli.active_learn_options);
  }
  if (cli.is_build_command) {
    return correlation::cli::executeBuild(cli.build_options);
  }
  if (cli.is_deck_command) {
    return correlation::cli::executeDeck(cli.deck_options);
  }
  if (cli.is_volumetric_diff_command) {
    return correlation::cli::executeVolumetricDiff(cli.volumetric_diff_options);
  }
  if (cli.is_bader_command) {
    return correlation::cli::executeBader(cli.bader_options);
  }
  if (cli.is_pipeline_command) {
    return correlation::cli::executePipeline(cli.pipeline_options);
  }
  return std::nullopt;
}

} // namespace

int main(int argc, char *argv[]) {
  correlation::cli::CliOptions cli;
  if (!correlation::cli::parseArgs(argc, argv, cli)) {
    return 1;
  }

  if (cli.show_help) {
    return 0;
  }

  if (cli.show_version) {
    std::cout << "Correlation version " << CORRELATION_VERSION_STRING << "\n";
    return 0;
  }

  if (const auto sub_rc = dispatchSubcommand(cli); sub_rc.has_value()) {
    return *sub_rc;
  }

  // Map CLI options to ProgramOptions
  correlation::app::ProgramOptions opts;
  opts.input_file = cli.input_file;
  opts.output_file_base = cli.output_base;
  opts.r_max = cli.r_max;
  opts.r_bin_width = cli.r_bin_width;
  opts.q_max = cli.q_max;
  opts.q_bin_width = cli.q_bin_width;
  opts.angle_bin_width = cli.angle_bin_width;
  opts.dihedral_bin_width = cli.dihedral_bin_width;
  opts.min_frame = cli.min_frame;
  opts.max_frame = cli.max_frame;
  opts.smoothing = cli.smoothing;
  opts.use_csv = cli.csv;
  opts.use_hdf5 = cli.hdf5;
  opts.use_parquet = cli.parquet;
  opts.use_zip = cli.zip;
  opts.time_step = cli.time_step;
  opts.r_int_max = cli.r_int_max;
  opts.sq_exact_direct = cli.sq_exact_direct;
  opts.max_ring_size = cli.max_ring_size;
  opts.smoothing_sigma = cli.smoothing_sigma;
  opts.lef_cutoff = cli.lef_cutoff;
  opts.lef_sigma = cli.lef_sigma;
  opts.hyper_samples = cli.hyper_samples;
  opts.vacf_max_lag = cli.vacf_max_lag;
  opts.vdos_window = cli.vdos_window;
  opts.vdos_zero_pad = static_cast<size_t>(cli.vdos_zero_pad);
  opts.smoothing_kernel = cli.smoothing_kernel;
  opts.material_type = cli.material_type;
  opts.xrd_params.bin_width =
      correlation::app::AppDefaults::forMaterialType(cli.material_type).xrd_bin_width;
  opts.mlip_backend = cli.mlip_backend;
  opts.mlip_model_path = cli.mlip_model_path;
  opts.mlip_device = cli.mlip_device;
  opts.mlip_cutoff = cli.mlip_cutoff;
  opts.ldos_broadening_kernel = cli.ldos_broadening_kernel;
  opts.ldos_broadening_sigma = cli.ldos_broadening_sigma;
  opts.ldos_electronic_temp_k = cli.ldos_electronic_temp_k;
  opts.eliashberg_mu_star = cli.eliashberg_mu_star;
  opts.eliashberg_coupling_mode = cli.eliashberg_coupling_mode;
  opts.eliashberg_disp_step = cli.eliashberg_disp_step;
  opts.phonon_disp_step = cli.phonon_disp_step;
  opts.phonon_supercell = cli.phonon_supercell;
  opts.phonon_q_mesh = cli.phonon_q_mesh;
  opts.phonon_dos_sigma_mev = cli.phonon_dos_sigma_mev;

  // Initialize active calculators
  populateActiveCalculators(cli, opts);

  // Create decoupled services
  correlation::app::TrajectoryLoader loader;
  correlation::app::AnalysisDispatcher dispatcher;

  // Set up progress callback
  if (!cli.quiet) {
    dispatcher.setProgressCallback([](float progress, const std::string &msg) {
      std::cerr << "\r[" << static_cast<int>(progress * 100) << "%] " << msg << std::flush;
    });
  }

  // Load file
  try {
    if (!cli.quiet) {
      std::cerr << "Loading: " << cli.input_file << "\n";
    }
    auto load_res = loader.loadFile(cli.input_file);
    if (!load_res) {
      std::cerr << "Error loading file: " << load_res.error() << "\n";
      return 1;
    }

    if (!cli.quiet) {
      std::cerr << load_res.value() << "\n";
      std::cerr << "Frames: " << loader.getFrameCount() << "  Atoms: " << loader.getTotalAtomCount()
                << "\n";
    }

    if (!cli.has_r_max && loader.cell() != nullptr) {
      const auto [clamped_r_max, clamped_r_int_max] =
          correlation::app::AppDefaults::clampRadialCutoffs(
              opts.r_max, opts.r_int_max, opts.material_type, loader.cell()->perpendicularWidths());
      opts.r_max = clamped_r_max;
      if (!cli.has_r_int_max || opts.r_int_max > opts.r_max) {
        opts.r_int_max = clamped_r_int_max;
      }
    }
  } catch (const std::exception &e) {
    std::cerr << "Error loading file: " << e.what() << "\n";
    return 1;
  }

  // Run analysis
  try {
    if (!cli.quiet) {
      std::cerr << "Running analysis...\n";
    }
    auto const run_res = dispatcher.runAnalysis(*loader.trajectoryMut(), opts);
    if (!run_res) {
      std::cerr << "\nAnalysis error: " << run_res.error() << "\n";
      return 1;
    }
    if (!cli.quiet) {
      std::cerr << "\nAnalysis complete.\n";
    }
  } catch (const std::exception &e) {
    std::cerr << "\nAnalysis exception: " << e.what() << "\n";
    return 1;
  }

  // Write output files
  try {
    auto const write_res = dispatcher.writeFiles(opts);
    if (!write_res) {
      std::cerr << "Write error: " << write_res.error() << "\n";
      return 1;
    }
    if (!cli.quiet) {
      std::cerr << "Results written to: " << cli.output_base << "\n";
    }
  } catch (const std::exception &e) {
    std::cerr << "Write exception: " << e.what() << "\n";
    return 1;
  }

  return 0;
}
