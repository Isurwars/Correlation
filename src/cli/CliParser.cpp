/**
 * @file CliParser.cpp
 * @brief Implementation of the command-line argument parser.
 *
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "cli/CliParser.hpp"
#include "math/Constants.hpp"

#include <CLI/CLI.hpp>
#include <algorithm>
#include <filesystem>
#include <iostream>
#include <string>

namespace correlation::cli {

namespace {

void printGeneralOptions(const char *program) {
  std::cerr
      << "Correlation — Structural Analysis Tool (CLI Mode)\n"
      << "Usage: " << program << " <input_file> [options]\n"
      << "       " << program << " convert <input_file> <output_file> [options]\n"
      << "       " << program << " symmetry <input_file> [--symprec <f>] [--kpath] [--wyckoffs]\n"
      << "       " << program
      << " eos <root_dir> [--model bm3|vinet|murnaghan] [--seed <S>] [-o <csv>]\n"
      << "       " << program
      << " workfunction <potential_file> [--axis a|b|c] [--efermi auto|<eV>] [-o <csv>]\n"
      << "       " << program << " converge <root_dir> [--kind encut|kspacing] [--tol <meV>]\n"
      << "       " << program << " hull <phases.csv> [--tol <eV>]\n"
      << "       " << program
      << " active-learn <trajectory> [-o <dir>] [--count <K>] [--code vasp|castep]\n\n"
      << "General Options:\n"
      << "  -o, --output <path>       Output base path (default: input stem)\n"
      << "  -q, --quiet               Suppress progress output\n"
      << "  --material <str>          Material type: amorphous, liquid, crystalline (default: amorphous)\n"
      << "  -v, --version             Show version info\n"
      << "  -h, --help                Show this help message\n\n"
      << "Calculator Selection:\n"
      << "  -g, --disable-groups <list> Comma-separated groups to disable: distributions,\n"
      << "                            scattering, local-order, crystals, topology, dynamics,\n"
      << "                            electronic (legacy aliases supported; default: none)\n\n";
}

void printParameterOptions() {
  std::cerr
      << "Simulation / Frame Range:\n"
      << "  --min-frame <int>         Start frame, 1-based (default: 1)\n"
      << "  --max-frame <int>         End frame, -1=all (default: -1)\n"
      << "  --time-step <float>       Simulation time step in fs (default: 1.0)\n\n"
      << "Radial Parameters:\n"
      << "  --r-max <float>           Max radius RDF (default: 20.0)\n"
      << "  --r-bin <float>           RDF bin width (default: 0.02)\n"
      << "  --r-int-max <float>       Max radius g(r) integration (default: 10.0)\n\n"
      << "Scattering Parameters:\n"
      << "  --q-max <float>           Max q S(Q) (default: 20.0)\n"
      << "  --q-bin <float>           S(Q) bin width (default: 0.02)\n\n"
      << "Angular Parameters:\n"
      << "  --angle-bin <float>       Angular bin width (default: 1.0)\n"
      << "  --dihedral-bin <float>    Dihedral bin width (default: copy angle-bin)\n\n"
      << "Ring Parameters:\n"
      << "  --max-ring-size <int>     Max ring size topology (default: 12)\n\n"
      << "Post-Processing & Output Formats:\n"
      << "  --smoothing-sigma <float> Bandwidth kernel smoothing (default: 0.14)\n"
      << "  --smoothing-kernel <str>  Kernel type (gaussian, bump, triweight, \n"
      << "                            epanechnikov, cosine, biweight) (default: gaussian)\n"
      << "  --no-smoothing            Disable post-processing smoothing\n"
      << "  --csv                     Enable CSV output (default: on)\n"
      << "  --no-csv                  Disable CSV output\n"
      << "  --hdf5                    Enable HDF5 output\n"
      << "  --no-hdf5                 Disable HDF5 output (default: off)\n"
      << "  --parquet                 Enable Parquet output\n"
      << "  --no-parquet              Disable Parquet output\n\n"
      << "Local Entropy & Dynamics Parameters:\n"
      << "  --lef-cutoff <float>      Cutoff radius local entropy (default: 5.0)\n"
      << "  --lef-sigma <float>       Gaussian standard deviation local entropy (default: 0.2)\n"
      << "  --vacf-max-lag <int>      Max VACF lag frames, -1=auto N/2 (default: -1)\n"
      << "  --vdos-window <str>       VDOS window: hann, blackman, gaussian, none (default: hann)\n"
      << "  --vdos-zero-pad <int>     VDOS FFT zero-padding multiplier >= 1 (default: 4)\n"
      << "  --mlip-backend <str>      MLIP backend: auto, orbv3, mace, torchgnn (default: auto)\n"
      << "  --mlip-model <path>       Path to MLIP/LDOS model weights (default: auto)\n"
      << "  --mlip-device <str>       MLIP compute device: cpu, cuda, cuda:0 (default: cpu)\n"
      << "  --mlip-cutoff <float>     MLIP neighbor cutoff in A, 0=model default (default: 0.0)\n"
      << "  --ldos-kernel <str>       LDOS broadening: none, gaussian, lorentzian (default: none)\n"
      << "  --ldos-sigma <float>      Additional LDOS broadening width in eV (default: 0.0)\n"
      << "  --ldos-temp <float>       Electronic smearing temperature in K (default: 300.0)\n"
      << "  --eliashberg-mu-star <f>  Coulomb pseudopotential mu* in [0, 0.5) (default: 0.10)\n"
      << "  --eliashberg-mode <str>   Coupling mode: trajectory, finite-disp (default: trajectory)\n"
      << "  --eliashberg-disp-step <f> Finite-displacement amplitude in A (default: 0.02)\n";
}

} // namespace

void printUsage(const char *program) {
  printGeneralOptions(program);
  printParameterOptions();
}

namespace {

void applyMaterialDefaults(const CLI::App &app, CliOptions &opts) {
  if (opts.material_type == 2) { // Crystalline
    if (app.count("--r-bin") == 0U) {
      opts.r_bin_width = static_cast<real_t>(0.002);
    }
    if (app.count("--q-bin") == 0U) {
      opts.q_bin_width = static_cast<real_t>(0.002);
    }
    if (app.count("--angle-bin") == 0U) {
      opts.angle_bin_width = static_cast<real_t>(0.1);
    }
    if ((app.count("--dihedral-bin") == 0U) && (app.count("--angle-bin") == 0U)) {
      opts.dihedral_bin_width = static_cast<real_t>(0.1);
    }
    if (app.count("--smoothing-sigma") == 0U) {
      opts.smoothing_sigma = static_cast<real_t>(0.01);
    }
  } else if (opts.material_type == 1) { // Liquid
    if (app.count("--r-bin") == 0U) {
      opts.r_bin_width = static_cast<real_t>(0.05);
    }
    if (app.count("--q-bin") == 0U) {
      opts.q_bin_width = static_cast<real_t>(0.05);
    }
    if (app.count("--angle-bin") == 0U) {
      opts.angle_bin_width = static_cast<real_t>(0.5);
    }
    if ((app.count("--dihedral-bin") == 0U) && (app.count("--angle-bin") == 0U)) {
      opts.dihedral_bin_width = static_cast<real_t>(0.5);
    }
    if (app.count("--smoothing-sigma") == 0U) {
      opts.smoothing_sigma = static_cast<real_t>(0.20);
    }
  }
}

[[nodiscard]] bool validateRadialAndScatteringOptions(const CliOptions &opts) {
  if (opts.r_max <= 0.0) {
    std::cerr << "Error: --r-max must be strictly positive.\n";
    return false;
  }
  if (opts.r_max > correlation::math::MAX_CUTOFF_RADIUS) {
    std::cerr << "Error: --r-max (" << opts.r_max << " Å) exceeds safe maximum radius of "
              << correlation::math::MAX_CUTOFF_RADIUS << " Å.\n";
    return false;
  }
  if (opts.r_bin_width <= 0.0) {
    std::cerr << "Error: --r-bin must be strictly positive.\n";
    return false;
  }
  if (opts.r_bin_width >= opts.r_max) {
    std::cerr << "Error: --r-bin must be strictly less than --r-max.\n";
    return false;
  }
  if (opts.q_max <= 0.0) {
    std::cerr << "Error: --q-max must be strictly positive.\n";
    return false;
  }
  if (opts.q_bin_width <= 0.0) {
    std::cerr << "Error: --q-bin must be strictly positive.\n";
    return false;
  }
  if (opts.q_bin_width >= opts.q_max) {
    std::cerr << "Error: --q-bin must be strictly less than --q-max.\n";
    return false;
  }
  if (opts.r_int_max <= 0.0) {
    std::cerr << "Error: --r-int-max must be strictly positive.\n";
    return false;
  }
  return true;
}

[[nodiscard]] bool validateAngularAndRingOptions(const CliOptions &opts) {
  if (opts.angle_bin_width <= 0.0) {
    std::cerr << "Error: --angle-bin must be strictly positive.\n";
    return false;
  }
  if (opts.angle_bin_width > 180.0) {
    std::cerr << "Error: --angle-bin must be at most 180.0 degrees.\n";
    return false;
  }
  if (opts.dihedral_bin_width <= 0.0) {
    std::cerr << "Error: --dihedral-bin must be strictly positive.\n";
    return false;
  }
  if (opts.dihedral_bin_width > 360.0) {
    std::cerr << "Error: --dihedral-bin must be at most 360.0 degrees.\n";
    return false;
  }
  if (opts.max_ring_size < 3) {
    std::cerr << "Error: --max-ring-size must be at least 3.\n";
    return false;
  }
  return true;
}

[[nodiscard]] bool validateSimulationAndOutputOptions(const CliOptions &opts) {
  if (opts.time_step <= 0.0) {
    std::cerr << "Error: --time-step must be strictly positive.\n";
    return false;
  }
  if (opts.max_frame < -1) {
    std::cerr << "Error: --max-frame cannot be less than -1.\n";
    return false;
  }
  if (opts.max_frame >= 0 && opts.min_frame > opts.max_frame) {
    std::cerr << "Error: --min-frame cannot be greater than --max-frame.\n";
    return false;
  }
  if (opts.smoothing && opts.smoothing_sigma <= 0.0) {
    std::cerr << "Error: --smoothing-sigma must be strictly positive when smoothing is enabled.\n";
    return false;
  }
  if (opts.smoothing_sigma < 0.0) {
    std::cerr << "Error: --smoothing-sigma cannot be negative.\n";
    return false;
  }
  if (opts.lef_cutoff <= 0.0) {
    std::cerr << "Error: --lef-cutoff must be strictly positive.\n";
    return false;
  }
  if (opts.lef_sigma <= 0.0) {
    std::cerr << "Error: --lef-sigma must be strictly positive.\n";
    return false;
  }
  if (opts.hyper_samples <= 0) {
    std::cerr << "Error: --hyper-samples must be strictly positive.\n";
    return false;
  }
  if (opts.vacf_max_lag < -1 || opts.vacf_max_lag == 0) {
    std::cerr << "Error: --vacf-max-lag must be -1 (auto) or strictly positive.\n";
    return false;
  }
  if (opts.vdos_zero_pad < 1) {
    std::cerr << "Error: --vdos-zero-pad must be at least 1.\n";
    return false;
  }
  if (opts.ldos_broadening_sigma < 0.0) {
    std::cerr << "Error: --ldos-sigma cannot be negative.\n";
    return false;
  }
  if (opts.ldos_electronic_temp_k < 0.0) {
    std::cerr << "Error: --ldos-temp cannot be negative.\n";
    return false;
  }
  if (opts.eliashberg_mu_star < 0.0 || opts.eliashberg_mu_star >= 0.5) {
    std::cerr << "Error: --eliashberg-mu-star must lie in [0.0, 0.5).\n";
    return false;
  }
  if (opts.eliashberg_disp_step <= 0.0) {
    std::cerr << "Error: --eliashberg-disp-step must be strictly positive.\n";
    return false;
  }
  if (!opts.csv && !opts.hdf5 && !opts.parquet) {
    std::cerr
        << "Error: At least one output format (--csv, --hdf5, or --parquet) must be enabled.\n";
    return false;
  }
  return true;
}

bool validatePhononOptions(const CliOptions &opts) {
  if (opts.phonon_disp_step <= 0.0) {
    std::cerr << "Error: --phonon-disp-step must be strictly positive.\n";
    return false;
  }
  if (opts.phonon_dos_sigma_mev <= 0.0) {
    std::cerr << "Error: --phonon-dos-sigma must be strictly positive.\n";
    return false;
  }
  for (size_t i = 0; i < 3; ++i) {
    if (opts.phonon_supercell.at(i) < 1 || opts.phonon_q_mesh.at(i) < 1) {
      std::cerr << "Error: --phonon-supercell and --phonon-q-mesh entries must be >= 1.\n";
      return false;
    }
  }
  return true;
}

bool validateMlipOptions(const CliOptions &opts) {
  if (opts.mlip_cutoff < 0.0) {
    std::cerr << "Error: --mlip-cutoff cannot be negative (use 0 for model default).\n";
    return false;
  }
  if (opts.mlip_cutoff > correlation::math::MAX_CUTOFF_RADIUS) {
    std::cerr << "Error: --mlip-cutoff (" << opts.mlip_cutoff
              << " Å) exceeds safe maximum radius of " << correlation::math::MAX_CUTOFF_RADIUS
              << " Å.\n";
    return false;
  }
  return true;
}

bool validateOptions(const CliOptions &opts) {
  return validateRadialAndScatteringOptions(opts) && validateAngularAndRingOptions(opts) &&
         validateSimulationAndOutputOptions(opts) && validatePhononOptions(opts) &&
         validateMlipOptions(opts);
}

[[nodiscard]] correlation::math::KernelType parseSmoothingKernel(std::string kernel_str) {
  std::ranges::transform(kernel_str, kernel_str.begin(), [](unsigned char character) {
    return static_cast<char>(std::tolower(character));
  });
  static const std::map<std::string_view, correlation::math::KernelType> KERNEL_MAP = {
      {"gaussian", correlation::math::KernelType::Gaussian},
      {"gauss", correlation::math::KernelType::Gaussian},
      {"bump", correlation::math::KernelType::Bump},
      {"triweight", correlation::math::KernelType::Triweight},
      {"epanechnikov", correlation::math::KernelType::Epanechnikov},
      {"epan", correlation::math::KernelType::Epanechnikov},
      {"cosine", correlation::math::KernelType::Cosine},
      {"cos", correlation::math::KernelType::Cosine},
      {"biweight", correlation::math::KernelType::Biweight},
  };
  if (const auto iter = KERNEL_MAP.find(kernel_str); iter != KERNEL_MAP.end()) {
    return iter->second;
  }
  std::cerr << "Warning: Unknown kernel type '" << kernel_str << "', defaulting to gaussian\n";
  return correlation::math::KernelType::Gaussian;
}

[[nodiscard]] bool
markParsedSubcommand(std::span<const std::pair<const CLI::App *, bool *>> subcommands) noexcept {
  return std::ranges::any_of(subcommands, [](const auto &entry) {
    if (entry.first != nullptr && entry.first->parsed()) {
      *entry.second = true;
      return true;
    }
    return false;
  });
}
} // namespace

bool parseArgs(std::span<const char *const> argv, CliOptions &opts) {
  CLI::App app{"Correlation — Structural Analysis Tool (CLI Mode)"};

  // Disable Windows-style options (like /opt) so that absolute paths starting
  // with / (e.g. /data/experiment/sample.poscar) are not parsed as options on Windows.
  app.allow_windows_style_options(false);

  // Configure help and version flags in CLI11
  app.set_help_flag("-h,--help");
  app.set_version_flag("-v,--version");

  // Configure convert subcommand
  auto *convert_cmd =
      app.add_subcommand("convert", "Convert between atomic structure and cell formats");
  convert_cmd
      ->add_option("input_file", opts.convert_options.input_file, "Source structure file path")
      ->required();
  convert_cmd
      ->add_option("output_file", opts.convert_options.output_file,
                   "Destination structure file path")
      ->required();
  convert_cmd->add_option("--from", opts.convert_options.from_format,
                          "Source format override (e.g. car, poscar, cif, cell)");
  convert_cmd->add_option("--to", opts.convert_options.to_format,
                          "Destination format override (e.g. poscar, cell, cif, car)");
  convert_cmd->add_flag("--direct,!--cartesian", opts.convert_options.fractional,
                        "Use direct/fractional (default) or Cartesian coordinates");
  convert_cmd->add_flag("-q,--quiet", opts.convert_options.quiet,
                        "Suppress non-error console output");

  // Configure symmetry subcommand
  auto *symmetry_cmd =
      app.add_subcommand("symmetry", "Analyze crystal space-group symmetry and k-path");
  symmetry_cmd
      ->add_option("input_file", opts.symmetry_options.input_file, "Source structure file path")
      ->required();
  symmetry_cmd->add_option("--symprec", opts.symmetry_options.symprec,
                           "Cartesian symmetry tolerance in Angstroms (default: 1e-5)");
  symmetry_cmd->add_option("--angle-tol", opts.symmetry_options.angle_tolerance,
                           "Angle symmetry tolerance in degrees (default: spglib default)");
  symmetry_cmd->add_flag("--kpath", opts.symmetry_options.show_kpath,
                         "Print Setyawan-Curtarolo high-symmetry k-path");
  symmetry_cmd->add_option("--kpath-points", opts.symmetry_options.kpath_points,
                           "Sampling intervals per k-path segment (default: 20)");
  symmetry_cmd->add_flag("--wyckoffs", opts.symmetry_options.show_wyckoffs,
                         "Print Wyckoff letter and equivalent-atom index per atom");

  // Configure eos subcommand
  auto *eos_cmd = app.add_subcommand("eos", "Fit equation of state across strain subdirectories");
  eos_cmd->add_option("root_dir", opts.eos_options.root_dir, "Root directory of strain runs")
      ->required();
  eos_cmd->add_option("--model", opts.eos_options.model,
                      "EOS model: bm3 (default), vinet, murnaghan");
  eos_cmd->add_option("--seed", opts.eos_options.seed, "Optional file stem filter");
  eos_cmd->add_option("-o,--output", opts.eos_options.output_csv, "Optional CSV export path");

  // Configure workfunction subcommand
  auto *wf_cmd =
      app.add_subcommand("workfunction", "Compute slab work function from potential grid");
  wf_cmd
      ->add_option("input_file", opts.workfunction_options.input_file,
                   "Volumetric potential file (LOCPOT, .pot_fmt, .cube)")
      ->required();
  wf_cmd->add_option("--axis", opts.workfunction_options.axis,
                     "Slab normal axis: a, b, c (default: c)");
  wf_cmd->add_option("--efermi", opts.workfunction_options.efermi,
                     "Fermi energy in eV or 'auto' (default: auto)");
  wf_cmd->add_option("--macro-window", opts.workfunction_options.macro_window_a,
                     "Macroscopic smoothing window in Angstroms (default: 0)");
  wf_cmd->add_option("-o,--output", opts.workfunction_options.output_csv,
                     "Optional planar-average CSV export path");

  // Configure converge subcommand
  auto *converge_cmd =
      app.add_subcommand("converge", "Analyze ENCUT or k-spacing convergence sweep directory");
  converge_cmd->add_option("root_dir", opts.converge_options.root_dir, "Sweep root directory")
      ->required();
  converge_cmd->add_option("--kind", opts.converge_options.kind,
                           "Sweep kind: encut (default) or kspacing");
  converge_cmd->add_option("--tol", opts.converge_options.tolerance_mev,
                           "Convergence tolerance in meV/atom (default: 1.0)");
  converge_cmd->add_option("--seed", opts.converge_options.seed, "Optional file stem filter");

  // Configure hull subcommand
  auto *hull_cmd =
      app.add_subcommand("hull", "Compute thermodynamic convex hull stability from phases CSV");
  hull_cmd->add_option("csv_file", opts.hull_options.csv_file, "CSV (name,formula,total_energy_ev)")
      ->required();
  hull_cmd->add_option("--tol", opts.hull_options.stability_tol_ev,
                       "Stability tolerance in eV/atom (default: 1e-6)");

  // Configure active-learn subcommand
  auto *al_cmd = app.add_subcommand(
      "active-learn", "Select diverse trajectory frames and export VASP/CASTEP decks");
  al_cmd->add_option("trajectory_file", opts.active_learn_options.trajectory_file, "Trajectory")
      ->required();
  al_cmd->add_option("-o,--output", opts.active_learn_options.output_dir,
                     "Output directory for decks (default: al_decks)");
  al_cmd->add_option("--count", opts.active_learn_options.num_select,
                     "Number of frames to select (default: 5)");
  al_cmd->add_option("--code", opts.active_learn_options.deck_code,
                     "Target DFT code: vasp (default) or castep");
  al_cmd->add_option("--scheduler", opts.active_learn_options.scheduler,
                     "HPC batch script: slurm (default), pbs, or none");

  // Configure build subcommand
  auto *build_cmd = app.add_subcommand(
      "build", "Build supercells, slabs, point defects, amorphous boxes, or strained cells");
  build_cmd->add_option("input_file", opts.build_options.input_file,
                        "Source structure file (optional when --amorphous is set)");
  build_cmd->add_option("-o,--output", opts.build_options.output_file, "Destination structure file")
      ->required();
  build_cmd->add_option("--to", opts.build_options.to_format,
                        "Optional destination format override (poscar, cell, cif, extxyz)");
  build_cmd->add_option("--supercell", opts.build_options.supercell,
                        "Diagonal supercell replication (na nb nc)");
  build_cmd->add_option("--slab", opts.build_options.slab_miller,
                        "Cleave surface slab along Miller indices (h k l)");
  build_cmd->add_option("--layers", opts.build_options.slab_layers, "Slab layers (default: 4)");
  build_cmd->add_option("--vacuum", opts.build_options.slab_vacuum_a,
                        "Slab vacuum thickness in Angstroms (default: 12.0)");
  build_cmd->add_option("--vacancy", opts.build_options.vacancy_index,
                        "0-based atom index to delete as vacancy");
  build_cmd->add_option("--substitute", opts.build_options.substitute_spec,
                        "Substitute atom as idx:Elem (e.g. 0:Ge)");
  build_cmd->add_option("--interstitial", opts.build_options.interstitial_spec,
                        "Insert interstitial as Elem:auto or Elem:fx,fy,fz");
  build_cmd->add_option("--amorphous", opts.build_options.amorphous_spec,
                        "Pack amorphous box from composition El1:N1,El2:N2");
  build_cmd->add_option("--density", opts.build_options.amorphous_density,
                        "Target mass density in g/cm^3 (default: 2.2)");
  build_cmd->add_option("--min-dist", opts.build_options.amorphous_min_dist,
                        "Minimum interatomic distance in Angstroms (default: 1.5)");
  build_cmd->add_option("--seed", opts.build_options.seed, "RNG seed (default: 42)");
  build_cmd->add_option("--strain", opts.build_options.isotropic_strain,
                        "Isotropic linear strain (e.g. 0.02 for +2%)");

  // Configure deck subcommand
  auto *deck_cmd =
      app.add_subcommand("deck", "Generate ready-to-run VASP, CASTEP, or LAMMPS input decks");
  deck_cmd->add_option("input_file", opts.deck_options.input_file, "Source structure file")
      ->required();
  deck_cmd->add_option("-o,--output", opts.deck_options.output_dir,
                       "Destination directory (default: deck)");
  deck_cmd->add_option("--code", opts.deck_options.code,
                       "Target code: vasp (default), castep, or lammps");
  deck_cmd->add_option("--preset", opts.deck_options.preset,
                       "Preset: static, relax, bands, dos, phonon, aimd, min, nvt, npt, melt");
  deck_cmd->add_option("--seed", opts.deck_options.seed_name, "Seed filename (default: run)");
  deck_cmd->add_option("--encut,--cutoff", opts.deck_options.cutoff_ev,
                       "Plane-wave cutoff energy in eV (default: 520.0)");
  deck_cmd->add_option("--kspacing", opts.deck_options.kspacing,
                       "Reciprocal-space k-spacing in 1/A (default: 0.04)");
  deck_cmd->add_option("--temp", opts.deck_options.temperature_k,
                       "Target temperature in K (default: 300.0)");
  deck_cmd->add_option("--potcar-root", opts.deck_options.potcar_root,
                       "Optional local VASP_PP_PATH directory for automatic POTCAR assembly");
  deck_cmd->add_option("--potcar-profile", opts.deck_options.potcar_profile,
                       "POTCAR profile: recommended (default), standard, or gw");

  // Configure volumetric-diff subcommand
  auto *vdiff_cmd = app.add_subcommand(
      "volumetric-diff", "Compute charge-density difference (total - sum(subsystems)) to .cube");
  vdiff_cmd->add_option("total_file", opts.volumetric_diff_options.total_file, "Combined grid")
      ->required();
  vdiff_cmd
      ->add_option("sub_files", opts.volumetric_diff_options.sub_files,
                   "One or more subsystem grids to subtract")
      ->required();
  vdiff_cmd->add_option("-o,--output", opts.volumetric_diff_options.output_cube,
                        "Output .cube path (default: diff.cube)");

  // Configure bader subcommand
  auto *bader_cmd =
      app.add_subcommand("bader", "Run periodic steepest-ascent Bader charge partitioning");
  bader_cmd->add_option("input_file", opts.bader_options.input_file, "Charge density grid file")
      ->required();
  bader_cmd->add_option("--vacuum-tol", opts.bader_options.vacuum_tolerance,
                        "Vacuum cutoff density threshold (default: 1e-6)");
  bader_cmd->add_option("-o,--output", opts.bader_options.output_csv,
                        "Optional CSV export path for per-atom Bader charges");

  // Configure pipeline subcommand
  auto *pipe_cmd =
      app.add_subcommand("pipeline", "Evaluate a saved .corr modifier pipeline headlessly");
  pipe_cmd->add_option("session_file", opts.pipeline_options.session_file, ".corr session file")
      ->required();
  pipe_cmd->add_option("--input", opts.pipeline_options.input_override,
                       "Optional override for structure/trajectory file path");
  pipe_cmd->add_option("--frame", opts.pipeline_options.frame_index,
                       "0-based frame index to evaluate (default: 0)");
  pipe_cmd->add_option("-o,--output", opts.pipeline_options.output_dir,
                       "Optional directory to export DataTable CSV files");

  // Parse positional input file
  app.add_option("input_file", opts.input_file, "Input structure/trajectory file");

  // Options mapping
  app.add_option("-o,--output", opts.output_base);
  app.add_flag("-q,--quiet", opts.quiet);

  app.add_option("-g,--disable-groups", opts.disable_groups);

  int min_frame_temp = 1;
  app.add_option("--min-frame", min_frame_temp);
  app.add_option("--max-frame", opts.max_frame);
  app.add_option("--time-step", opts.time_step);

  app.add_option("--r-max", opts.r_max);
  app.add_option("--r-bin", opts.r_bin_width);
  app.add_option("--r-int-max", opts.r_int_max);

  app.add_option("--q-max", opts.q_max);
  app.add_option("--q-bin", opts.q_bin_width);
  app.add_flag("--sq-exact", opts.sq_exact_direct);

  app.add_option("--angle-bin", opts.angle_bin_width);
  app.add_option("--dihedral-bin", opts.dihedral_bin_width);

  app.add_option("--max-ring-size", opts.max_ring_size);

  app.add_option("--smoothing-sigma", opts.smoothing_sigma);

  app.add_option("--lef-cutoff", opts.lef_cutoff);
  app.add_option("--lef-sigma", opts.lef_sigma);
  app.add_option("--mlip-model", opts.mlip_model_path);
  std::map<std::string, correlation::mlip::MLIPBackend> const mlip_backend_map = {
      {"auto", correlation::mlip::MLIPBackend::Auto},
      {"orbv3", correlation::mlip::MLIPBackend::OrbV3},
      {"orb-v3", correlation::mlip::MLIPBackend::OrbV3},
      {"orb", correlation::mlip::MLIPBackend::OrbV3},
      {"mace", correlation::mlip::MLIPBackend::Mace},
      {"torchgnn", correlation::mlip::MLIPBackend::TorchGNN},
      {"torch-gnn", correlation::mlip::MLIPBackend::TorchGNN},
      {"torch", correlation::mlip::MLIPBackend::TorchGNN},
  };
  app.add_option("--mlip-backend", opts.mlip_backend,
                 "MLIP inference backend (auto, orbv3, mace, torchgnn)")
      ->transform(CLI::CheckedTransformer(mlip_backend_map, CLI::ignore_case));
  app.add_option("--mlip-device", opts.mlip_device,
                 "MLIP execution device (e.g., cpu, cuda, cuda:0)");
  app.add_option("--mlip-cutoff", opts.mlip_cutoff,
                 "MLIP neighbor cutoff in Angstroms (0 uses model default)");
  app.add_option("--ldos-sigma", opts.ldos_broadening_sigma);
  app.add_option("--ldos-temp", opts.ldos_electronic_temp_k);
  app.add_option("--eliashberg-mu-star", opts.eliashberg_mu_star);
  app.add_option("--eliashberg-disp-step", opts.eliashberg_disp_step);
  app.add_option("--phonon-disp-step", opts.phonon_disp_step);
  app.add_option("--phonon-supercell", opts.phonon_supercell)->expected(3);
  app.add_option("--phonon-q-mesh", opts.phonon_q_mesh)->expected(3);
  app.add_option("--phonon-dos-sigma", opts.phonon_dos_sigma_mev);

  std::map<std::string, correlation::analysis::LDOSBroadeningKernel> const ldos_kernel_map = {
      {"none", correlation::analysis::LDOSBroadeningKernel::None},
      {"gaussian", correlation::analysis::LDOSBroadeningKernel::Gaussian},
      {"gauss", correlation::analysis::LDOSBroadeningKernel::Gaussian},
      {"lorentzian", correlation::analysis::LDOSBroadeningKernel::Lorentzian},
      {"lorentz", correlation::analysis::LDOSBroadeningKernel::Lorentzian},
  };
  app.add_option("--ldos-kernel", opts.ldos_broadening_kernel,
                 "LDOS broadening kernel (none, gaussian, lorentzian)")
      ->transform(CLI::CheckedTransformer(ldos_kernel_map, CLI::ignore_case));

  std::map<std::string, correlation::analysis::CouplingEstimationMode> const eliashberg_mode_map = {
      {"trajectory", correlation::analysis::CouplingEstimationMode::TrajectoryFluctuation},
      {"traj", correlation::analysis::CouplingEstimationMode::TrajectoryFluctuation},
      {"finite-disp", correlation::analysis::CouplingEstimationMode::FiniteDisplacement},
      {"finite", correlation::analysis::CouplingEstimationMode::FiniteDisplacement},
  };
  app.add_option("--eliashberg-mode", opts.eliashberg_coupling_mode,
                 "Eliashberg coupling mode (trajectory, finite-disp)")
      ->transform(CLI::CheckedTransformer(eliashberg_mode_map, CLI::ignore_case));

  app.add_option("--hyper-samples", opts.hyper_samples);
  app.add_option("--vacf-max-lag", opts.vacf_max_lag);
  app.add_option("--vdos-zero-pad", opts.vdos_zero_pad);

  std::map<std::string, correlation::analysis::VDOSWindowType> const vdos_win_map = {
      {"hann", correlation::analysis::VDOSWindowType::Hann},
      {"hanning", correlation::analysis::VDOSWindowType::Hann},
      {"blackman", correlation::analysis::VDOSWindowType::Blackman},
      {"gaussian", correlation::analysis::VDOSWindowType::Gaussian},
      {"gauss", correlation::analysis::VDOSWindowType::Gaussian},
      {"none", correlation::analysis::VDOSWindowType::None},
  };
  app.add_option("--vdos-window", opts.vdos_window,
                 "VDOS time-domain window (hann, blackman, gaussian, none)")
      ->transform(CLI::CheckedTransformer(vdos_win_map, CLI::ignore_case));

  std::string k_str = "gaussian";
  app.add_option("--smoothing-kernel", k_str);

  std::map<std::string, int> const mat_map = {
      {"amorphous", 0},
      {"liquid", 1},
      {"crystalline", 2},
      {"crystal", 2},
  };
  app.add_option("--material", opts.material_type, "Material type (amorphous, liquid, crystalline)")
      ->transform(CLI::CheckedTransformer(mat_map, CLI::ignore_case));

  app.add_flag("--csv,!--no-csv", opts.csv);
  app.add_flag("--hdf5,!--no-hdf5", opts.hdf5);
  app.add_flag("--parquet,!--no-parquet", opts.parquet);
  app.add_flag("--zip,--bundle,!--no-zip", opts.zip, "Export consolidated ZIP archive bundle");
  app.add_flag("--smoothing,!--no-smoothing", opts.smoothing);

  try {
    app.parse(static_cast<int>(argv.size()), argv.data());
  } catch (const CLI::CallForHelp &) {
    printUsage(argv[0]);
    opts.show_help = true;
    return true;
  } catch (const CLI::CallForVersion &) {
    opts.show_version = true;
    return true;
  } catch (const CLI::ParseError &) {
    printUsage(argv[0]);
    return false;
  }

  const std::array<std::pair<const CLI::App *, bool *>, 12> subcommands = {{
      {convert_cmd, &opts.is_convert_command},
      {symmetry_cmd, &opts.is_symmetry_command},
      {eos_cmd, &opts.is_eos_command},
      {wf_cmd, &opts.is_workfunction_command},
      {converge_cmd, &opts.is_converge_command},
      {hull_cmd, &opts.is_hull_command},
      {al_cmd, &opts.is_active_learn_command},
      {build_cmd, &opts.is_build_command},
      {deck_cmd, &opts.is_deck_command},
      {vdiff_cmd, &opts.is_volumetric_diff_command},
      {bader_cmd, &opts.is_bader_command},
      {pipe_cmd, &opts.is_pipeline_command},
  }};
  if (markParsedSubcommand(subcommands)) {
    return true;
  }

  // Check if dihedral-bin was explicitly set
  if (app.count("--dihedral-bin") != 0U) {
    opts.has_dihedral_bin = true;
  }

  applyMaterialDefaults(app, opts);

  // Handle min-frame conversion
  if (app.count("--min-frame") != 0U) {
    opts.min_frame = min_frame_temp - 1;
    opts.min_frame = std::max(opts.min_frame, 0);
  }

  opts.smoothing_kernel = parseSmoothingKernel(std::move(k_str));

  // Missing input file check
  if (opts.input_file.empty()) {
    std::cerr << "Error: no input file specified.\n";
    printUsage(argv[0]);
    return false;
  }

  if (!validateOptions(opts)) {
    return false;
  }

  // Default output base: same directory and stem as input
  if (opts.output_base.empty()) {
    std::filesystem::path const input_path(opts.input_file);
    opts.output_base = (input_path.parent_path() / input_path.stem()).lexically_normal().string();
  }

  return true;
}

} // namespace correlation::cli
