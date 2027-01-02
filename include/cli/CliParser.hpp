/**
 * @file CliParser.hpp
 * @brief Command-line argument parsing for correlation-cli.
 *
 * Provides the CliOptions struct and the parseArgs / printUsage helpers used by
 * the headless CLI entry point.  Extracted into its own translation unit so that
 * the parsing logic can be exercised by unit tests.
 *
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/AnalysisTypes.hpp"
#include "app/core/AppOptions.hpp"
#include "cli/BuildCommand.hpp"
#include "cli/ClosedLoopCommands.hpp"
#include "cli/ConvertCommand.hpp"
#include "cli/DeckCommand.hpp"
#include "cli/EosCommand.hpp"
#include "cli/Phase2Commands.hpp"
#include "cli/SymmetryCommand.hpp"
#include "cli/WorkFunctionCommand.hpp"
#include "math/Smoothing.hpp"
#include "mlip/MLIPModelFactory.hpp"

#include <array>
#include <span>
#include <string>

namespace correlation::cli {

/**
 * @brief All options that can be set via the command line.
 */
struct CliOptions {
  std::string input_file;  ///< Input file path (e.g. trajectory or structure file).
  std::string output_base; ///< Output file base name / stem.
  real_t r_max = correlation::app::AppDefaults::R_MAX; ///< Maximum radius for RDF calculations (Å).
  real_t r_bin_width =
      correlation::app::AppDefaults::R_BIN_WIDTH; ///< Bin width for radial distributions (Å).
  real_t q_max =
      correlation::app::AppDefaults::Q_MAX; ///< Maximum momentum transfer for S(Q) (Å^-1).
  real_t q_bin_width =
      correlation::app::AppDefaults::Q_BIN_WIDTH; ///< Bin width for S(Q) (Å^-1).
  real_t angle_bin_width =
      correlation::app::AppDefaults::ANGLE_BIN_WIDTH; ///< Bin width for bond angle distributions
                                                      ///< (degrees).
  real_t dihedral_bin_width =
      correlation::app::AppDefaults::ANGLE_BIN_WIDTH; ///< Bin width for dihedral distributions
                                                      ///< (degrees).
  bool has_r_max = false;        ///< Flag indicating if --r-max was explicitly passed.
  bool has_r_int_max = false;    ///< Flag indicating if --r-int-max was explicitly passed.
  bool has_dihedral_bin = false; ///< Flag indicating if dihedral bin width was explicitly passed.
  int min_frame =
      0; ///< Starting frame index for trajectory processing (0-based internal, 1-based on CLI).
  int max_frame = -1;         ///< Ending frame index for trajectory processing (-1 for all).
  bool csv = true;            ///< Flag to enable CSV output format.
  bool hdf5 = false;          ///< Flag to enable HDF5 output format.
  bool parquet = false;       ///< Flag to enable Parquet output format.
  bool zip = false;           ///< Flag to export a consolidated ZIP bundle.
  bool smoothing = true;      ///< Flag to enable post-processing curve smoothing.
  bool quiet = false;         ///< Suppress non-error console output.
  std::string disable_groups; ///< Comma-separated list of analysis groups to disable.
  real_t time_step = static_cast<real_t>(1.0);  ///< Time step between trajectory frames (fs).
  real_t r_int_max =
      correlation::app::AppDefaults::R_INT_MAX; ///< Cutoff radius for integral properties (Å).
  bool sq_exact_direct = false; ///< Force full direct reciprocal-space S(Q) for large cells.
  int max_ring_size = 12;       ///< Maximum ring size for primitive ring statistics.
  real_t smoothing_sigma =
      correlation::app::AppDefaults::SMOOTHING_SIGMA; ///< Gaussian smoothing standard deviation.
  real_t lef_cutoff =
      correlation::app::AppDefaults::LEF_CUTOFF; ///< Cutoff radius for Local Entropic Fingerprint
                                                 ///< (Å).
  real_t lef_sigma = static_cast<real_t>(0.2); ///< Standard deviation for LEF Gaussian kernel (Å).
  int hyper_samples = 10000; ///< Sample count for hyperuniformity number variance.
  int vacf_max_lag = -1;     ///< Maximum VACF lag frames (-1 = half trajectory).
  correlation::analysis::VDOSWindowType vdos_window =
      correlation::analysis::VDOSWindowType::Hann; ///< Time-domain window for VDOS.
  int vdos_zero_pad = 4;                           ///< Zero-padding multiplier for VDOS FFT (>= 1).
  correlation::math::KernelType smoothing_kernel =
      correlation::math::KernelType::Gaussian; ///< Kernel function.
  int material_type = 0;                       ///< Material type preset index.
  bool show_version = false;                   ///< Flag indicating if version info was requested.
  bool show_help = false;                      ///< Flag indicating if help usage was requested.
  bool is_convert_command = false;             ///< Flag indicating convert subcommand was invoked.
  ConvertOptions convert_options{};            ///< Options for convert subcommand.
  bool is_symmetry_command = false;            ///< Flag indicating symmetry subcommand was invoked.
  SymmetryOptions symmetry_options{};          ///< Options for symmetry subcommand.
  bool is_eos_command = false;                 ///< Flag indicating eos subcommand was invoked.
  EosCommandOptions eos_options{};             ///< Options for eos subcommand.
  bool is_workfunction_command = false; ///< Flag indicating workfunction subcommand was invoked.
  WorkFunctionCommandOptions workfunction_options{}; ///< Options for workfunction subcommand.
  bool is_converge_command = false;                  ///< Flag indicating converge subcommand.
  ConvergeCommandOptions converge_options{};         ///< Options for converge subcommand.
  bool is_hull_command = false;                      ///< Flag indicating hull subcommand.
  HullCommandOptions hull_options{};                 ///< Options for hull subcommand.
  bool is_active_learn_command = false;              ///< Flag indicating active-learn subcommand.
  ActiveLearnCommandOptions active_learn_options{};  ///< Options for active-learn subcommand.
  bool is_build_command = false;                     ///< Flag indicating build subcommand.
  BuildCommandOptions build_options{};               ///< Options for build subcommand.
  bool is_deck_command = false;                      ///< Flag indicating deck subcommand.
  DeckCommandOptions deck_options{};                 ///< Options for deck subcommand.
  bool is_volumetric_diff_command = false;           ///< Flag for volumetric-diff subcommand.
  VolumetricDiffOptions volumetric_diff_options{};   ///< Options for volumetric-diff subcommand.
  bool is_bader_command = false;                     ///< Flag for bader subcommand.
  BaderCommandOptions bader_options{};               ///< Options for bader subcommand.
  bool is_pipeline_command = false;                  ///< Flag for pipeline subcommand.
  PipelineCommandOptions pipeline_options{};         ///< Options for pipeline subcommand.
  correlation::mlip::MLIPBackend mlip_backend =
      correlation::mlip::MLIPBackend::Auto; ///< MLIP backend (auto, orbv3, mace, torchgnn).
  std::string mlip_model_path;              ///< Optional path to MLIP/LDOS model weight file.
  std::string mlip_device = "cpu";          ///< Target device for MLIP inference ("cpu", "cuda").
  real_t mlip_cutoff = static_cast<real_t>(0.0); ///< MLIP neighbor cutoff in Å (0 = model default).
  correlation::analysis::LDOSBroadeningKernel ldos_broadening_kernel =
      correlation::analysis::LDOSBroadeningKernel::None; ///< LDOS spectral broadening kernel.
  real_t ldos_broadening_sigma =
      static_cast<real_t>(0.0); ///< Additional LDOS broadening width (eV).
  real_t ldos_electronic_temp_k =
      static_cast<real_t>(300.0); ///< Electronic temperature for Fermi-Dirac N(E_F) smearing (K).
  real_t eliashberg_mu_star =
      static_cast<real_t>(0.10); ///< Coulomb pseudopotential μ* for Allen-Dynes T_c.
  correlation::analysis::CouplingEstimationMode eliashberg_coupling_mode =
      correlation::analysis::CouplingEstimationMode::TrajectoryFluctuation; ///< Coupling mode.
  real_t eliashberg_disp_step =
      static_cast<real_t>(0.02); ///< Finite-displacement perturbation amplitude (Å).
  real_t phonon_disp_step =
      static_cast<real_t>(0.01);                ///< Frozen-phonon finite-displacement step δ (Å).
  std::array<int, 3> phonon_supercell{1, 1, 1}; ///< Frozen-phonon supercell replication (na nb nc).
  std::array<int, 3> phonon_q_mesh{1, 1, 1};    ///< Frozen-phonon Monkhorst-Pack q-mesh.
  real_t phonon_dos_sigma_mev =
      static_cast<real_t>(0.5); ///< Frozen-phonon DOS Gaussian broadening (meV).
};

/**
 * @brief Prints the usage / help message to stderr.
 * @param program Name of the executable (argv[0]).
 */
void printUsage(const char *program);

/**
 * @brief Parses the command-line arguments into a CliOptions struct.
 * @param argv Argument values.
 * @param opts [out] Filled on success.
 * @return true if parsing succeeded, false on error (message already printed).
 */
bool parseArgs(std::span<const char *const> argv, CliOptions &opts);

/**
 * @brief C-style entry point overload forwarding to the span interface.
 */
inline bool parseArgs(int argc, const char *const *argv, CliOptions &opts) {
  return parseArgs(std::span(argv, static_cast<std::size_t>(argc)), opts);
}

} // namespace correlation::cli
