/**
 * @file HpcJobBatcher.hpp
 * @brief Portable Slurm and PBS/Torque HPC batch script generator for multi-directory DFT sweeps.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstdint>
#include <expected>
#include <filesystem>
#include <string>
#include <vector>

namespace correlation::decks {

/**
 * @brief Supported HPC workload schedulers.
 */
enum class HpcScheduler : std::uint8_t {
  Slurm, ///< Slurm Workload Manager (sbatch).
  PBS,   ///< PBS Pro / Torque (qsub).
  SGE,   ///< Sun / Univa Grid Engine (qsub -hold_jid).
};

/**
 * @brief Resource and execution specification for an HPC batch job script.
 */
struct HpcJobSpec {
  HpcScheduler scheduler{HpcScheduler::Slurm};
  std::string job_name{"corr_batch"};
  std::string partition{"compute"};
  std::string account;
  int nodes{1};
  int ntasks_per_node{16};
  int cpus_per_task{1};
  std::string walltime{"02:00:00"};
  int memory_gb{32};
  bool use_job_array{true};
  std::vector<std::string> module_loads;
  std::string run_command{"srun vasp_std"};
};

/**
 * @class HpcJobBatcher
 * @brief Generates portable Slurm or PBS job scripts over a list of calculation subdirectories.
 */
class HpcJobBatcher {
public:
  /**
   * @brief Generates the full shell script text for executing `run_command` across `subdirs`.
   */
  [[nodiscard]] static std::expected<std::string, std::string>
  generateScript(const std::vector<std::string> &subdirs, const HpcJobSpec &spec = {});

  /**
   * @brief Writes the generated batch script to `root_dir / filename`.
   */
  [[nodiscard]] static std::expected<std::filesystem::path, std::string>
  writeBatchScript(const std::filesystem::path &root_dir, const std::vector<std::string> &subdirs,
                   const HpcJobSpec &spec = {}, const std::string &filename = "submit.sh");
};

} // namespace correlation::decks
