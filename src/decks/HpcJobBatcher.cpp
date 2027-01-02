/**
 * @file HpcJobBatcher.cpp
 * @brief Implementation of Slurm and PBS/Torque HPC batch script generation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/HpcJobBatcher.hpp"

#include <algorithm>
#include <fstream>
#include <locale>
#include <sstream>

namespace correlation::decks {

namespace {

[[nodiscard]] bool hasUnsafeControlChars(std::string_view text) noexcept {
  return std::ranges::any_of(
      text, [](char chr) noexcept { return chr == '\n' || chr == '\r' || chr == '\0'; });
}

void writeSlurmHeader(std::ostringstream &oss, std::size_t count, const HpcJobSpec &spec) {
  oss << "#SBATCH --job-name=" << spec.job_name << "\n";
  if (!spec.partition.empty()) {
    oss << "#SBATCH --partition=" << spec.partition << "\n";
  }
  if (!spec.account.empty()) {
    oss << "#SBATCH --account=" << spec.account << "\n";
  }
  oss << "#SBATCH --nodes=" << spec.nodes << "\n";
  oss << "#SBATCH --ntasks-per-node=" << spec.ntasks_per_node << "\n";
  oss << "#SBATCH --cpus-per-task=" << spec.cpus_per_task << "\n";
  oss << "#SBATCH --time=" << spec.walltime << "\n";
  if (spec.memory_gb > 0) {
    oss << "#SBATCH --mem=" << spec.memory_gb << "G\n";
  }
  if (spec.use_job_array && count > 1U) {
    oss << "#SBATCH --array=0-" << (count - 1U) << "\n";
    oss << "#SBATCH --output=" << spec.job_name << "_%A_%a.out\n";
  } else {
    oss << "#SBATCH --output=" << spec.job_name << "_%j.out\n";
  }
}

void writePbsHeader(std::ostringstream &oss, std::size_t count, const HpcJobSpec &spec) {
  oss << "#PBS -N " << spec.job_name << "\n";
  if (!spec.partition.empty()) {
    oss << "#PBS -q " << spec.partition << "\n";
  }
  if (!spec.account.empty()) {
    oss << "#PBS -A " << spec.account << "\n";
  }
  oss << "#PBS -l select=" << spec.nodes << ":ncpus=" << (spec.ntasks_per_node * spec.cpus_per_task)
      << ":mpiprocs=" << spec.ntasks_per_node;
  if (spec.memory_gb > 0) {
    oss << ":mem=" << spec.memory_gb << "gb";
  }
  oss << "\n#PBS -l walltime=" << spec.walltime << "\n";
  oss << "#PBS -j oe\n";
  if (spec.use_job_array && count > 1U) {
    oss << "#PBS -J 0-" << (count - 1U) << "\n";
  }
}

void writeSgeHeader(std::ostringstream &oss, std::size_t n_tasks, const HpcJobSpec &spec) {
  oss << "#$ -N " << spec.job_name << "\n#$ -cwd\n#$ -l h_rt=" << spec.walltime << "\n";
  if (spec.use_job_array && n_tasks > 1U) {
    oss << "#$ -t 1-" << n_tasks << "\n";
  }
}

void writeSchedulerHeader(std::ostringstream &oss, std::size_t n_tasks, const HpcJobSpec &spec) {
  if (spec.scheduler == HpcScheduler::Slurm) {
    writeSlurmHeader(oss, n_tasks, spec);
  } else if (spec.scheduler == HpcScheduler::PBS) {
    writePbsHeader(oss, n_tasks, spec);
  } else {
    writeSgeHeader(oss, n_tasks, spec);
  }
}

void writeTaskIdxAssignment(std::ostringstream &oss, HpcScheduler scheduler) {
  if (scheduler == HpcScheduler::SGE) {
    oss << "TASK_IDX=$(( ${SGE_TASK_ID:-1} - 1 ))\n";
    return;
  }
  const char *idx_var =
      (scheduler == HpcScheduler::Slurm) ? "SLURM_ARRAY_TASK_ID" : "PBS_ARRAY_INDEX";
  oss << "TASK_IDX=\"${" << idx_var << ":-0}\"\n";
}

} // namespace

std::expected<std::string, std::string>
HpcJobBatcher::generateScript(const std::vector<std::string> &subdirs, const HpcJobSpec &spec) {
  if (subdirs.empty()) {
    return std::unexpected("HpcJobBatcher: subdirectory list is empty.");
  }
  if (spec.nodes <= 0 || spec.ntasks_per_node <= 0 || spec.cpus_per_task <= 0) {
    return std::unexpected("HpcJobBatcher: nodes, ntasks_per_node, and cpus_per_task must be > 0.");
  }
  if (spec.run_command.empty()) {
    return std::unexpected("HpcJobBatcher: run_command must not be empty.");
  }
  if (hasUnsafeControlChars(spec.job_name) || hasUnsafeControlChars(spec.partition) ||
      hasUnsafeControlChars(spec.account) || hasUnsafeControlChars(spec.walltime)) {
    return std::unexpected("HpcJobBatcher: header fields must not contain newlines or NUL bytes.");
  }
  for (const auto &dir : subdirs) {
    if (hasUnsafeControlChars(dir)) {
      return std::unexpected("HpcJobBatcher: subdirectory names must not contain newlines.");
    }
  }

  std::ostringstream oss;
  oss.imbue(std::locale::classic());
  oss << "#!/usr/bin/env bash\n";
  writeSchedulerHeader(oss, subdirs.size(), spec);
  oss << "\nset -euo pipefail\n";
  if (spec.scheduler == HpcScheduler::PBS) {
    oss << "cd \"${PBS_O_WORKDIR:-.}\"\n";
  }
  for (const auto &mod : spec.module_loads) {
    oss << "module load " << mod << "\n";
  }
  oss << "\nDIRS=(\n";
  for (const auto &dir : subdirs) {
    oss << "  \"" << dir << "\"\n";
  }
  oss << ")\n\n";

  if (spec.use_job_array && subdirs.size() > 1U) {
    writeTaskIdxAssignment(oss, spec.scheduler);
    oss << "TARGET_DIR=\"${DIRS[$TASK_IDX]}\"\n";
    oss << "echo \"[Correlation] Running task ${TASK_IDX} in ${TARGET_DIR}\"\n";
    oss << "(cd \"${TARGET_DIR}\" && " << spec.run_command << ")\n";
  } else {
    oss << "for TARGET_DIR in \"${DIRS[@]}\"; do\n";
    oss << "  echo \"[Correlation] Running in ${TARGET_DIR}\"\n";
    oss << "  (cd \"${TARGET_DIR}\" && " << spec.run_command << ")\n";
    oss << "done\n";
  }
  return oss.str();
}

std::expected<std::filesystem::path, std::string>
HpcJobBatcher::writeBatchScript(const std::filesystem::path &root_dir,
                                const std::vector<std::string> &subdirs, const HpcJobSpec &spec,
                                const std::string &filename) {
  if (root_dir.empty() || filename.empty()) {
    return std::unexpected("HpcJobBatcher: root_dir and filename must not be empty.");
  }
  const auto script = generateScript(subdirs, spec);
  if (!script.has_value()) {
    return std::unexpected(script.error());
  }
  std::error_code dir_ec;
  std::filesystem::create_directories(root_dir, dir_ec);
  if (dir_ec) {
    return std::unexpected("HpcJobBatcher: failed to create directory: " + dir_ec.message());
  }
  std::filesystem::path out_path = root_dir / filename;
  std::ofstream out(out_path, std::ios::binary);
  if (!out.is_open()) {
    return std::unexpected("HpcJobBatcher: failed to open " + out_path.string());
  }
  out.imbue(std::locale::classic());
  out << script.value();
  if (!out.good()) {
    return std::unexpected("HpcJobBatcher: failed writing " + out_path.string());
  }
  return out_path;
}

} // namespace correlation::decks
