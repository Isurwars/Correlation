/**
 * @file WorkflowGenerator.cpp
 * @brief Implementation of offline workflow tree generator, afterok chaining, and aggregator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "workflows/WorkflowGenerator.hpp"
#include "decks/DftDeckDispatcher.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <cctype>
#include <format>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>

namespace correlation::workflows {

namespace {

[[nodiscard]] std::string sanitizeVarName(std::string_view node_id) {
  std::string out = "JOB_";
  for (const unsigned char chr : node_id) {
    out.push_back(std::isalnum(chr) != 0 ? static_cast<char>(chr) : '_');
  }
  return out;
}

[[nodiscard]] std::string formatChainedSubmitCommand(decks::HpcScheduler scheduler,
                                                     std::string_view var_name,
                                                     std::string_view script_path,
                                                     const std::vector<std::string> &dep_vars) {
  const char sep = (scheduler == decks::HpcScheduler::SGE) ? ',' : ':';
  std::string deps;
  for (std::size_t idx = 0U; idx < dep_vars.size(); ++idx) {
    if (idx != 0U) {
      deps.push_back(sep);
    }
    deps.append(std::format("${{{}}}", dep_vars[idx]));
  }
  std::string launch;
  switch (scheduler) {
  case decks::HpcScheduler::Slurm:
    launch = deps.empty() ? "sbatch --parsable"
                          : std::format("sbatch --parsable --dependency=afterok:{}", deps);
    break;
  case decks::HpcScheduler::PBS:
    launch = deps.empty() ? "qsub" : std::format("qsub -W depend=afterok:{}", deps);
    break;
  case decks::HpcScheduler::SGE:
    launch = deps.empty() ? "qsub -terse" : std::format("qsub -terse -hold_jid {}", deps);
    break;
  }
  return std::format("{}=$({} {})", var_name, launch, script_path);
}

[[nodiscard]] std::string buildStageScript(const WorkflowNode &node,
                                           const decks::HpcJobSpec &hpc_spec) {
  std::ostringstream out;
  out << "#!/usr/bin/env bash\nset -euo pipefail\n";
  if (hpc_spec.scheduler == decks::HpcScheduler::Slurm) {
    out << std::format("#SBATCH --job-name={}\n", node.id);
    if (!hpc_spec.partition.empty()) {
      out << std::format("#SBATCH --partition={}\n", hpc_spec.partition);
    }
    if (!hpc_spec.account.empty()) {
      out << std::format("#SBATCH --account={}\n", hpc_spec.account);
    }
    out << std::format("#SBATCH --nodes={}\n", hpc_spec.nodes)
        << std::format("#SBATCH --ntasks-per-node={}\n", hpc_spec.ntasks_per_node);
    if (hpc_spec.cpus_per_task > 0) {
      out << std::format("#SBATCH --cpus-per-task={}\n", hpc_spec.cpus_per_task);
    }
    if (hpc_spec.memory_gb > 0) {
      out << std::format("#SBATCH --mem={}G\n", hpc_spec.memory_gb);
    }
    out << std::format("#SBATCH --time={}\n", hpc_spec.walltime);
  } else if (hpc_spec.scheduler == decks::HpcScheduler::PBS) {
    out << std::format("#PBS -N {}\n", node.id)
        << std::format("#PBS -l select={}:ncpus={}\n", hpc_spec.nodes, hpc_spec.ntasks_per_node)
        << std::format("#PBS -l walltime={}\n", hpc_spec.walltime)
        << "cd \"${PBS_O_WORKDIR:-.}\"\n";
  } else {
    out << std::format("#$ -N {}\n#$ -cwd\n#$ -l h_rt={}\n", node.id, hpc_spec.walltime);
  }
  for (const auto &mod : hpc_spec.module_loads) {
    out << std::format("module load {}\n", mod);
  }
  out << std::format("{}\n", hpc_spec.run_command);
  return out.str();
}

} // namespace

std::expected<WorkflowGenerationResult, std::string>
WorkflowGenerator::generateToDirectory(const core::Cell &cell, const WorkflowDag &dag,
                                       const std::filesystem::path &root_dir,
                                       const decks::HpcJobSpec &hpc_spec) {
  const auto order = dag.topologicalOrder();
  if (!order) {
    return std::unexpected(order.error());
  }

  std::error_code err_code;
  std::filesystem::create_directories(root_dir, err_code);
  if (err_code) {
    return std::unexpected("WorkflowGenerator: failed creating root_dir: " + err_code.message());
  }

  {
    std::ofstream wf_out(root_dir / "workflow.json");
    if (!wf_out.is_open()) {
      return std::unexpected("WorkflowGenerator: failed writing workflow.json.");
    }
    wf_out << dag.toJson();
  }

  WorkflowGenerationResult result{};
  result.root_dir = root_dir;
  result.submit_script = root_dir / "submit_all.sh";

  std::ostringstream master;
  master << "#!/usr/bin/env bash\nset -euo pipefail\n# Chained workflow submission (Correlation)\n\n";

  for (std::size_t idx = 0U; idx < order->size(); ++idx) {
    const std::string &node_id = (*order)[idx];
    const WorkflowNode *node = dag.findNode(node_id);
    if (node == nullptr) {
      return std::unexpected("WorkflowGenerator: missing node '" + node_id + "'.");
    }
    const std::string stage_dir_name = std::format("{:02d}_{}", idx + 1U, node_id);
    const auto stage_path = root_dir / stage_dir_name;
    const auto deck = decks::DftDeckDispatcher::generate(cell, node->spec);
    if (!deck) {
      return std::unexpected(
          std::format("WorkflowGenerator: stage '{}' deck failed: {}", node_id, deck.error()));
    }
    if (const auto written = deck->writeToDirectory(stage_path); !written) {
      return std::unexpected(written.error());
    }

    {
      std::ofstream run_out(stage_path / "run.sh");
      run_out << buildStageScript(*node, hpc_spec);
    }

    std::vector<std::string> dep_vars;
    for (const auto &up_id : dag.upstreamIds(node_id)) {
      dep_vars.push_back(sanitizeVarName(up_id));
    }
    const std::string var_name = sanitizeVarName(node_id);
    // Assign JOB_<id> in the parent shell via pushd/popd so downstream stages can read it under
    // set -euo pipefail (a subshell `(cd ... && VAR=...)` discards VAR on exit).
    master << std::format(
        "pushd \"{}\" >/dev/null && {} && popd >/dev/null\n", stage_dir_name,
        formatChainedSubmitCommand(hpc_spec.scheduler, var_name, "run.sh", dep_vars));
    result.stage_dirs.push_back(stage_dir_name);
  }

  {
    std::ofstream sub_out(result.submit_script);
    if (!sub_out.is_open()) {
      return std::unexpected("WorkflowGenerator: failed writing submit_all.sh.");
    }
    sub_out << master.str();
  }
  return result;
}

std::expected<std::vector<StageSummary>, std::string>
WorkflowGenerator::aggregateDirectory(const std::filesystem::path &root_dir) {
  std::ifstream wf_in(root_dir / "workflow.json");
  if (!wf_in.is_open()) {
    return std::unexpected("WorkflowGenerator::aggregateDirectory: missing workflow.json.");
  }
  std::ostringstream buf;
  buf << wf_in.rdbuf();
  const auto dag = WorkflowDag::fromJson(buf.str());
  if (!dag) {
    return std::unexpected(dag.error());
  }
  const auto order = dag->topologicalOrder();
  if (!order) {
    return std::unexpected(order.error());
  }

  std::vector<StageSummary> summaries;
  summaries.reserve(order->size());
  for (std::size_t idx = 0U; idx < order->size(); ++idx) {
    const std::string &node_id = (*order)[idx];
    const std::string stage_dir_name = std::format("{:02d}_{}", idx + 1U, node_id);
    const auto stage_path = root_dir / stage_dir_name;

    StageSummary summary{};
    summary.node_id = node_id;
    summary.stage_dir = stage_dir_name;
    if (std::filesystem::is_directory(stage_path)) {
      const auto parsed = results::parsers::ResultParserFactory::instance().parseDirectory(stage_path);
      if (parsed.has_value()) {
        summary.completed = true;
        summary.converged = parsed->converged;
        summary.total_energy_ev = parsed->total_energy_ev;
      }
    }
    summaries.push_back(std::move(summary));
  }
  return summaries;
}

} // namespace correlation::workflows
