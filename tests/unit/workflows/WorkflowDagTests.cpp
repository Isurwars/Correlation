/**
 * @file WorkflowDagTests.cpp
 * @brief Unit tests for WorkflowDag, WorkflowGenerator (afterok HPC chaining), and aggregator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "workflows/WorkflowDag.hpp"
#include "workflows/WorkflowGenerator.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <sstream>

namespace correlation::workflows {
namespace {

core::Cell makeSiCell() {
  core::Cell cell({static_cast<real_t>(5.43), static_cast<real_t>(5.43), static_cast<real_t>(5.43),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(1.3575), static_cast<real_t>(1.3575),
                static_cast<real_t>(1.3575)});
  return cell;
}

TEST(WorkflowDagTests, DetectsCyclesAndRoundTripsJson) {
  auto dag = WorkflowDag::makeRelaxBandsDosTemplate(decks::DftCode::QuantumEspresso);
  const auto order = dag.topologicalOrder();
  ASSERT_TRUE(order.has_value()) << order.error();
  ASSERT_EQ(order->size(), 4U);
  EXPECT_EQ((*order)[0], "relax");
  EXPECT_EQ((*order)[1], "scf");

  const auto roundtrip = WorkflowDag::fromJson(dag.toJson());
  ASSERT_TRUE(roundtrip.has_value()) << roundtrip.error();
  EXPECT_EQ(roundtrip->nodes.size(), 4U);
  EXPECT_EQ(roundtrip->edges.size(), 3U);
  EXPECT_EQ(roundtrip->nodes[0].spec.code, decks::DftCode::QuantumEspresso);

  // Inject cycle: dos -> relax
  dag.edges.push_back(WorkflowEdge{.from_id = "dos", .to_id = "relax", .port = "loop"});
  EXPECT_FALSE(dag.topologicalOrder().has_value());
}

TEST(WorkflowDagTests, GeneratesChainedTreeAndAggregatesCompletedStage) {
  const auto root = std::filesystem::temp_directory_path() / "corr_workflow_dag_test";
  std::filesystem::remove_all(root);

  const auto dag = WorkflowDag::makeRelaxBandsDosTemplate(decks::DftCode::QuantumEspresso);
  decks::HpcJobSpec hpc{};
  hpc.scheduler = decks::HpcScheduler::Slurm;
  hpc.run_command = "srun pw.x -in relax.pw.in > relax.pwo";

  const auto gen = WorkflowGenerator::generateToDirectory(makeSiCell(), dag, root, hpc);
  ASSERT_TRUE(gen.has_value()) << gen.error();
  EXPECT_EQ(gen->stage_dirs.size(), 4U);
  EXPECT_TRUE(std::filesystem::exists(root / "workflow.json"));
  EXPECT_TRUE(std::filesystem::exists(root / "01_relax" / "relax.pw.in"));
  EXPECT_TRUE(std::filesystem::exists(root / "03_bands" / "bands.bandsx.in"));

  std::ifstream sub_in(gen->submit_script);
  std::ostringstream sub_buf;
  sub_buf << sub_in.rdbuf();
  EXPECT_NE(sub_buf.str().find("--dependency=afterok:${JOB_relax}"), std::string::npos);

  // Simulate completed QE output in 01_relax
  {
    std::ofstream out(root / "01_relax" / "relax.pwo");
    out << "     Program PWSCF v.7.2\n"
        << "!    total energy              =     -15.80000000 Ry\n"
        << "   JOB DONE.\n";
  }

  const auto summary = WorkflowGenerator::aggregateDirectory(root);
  ASSERT_TRUE(summary.has_value()) << summary.error();
  ASSERT_EQ(summary->size(), 4U);
  EXPECT_TRUE((*summary)[0].completed);
  EXPECT_TRUE((*summary)[0].converged);
  EXPECT_TRUE((*summary)[0].total_energy_ev.has_value());
  EXPECT_FALSE((*summary)[1].completed);

  std::filesystem::remove_all(root);
}

} // namespace
} // namespace correlation::workflows
