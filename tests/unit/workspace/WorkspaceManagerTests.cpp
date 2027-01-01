/**
 * @file WorkspaceManagerTests.cpp
 * @brief Unit tests for folder-based WorkspaceManager (project.json, workflows, pipelines).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "workspace/WorkspaceManager.hpp"

#include <filesystem>
#include <gtest/gtest.h>

namespace correlation::workspace {
namespace {

TEST(WorkspaceManagerTests, CreatesOpensAndRegistersWorkflowAndPipeline) {
  const auto root = std::filesystem::temp_directory_path() / "corr_workspace_test";
  std::filesystem::remove_all(root);

  auto created = WorkspaceManager::create(root, "Silicon_DFT");
  ASSERT_TRUE(created.has_value()) << created.error();
  EXPECT_TRUE(std::filesystem::is_directory(root / "structures"));
  EXPECT_TRUE(std::filesystem::is_directory(root / "pipelines"));
  EXPECT_TRUE(std::filesystem::is_directory(root / "workflows"));
  EXPECT_TRUE(std::filesystem::is_directory(root / "results"));

  created->pp_paths["qe"] = "/opt/sssp";
  created->default_code = "qe";
  ASSERT_TRUE(WorkspaceManager::registerWorkflow(root, *created, "si_bands").has_value());
  ASSERT_TRUE(
      WorkspaceManager::registerPipelineJson(root, *created, "rdf_analysis", "{\"stages\":[]}")
          .has_value());

  const auto reopened = WorkspaceManager::open(root);
  ASSERT_TRUE(reopened.has_value()) << reopened.error();
  EXPECT_EQ(reopened->project_name, "Silicon_DFT");
  EXPECT_EQ(reopened->default_code, "qe");
  ASSERT_TRUE(reopened->pp_paths.contains("qe"));
  EXPECT_EQ(reopened->pp_paths.at("qe"), "/opt/sssp");
  ASSERT_EQ(reopened->workflows.size(), 1U);
  EXPECT_EQ(reopened->workflows[0], "si_bands");
  ASSERT_EQ(reopened->pipelines.size(), 1U);
  EXPECT_EQ(reopened->pipelines[0], "rdf_analysis.json");

  std::filesystem::remove_all(root);
}

} // namespace
} // namespace correlation::workspace
