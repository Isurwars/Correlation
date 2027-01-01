/**
 * @file WorkspaceManager.hpp
 * @brief Folder-based project workspace manager (project.json + structures/, pipelines/,
 *        workflows/, results/) replacing legacy single-file .corr sessions.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <expected>
#include <filesystem>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::workspace {

/**
 * @brief Versioned manifest stored in `<workspace_root>/project.json`.
 */
struct WorkspaceManifest {
  int schema_version{1};
  std::string project_name{"Untitled"};
  std::string active_structure;
  std::string default_code{"vasp"};
  std::map<std::string, std::string> pp_paths;
  std::vector<std::string> structures;
  std::vector<std::string> pipelines;
  std::vector<std::string> workflows;
  std::vector<std::string> results;
};

/**
 * @brief Creates, opens, and updates folder-based Correlation DFT workspaces.
 */
class WorkspaceManager {
public:
  static constexpr std::string_view MANIFEST_FILENAME = "project.json";

  /**
   * @brief Initializes a new workspace directory tree (`structures/`, `pipelines/`,
   *        `workflows/`, `results/`) and writes `project.json`.
   * @param[in] root_dir Target workspace root directory.
   * @param[in] project_name Human-readable project name.
   * @return Populated WorkspaceManifest or error string.
   */
  [[nodiscard]] static std::expected<WorkspaceManifest, std::string>
  create(const std::filesystem::path &root_dir, std::string project_name);

  /**
   * @brief Loads and validates `<root_dir>/project.json`.
   * @param[in] root_dir Existing workspace root directory.
   * @return Parsed WorkspaceManifest or error string.
   */
  [[nodiscard]] static std::expected<WorkspaceManifest, std::string>
  open(const std::filesystem::path &root_dir);

  /**
   * @brief Persists `manifest` to `<root_dir>/project.json`.
   * @param[in] root_dir Workspace root directory.
   * @param[in] manifest Manifest to serialize.
   * @return Empty expected on success or error string.
   */
  [[nodiscard]] static std::expected<void, std::string>
  saveManifest(const std::filesystem::path &root_dir, const WorkspaceManifest &manifest);

  /**
   * @brief Creates `workflows/<workflow_name>/`, registers it in `manifest`, and saves `project.json`.
   * @param[in] root_dir Workspace root directory.
   * @param[in,out] manifest Workspace manifest to update.
   * @param[in] workflow_name Safe directory name for the workflow.
   * @return Full path to the created workflow directory or error string.
   */
  [[nodiscard]] static std::expected<std::filesystem::path, std::string>
  registerWorkflow(const std::filesystem::path &root_dir, WorkspaceManifest &manifest,
                   std::string_view workflow_name);

  /**
   * @brief Writes a pipeline JSON file under `pipelines/<pipeline_name>.json` and updates manifest.
   * @param[in] root_dir Workspace root directory.
   * @param[in,out] manifest Workspace manifest to update.
   * @param[in] pipeline_name Pipeline identifier (without extension).
   * @param[in] json_content Serialized pipeline JSON payload.
   * @return Full path to the saved pipeline JSON file or error string.
   */
  [[nodiscard]] static std::expected<std::filesystem::path, std::string>
  registerPipelineJson(const std::filesystem::path &root_dir, WorkspaceManifest &manifest,
                       std::string_view pipeline_name, std::string_view json_content);

  /**
   * @brief Serializes a WorkspaceManifest into deterministic formatted JSON.
   */
  [[nodiscard]] static std::string serializeManifestJson(const WorkspaceManifest &manifest);

  /**
   * @brief Parses a WorkspaceManifest from JSON text.
   */
  [[nodiscard]] static std::expected<WorkspaceManifest, std::string>
  parseManifestJson(std::string_view json_text);
};

} // namespace correlation::workspace
