/**
 * @file WorkspaceManager.cpp
 * @brief Implementation of folder-based workspace manager and project.json serialization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "workspace/WorkspaceManager.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <cctype>
#include <format>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>

namespace correlation::workspace {

namespace {

[[nodiscard]] std::string escapeJson(std::string_view raw) {
  std::string out;
  out.reserve(raw.size());
  for (const char chr : raw) {
    if (chr == '"' || chr == '\\') {
      out.push_back('\\');
      out.push_back(chr);
    } else if (chr == '\n') {
      out.append("\\n");
    } else {
      out.push_back(chr);
    }
  }
  return out;
}

[[nodiscard]] bool isSafeItemName(std::string_view name) noexcept {
  if (name.empty() || name == "." || name == ".." || name.contains("..")) {
    return false;
  }
  if (name.front() == '.' || name.back() == '.') {
    return false;
  }
  return std::ranges::all_of(name, [](unsigned char chr) {
    return std::isalnum(chr) != 0 || chr == '_' || chr == '-' || chr == '.';
  });
}

void writeStringArray(std::ostringstream &out, std::string_view key,
                      const std::vector<std::string> &items, bool trailing_comma) {
  out << std::format("  \"{}\": [", key);
  for (std::size_t idx = 0U; idx < items.size(); ++idx) {
    if (idx > 0U) {
      out << ", ";
    }
    out << std::format("\"{}\"", escapeJson(items[idx]));
  }
  out << (trailing_comma ? "],\n" : "]\n");
}

void writeStringMap(std::ostringstream &out, std::string_view key,
                    const std::map<std::string, std::string> &entries, bool trailing_comma) {
  out << std::format("  \"{}\": {{", key);
  std::size_t idx = 0U;
  for (const auto &[map_key, map_val] : entries) {
    if (idx++ > 0U) {
      out << ", ";
    }
    out << std::format(R"("{}": "{}")", escapeJson(map_key), escapeJson(map_val));
  }
  out << (trailing_comma ? "},\n" : "}\n");
}

[[nodiscard]] std::optional<std::string> extractQuotedField(std::string_view json,
                                                            std::string_view key) {
  const std::string needle = std::format("\"{}\"", key);
  const std::size_t pos = json.find(needle);
  if (pos == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t colon = json.find(':', pos + needle.size());
  if (colon == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t open_q = json.find('"', colon + 1U);
  if (open_q == std::string_view::npos) {
    return std::nullopt;
  }
  std::string value;
  for (std::size_t idx = open_q + 1U; idx < json.size(); ++idx) {
    if (json[idx] == '\\' && idx + 1U < json.size()) {
      value.push_back(json[++idx]);
      continue;
    }
    if (json[idx] == '"') {
      return value;
    }
    value.push_back(json[idx]);
  }
  return std::nullopt;
}

[[nodiscard]] std::vector<std::string> extractStringArray(std::string_view json,
                                                          std::string_view key) {
  std::vector<std::string> result;
  const std::string needle = std::format("\"{}\"", key);
  const std::size_t pos = json.find(needle);
  if (pos == std::string_view::npos) {
    return result;
  }
  const std::size_t open_b = json.find('[', pos + needle.size());
  const std::size_t close_b = (open_b != std::string_view::npos) ? json.find(']', open_b + 1U)
                                                                 : std::string_view::npos;
  if (open_b == std::string_view::npos || close_b == std::string_view::npos) {
    return result;
  }
  const std::string_view body = json.substr(open_b + 1U, close_b - open_b - 1U);
  std::size_t cursor = 0U;
  while (cursor < body.size()) {
    const std::size_t open_q = body.find('"', cursor);
    if (open_q == std::string_view::npos) {
      break;
    }
    std::string item;
    std::size_t idx = open_q + 1U;
    for (; idx < body.size(); ++idx) {
      if (body[idx] == '\\' && idx + 1U < body.size()) {
        item.push_back(body[++idx]);
        continue;
      }
      if (body[idx] == '"') {
        break;
      }
      item.push_back(body[idx]);
    }
    result.push_back(std::move(item));
    cursor = idx + 1U;
  }
  return result;
}

[[nodiscard]] std::map<std::string, std::string> extractStringMap(std::string_view json,
                                                                  std::string_view key) {
  std::map<std::string, std::string> result;
  const std::string needle = std::format("\"{}\"", key);
  const std::size_t pos = json.find(needle);
  if (pos == std::string_view::npos) {
    return result;
  }
  const std::size_t open_b = json.find('{', pos + needle.size());
  const std::size_t close_b = (open_b != std::string_view::npos) ? json.find('}', open_b + 1U)
                                                                 : std::string_view::npos;
  if (open_b == std::string_view::npos || close_b == std::string_view::npos) {
    return result;
  }
  const std::string_view body = json.substr(open_b + 1U, close_b - open_b - 1U);
  std::size_t cursor = 0U;
  while (cursor < body.size()) {
    const std::size_t k_open = body.find('"', cursor);
    if (k_open == std::string_view::npos) {
      break;
    }
    const std::size_t k_close = body.find('"', k_open + 1U);
    if (k_close == std::string_view::npos) {
      break;
    }
    const std::size_t v_open = body.find('"', k_close + 1U);
    if (v_open == std::string_view::npos) {
      break;
    }
    const std::size_t v_close = body.find('"', v_open + 1U);
    if (v_close == std::string_view::npos) {
      break;
    }
    result.emplace(std::string(body.substr(k_open + 1U, k_close - k_open - 1U)),
                   std::string(body.substr(v_open + 1U, v_close - v_open - 1U)));
    cursor = v_close + 1U;
  }
  return result;
}

void appendUnique(std::vector<std::string> &vec, const std::string &item) {
  if (std::ranges::find(vec, item) == vec.end()) {
    vec.push_back(item);
  }
}

} // namespace

std::string WorkspaceManager::serializeManifestJson(const WorkspaceManifest &manifest) {
  std::ostringstream out;
  out << "{\n"
      << std::format("  \"schema_version\": {},\n", manifest.schema_version)
      << std::format("  \"project_name\": \"{}\",\n", escapeJson(manifest.project_name))
      << std::format("  \"active_structure\": \"{}\",\n", escapeJson(manifest.active_structure))
      << std::format("  \"default_code\": \"{}\",\n", escapeJson(manifest.default_code));
  writeStringMap(out, "pp_paths", manifest.pp_paths, true);
  writeStringArray(out, "structures", manifest.structures, true);
  writeStringArray(out, "pipelines", manifest.pipelines, true);
  writeStringArray(out, "workflows", manifest.workflows, true);
  writeStringArray(out, "results", manifest.results, false);
  out << "}\n";
  return out.str();
}

std::expected<WorkspaceManifest, std::string>
WorkspaceManager::parseManifestJson(std::string_view json_text) {
  if (!json_text.contains("\"project_name\"")) {
    return std::unexpected("WorkspaceManager: invalid project.json (missing project_name).");
  }
  WorkspaceManifest manifest{};
  if (const std::size_t ver_pos = json_text.find("\"schema_version\"");
      ver_pos != std::string_view::npos) {
    if (const std::size_t colon = json_text.find(':', ver_pos);
        colon != std::string_view::npos) {
      std::size_t start = colon + 1U;
      while (start < json_text.size() && std::isspace(static_cast<unsigned char>(json_text[start])) != 0) {
        ++start;
      }
      std::size_t stop = start;
      while (stop < json_text.size() && std::isdigit(static_cast<unsigned char>(json_text[stop])) != 0) {
        ++stop;
      }
      if (const auto ver = utils::parseInt<int>(json_text.substr(start, stop - start))) {
        manifest.schema_version = *ver;
      }
    }
  }
  if (const auto name = extractQuotedField(json_text, "project_name")) {
    manifest.project_name = *name;
  }
  if (const auto active = extractQuotedField(json_text, "active_structure")) {
    manifest.active_structure = *active;
  }
  if (const auto code = extractQuotedField(json_text, "default_code")) {
    manifest.default_code = *code;
  }
  manifest.pp_paths = extractStringMap(json_text, "pp_paths");
  manifest.structures = extractStringArray(json_text, "structures");
  manifest.pipelines = extractStringArray(json_text, "pipelines");
  manifest.workflows = extractStringArray(json_text, "workflows");
  manifest.results = extractStringArray(json_text, "results");
  return manifest;
}

std::expected<WorkspaceManifest, std::string>
WorkspaceManager::create(const std::filesystem::path &root_dir, std::string project_name) {
  std::error_code err_code;
  for (const auto *sub : {"structures", "pipelines", "workflows", "results"}) {
    std::filesystem::create_directories(root_dir / sub, err_code);
    if (err_code) {
      return std::unexpected("WorkspaceManager::create: failed creating subdirectory: " +
                             err_code.message());
    }
  }
  WorkspaceManifest manifest{};
  manifest.project_name = project_name.empty() ? "Untitled" : std::move(project_name);
  if (const auto saved = saveManifest(root_dir, manifest); !saved) {
    return std::unexpected(saved.error());
  }
  return manifest;
}

std::expected<WorkspaceManifest, std::string>
WorkspaceManager::open(const std::filesystem::path &root_dir) {
  constexpr std::uintmax_t MAX_MANIFEST_BYTES = 4ULL * 1024ULL * 1024ULL;
  const auto manifest_path = root_dir / MANIFEST_FILENAME;
  std::error_code err_code;
  const auto sym_status = std::filesystem::symlink_status(manifest_path, err_code);
  if (err_code || std::filesystem::is_symlink(sym_status) ||
      !std::filesystem::is_regular_file(sym_status)) {
    return std::unexpected("WorkspaceManager::open: manifest must be a regular non-symlink file: " +
                           manifest_path.string());
  }
  const auto file_bytes = std::filesystem::file_size(manifest_path, err_code);
  if (err_code || file_bytes > MAX_MANIFEST_BYTES) {
    return std::unexpected("WorkspaceManager::open: manifest size exceeds 4 MiB safety limit: " +
                           manifest_path.string());
  }
  std::ifstream input(manifest_path, std::ios::binary);
  if (!input.is_open()) {
    return std::unexpected("WorkspaceManager::open: failed to open " + manifest_path.string());
  }
  std::string content(static_cast<std::size_t>(file_bytes), '\0');
  if (file_bytes > 0U && !input.read(content.data(), static_cast<std::streamsize>(file_bytes))) {
    return std::unexpected("WorkspaceManager::open: failed reading " + manifest_path.string());
  }
  return parseManifestJson(content);
}

std::expected<void, std::string>
WorkspaceManager::saveManifest(const std::filesystem::path &root_dir,
                               const WorkspaceManifest &manifest) {
  const auto manifest_path = root_dir / MANIFEST_FILENAME;
  std::ofstream out(manifest_path);
  if (!out.is_open()) {
    return std::unexpected("WorkspaceManager::saveManifest: failed to write " +
                           manifest_path.string());
  }
  out << serializeManifestJson(manifest);
  return {};
}

std::expected<std::filesystem::path, std::string>
WorkspaceManager::registerWorkflow(const std::filesystem::path &root_dir,
                                   WorkspaceManifest &manifest, std::string_view workflow_name) {
  if (!isSafeItemName(workflow_name)) {
    return std::unexpected("WorkspaceManager::registerWorkflow: invalid workflow name.");
  }
  auto wf_dir = root_dir / "workflows" / std::string(workflow_name);
  std::error_code err_code;
  std::filesystem::create_directories(wf_dir, err_code);
  if (err_code) {
    return std::unexpected("WorkspaceManager::registerWorkflow: " + err_code.message());
  }
  appendUnique(manifest.workflows, std::string(workflow_name));
  if (const auto saved = saveManifest(root_dir, manifest); !saved) {
    return std::unexpected(saved.error());
  }
  return wf_dir;
}

std::expected<std::filesystem::path, std::string>
WorkspaceManager::registerPipelineJson(const std::filesystem::path &root_dir,
                                       WorkspaceManifest &manifest, std::string_view pipeline_name,
                                       std::string_view json_content) {
  if (!isSafeItemName(pipeline_name)) {
    return std::unexpected("WorkspaceManager::registerPipelineJson: invalid pipeline name.");
  }
  const auto pipe_dir = root_dir / "pipelines";
  std::error_code err_code;
  std::filesystem::create_directories(pipe_dir, err_code);
  const std::string filename = std::string(pipeline_name) + ".json";
  auto pipe_path = pipe_dir / filename;
  std::ofstream out(pipe_path);
  if (!out.is_open()) {
    return std::unexpected("WorkspaceManager::registerPipelineJson: failed to write " +
                           pipe_path.string());
  }
  out << json_content;
  appendUnique(manifest.pipelines, filename);
  if (const auto saved = saveManifest(root_dir, manifest); !saved) {
    return std::unexpected(saved.error());
  }
  return pipe_path;
}

} // namespace correlation::workspace
