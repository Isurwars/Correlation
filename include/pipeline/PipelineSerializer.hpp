/**
 * @file PipelineSerializer.hpp
 * @brief JSON persistence for Correlation `.corr` non-destructive pipeline session files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "pipeline/IModifier.hpp"
#include "pipeline/PipelineEngine.hpp"

#include <cstddef>
#include <expected>
#include <filesystem>
#include <memory>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline {

/**
 * @struct EmbeddedScriptEntry
 * @brief Explicit-trust inline Python modifier source stored in a `.corr` session.
 *        Always loaded with `trusted = false` until the user explicitly confirms execution.
 */
struct EmbeddedScriptEntry {
  std::string name{"Python Script"};
  std::string source;
  std::uint64_t digest_fnv1a64{0U};
  bool trusted{false};

  [[nodiscard]] bool verifyDigest() const noexcept {
    return digest_fnv1a64 != 0U && digest_fnv1a64 == fnv1a64(source);
  }
};

/**
 * @struct PipelineSession
 * @brief Serializable snapshot of a Correlation `.corr` analysis session.
 */
struct PipelineSession {
  int schema_version{1};
  std::string source_path;
  std::size_t frame_index{0U};
  std::vector<std::shared_ptr<IModifier>> modifiers;
  std::vector<EmbeddedScriptEntry> embedded_scripts;
};

/**
 * @class PipelineSerializer
 * @brief Serializes and deserializes PipelineEngine modifier stacks to/from `.corr` JSON files.
 */
class PipelineSerializer {
public:
  /**
   * @brief Serializes a PipelineSession to formatted JSON text.
   */
  [[nodiscard]] static std::string toJson(const PipelineSession &session);

  /**
   * @brief Serializes a PipelineEngine modifier stack and metadata to formatted JSON text.
   */
  [[nodiscard]] static std::string toJson(const PipelineEngine &engine,
                                          std::string_view source_path = {},
                                          std::size_t frame_index = 0U);

  /**
   * @brief Parses a `.corr` JSON document into a PipelineSession.
   * @param[in] json_text UTF-8 JSON document string.
   * @return Parsed PipelineSession on success, or descriptive error message on failure.
   */
  [[nodiscard]] static std::expected<PipelineSession, std::string>
  fromJson(std::string_view json_text);

  /**
   * @brief Writes a PipelineSession to disk as a `.corr` JSON file.
   */
  [[nodiscard]] static std::expected<void, std::string>
  saveToFile(const std::filesystem::path &file_path, const PipelineSession &session);

  /**
   * @brief Writes a PipelineEngine to disk as a `.corr` JSON file.
   */
  [[nodiscard]] static std::expected<void, std::string>
  saveToFile(const std::filesystem::path &file_path, const PipelineEngine &engine,
             std::string_view source_path = {}, std::size_t frame_index = 0U);

  /**
   * @brief Loads and parses a `.corr` session file from disk.
   */
  [[nodiscard]] static std::expected<PipelineSession, std::string>
  loadFromFile(const std::filesystem::path &file_path);
};

} // namespace correlation::pipeline
