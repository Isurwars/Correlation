/**
 * @file TextParse.hpp
 * @brief Shared ASCII text trimming, whitespace splitting, and case-normalization helpers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <algorithm>
#include <cctype>
#include <filesystem>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::utils {

/**
 * @brief Returns a view of `text` with leading and trailing ASCII whitespace removed.
 * @param text Input text view.
 * @return Trimmed view referencing the same underlying buffer.
 */
[[nodiscard]] inline std::string_view trimView(std::string_view text) noexcept {
  while (!text.empty() && std::isspace(static_cast<unsigned char>(text.front())) != 0) {
    text.remove_prefix(1);
  }
  while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back())) != 0) {
    text.remove_suffix(1);
  }
  return text;
}

/**
 * @brief Returns a copy of `text` with leading and trailing ASCII whitespace removed.
 * @param text Input text view.
 * @return Trimmed `std::string`.
 */
[[nodiscard]] inline std::string trimCopy(std::string_view text) {
  return std::string(trimView(text));
}

/**
 * @brief Splits `text` on ASCII whitespace into non-empty string tokens.
 * @param text Input text view.
 * @return Vector of whitespace-delimited tokens.
 */
[[nodiscard]] inline std::vector<std::string> splitWhitespace(std::string_view text) {
  std::vector<std::string> tokens;
  std::istringstream iss{std::string(text)};
  std::string tok;
  while (iss >> tok) {
    tokens.push_back(std::move(tok));
  }
  return tokens;
}

/**
 * @brief Returns an ASCII-lowercased copy of `text`.
 * @param text Input text view.
 * @return Lowercase `std::string`.
 */
[[nodiscard]] inline std::string toLowerCopy(std::string_view text) {
  std::string out(text);
  std::ranges::transform(out, out.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return out;
}

/**
 * @brief Returns the ASCII-lowercased file extension of `path` (including leading dot).
 * @param path Filesystem path.
 * @return Lowercase extension string.
 */
[[nodiscard]] inline std::string lowerExtension(const std::filesystem::path &path) {
  return toLowerCopy(path.extension().string());
}

} // namespace correlation::utils
