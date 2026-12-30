/**
 * @file LineScanner.hpp
 * @brief Zero-copy MappedFile-backed line and token scanner for text calculation parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/MappedFile.hpp"
#include "utils/NumberParse.hpp"

#include <charconv>
#include <cstddef>
#include <filesystem>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers::detail {

/**
 * @brief Trims leading and trailing ASCII whitespace (`' '`, `'\t'`, `'\r'`, `'\n'`).
 */
[[nodiscard]] inline std::string_view trimView(std::string_view sv) noexcept {
  while (!sv.empty() &&
         (sv.front() == ' ' || sv.front() == '\t' || sv.front() == '\r' || sv.front() == '\n')) {
    sv.remove_prefix(1);
  }
  while (!sv.empty() &&
         (sv.back() == ' ' || sv.back() == '\t' || sv.back() == '\r' || sv.back() == '\n')) {
    sv.remove_suffix(1);
  }
  return sv;
}

/**
 * @brief Advances past leading spaces/tabs and returns the next whitespace-delimited token.
 */
[[nodiscard]] inline std::string_view nextToken(std::string_view &sv) noexcept {
  while (!sv.empty() && (sv.front() == ' ' || sv.front() == '\t' || sv.front() == '\r')) {
    sv.remove_prefix(1);
  }
  if (sv.empty()) {
    return {};
  }
  size_t end = 0U;
  while (end < sv.size() && sv[end] != ' ' && sv[end] != '\t' && sv[end] != '\r') {
    ++end;
  }
  const std::string_view tok = sv.substr(0U, end);
  sv.remove_prefix(end);
  return tok;
}

/**
 * @brief Splits `line` into non-empty whitespace-delimited `std::string_view` tokens.
 */
inline void splitTokens(std::string_view line, std::vector<std::string_view> &out) {
  out.clear();
  while (true) {
    const std::string_view tok = nextToken(line);
    if (tok.empty()) {
      break;
    }
    out.push_back(tok);
  }
}

/**
 * @brief Parses an exact integer token using `std::from_chars`.
 */
[[nodiscard]] inline std::optional<int> parseInt(std::string_view tok) noexcept {
  if (tok.empty()) {
    return std::nullopt;
  }
  int val = 0;
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end) {
    return val;
  }
  return std::nullopt;
}

/**
 * @brief Parses an exact finite double token using locale-independent `utils::parseDouble`.
 */
[[nodiscard]] inline std::optional<double> parseDouble(std::string_view tok) {
  return utils::parseDouble(tok);
}

/**
 * @brief Single-pass memory-mapped line scanner over a text file.
 */
class LineScanner {
public:
  /**
   * @brief Opens and memory-maps `path`.
   * @throws std::runtime_error if mapping fails.
   */
  explicit LineScanner(const std::filesystem::path &path, bool enforce_size_limit = true)
      : mapped_(std::in_place, path.string(), enforce_size_limit), data_(mapped_->data()),
        size_(mapped_->size()) {}

  /**
   * @brief Constructs a scanner over an in-memory buffer (useful for fuzzing/unit tests).
   */
  explicit LineScanner(std::string_view buffer) noexcept
      : data_(buffer.data()), size_(buffer.size()) {}

  [[nodiscard]] bool eof() const noexcept { return pos_ >= size_; }
  [[nodiscard]] size_t offset() const noexcept { return pos_; }
  [[nodiscard]] size_t size() const noexcept { return size_; }

  /**
   * @brief Reads the next line (without trailing `\r`/`\n`) into `line`.
   * @return True if a line was read, false at EOF.
   */
  [[nodiscard]] bool nextLine(std::string_view &line) noexcept {
    if (pos_ >= size_) {
      line = {};
      return false;
    }
    const size_t start = pos_;
    while (pos_ < size_ && data_[pos_] != '\n') {
      ++pos_;
    }
    size_t len = pos_ - start;
    if (pos_ < size_ && data_[pos_] == '\n') {
      ++pos_;
    }
    if (len > 0U && data_[start + len - 1U] == '\r') {
      --len;
    }
    line = std::string_view(data_ + start, len);
    return true;
  }

  /**
   * @brief Seeks back to a previously saved byte offset.
   */
  void seek(size_t new_pos) noexcept { pos_ = new_pos <= size_ ? new_pos : size_; }

private:
  std::optional<core::MappedFile> mapped_;
  const char *data_{nullptr};
  size_t size_{0U};
  size_t pos_{0U};
};

} // namespace correlation::results::parsers::detail
