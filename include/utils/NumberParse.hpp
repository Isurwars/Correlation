/**
 * @file NumberParse.hpp
 * @brief Portable, locale-independent floating-point token parsing compatible with
 *        macOS deployment targets prior to macOS 26.0 (where libc++ marks
 *        floating-point `std::from_chars` unavailable).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <charconv>
#include <cmath>
#include <concepts>
#include <optional>
#include <string_view>

#if defined(__APPLE__)
#include <array>
#include <cctype>
#include <cerrno>
#include <cstring>
#include <string>
#include <xlocale.h>
#endif

namespace correlation::utils {

#ifdef __APPLE__
namespace detail {

[[nodiscard]] inline bool hasLeadingWhitespace(std::string_view tok) noexcept {
  return !tok.empty() && std::isspace(static_cast<unsigned char>(tok.front())) != 0;
}

[[nodiscard]] inline std::optional<double> parseDoubleApple(std::string_view tok,
                                                            bool require_full_match) {
  if (tok.empty() || hasLeadingWhitespace(tok)) {
    return std::nullopt;
  }

  constexpr std::size_t STACK_CAP = 128U;
  std::array<char, STACK_CAP> stack_buf{};
  std::string heap_buf;
  const char *cstr = nullptr;
  if (tok.size() < STACK_CAP) {
    std::memcpy(stack_buf.data(), tok.data(), tok.size());
    stack_buf[tok.size()] = '\0';
    cstr = stack_buf.data();
  } else {
    heap_buf.assign(tok);
    cstr = heap_buf.c_str();
  }

  errno = 0;
  char *end_ptr = nullptr;
  const double val = ::strtod_l(cstr, &end_ptr, nullptr);
  if (errno != 0 || end_ptr == cstr || !std::isfinite(val)) {
    return std::nullopt;
  }
  if (require_full_match && end_ptr != (cstr + tok.size())) {
    return std::nullopt;
  }
  return val;
}

} // namespace detail
#endif

/**
 * @brief Parses an entire string token as a finite `double` using the C locale.
 *
 * Rejects leading/trailing whitespace, trailing characters, overflow, and `NaN`/`Inf`.
 *
 * @param tok Non-empty token view to parse.
 * @return Parsed finite `double`, or `std::nullopt` on failure.
 */
[[nodiscard]] inline std::optional<double> parseDouble(std::string_view tok) {
#ifdef __APPLE__
  return detail::parseDoubleApple(tok, true);
#else
  double val = 0.0;
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end && std::isfinite(val)) {
    return val;
  }
  return std::nullopt;
#endif
}

/**
 * @brief Parses a leading finite `double` prefix from `text`, returning `fallback` on failure.
 *
 * @param text Input text view.
 * @param fallback Value returned when `text` does not begin with a valid finite number.
 * @return Parsed finite `double` or `fallback`.
 */
[[nodiscard]] inline double parseDoubleOr(std::string_view text, double fallback) {
#ifdef __APPLE__
  return detail::parseDoubleApple(text, false).value_or(fallback);
#else
  double val = fallback;
  const auto [ptr, err] = std::from_chars(text.data(), text.data() + text.size(), val);
  return (err == std::errc{} && ptr != text.data() && std::isfinite(val)) ? val : fallback;
#endif
}

/**
 * @brief Parses an entire string token as an integral value of type `IntT`.
 *
 * Rejects empty tokens, leading/trailing whitespace, trailing characters, and overflow.
 *
 * @tparam IntT Target integral type (excluding `bool`).
 * @param tok Non-empty token view to parse.
 * @return Parsed integer value, or `std::nullopt` on failure.
 */
template <std::integral IntT>
  requires(!std::same_as<IntT, bool>)
[[nodiscard]] inline std::optional<IntT> parseInt(std::string_view tok) noexcept {
  if (tok.empty()) {
    return std::nullopt;
  }
  IntT val{};
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end) {
    return val;
  }
  return std::nullopt;
}

} // namespace correlation::utils
