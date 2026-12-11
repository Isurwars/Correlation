/**
 * @file ExpressionLexer.cpp
 * @brief Lexical tokenizer for OVITO-compatible per-atom arithmetic expressions.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/detail/ExpressionVMInternal.hpp"

#include <cctype>
#include <cerrno>
#include <cstddef>
#include <cstdlib>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline::expr_detail {

namespace {

[[nodiscard]] bool isIdentStart(char ch_val) noexcept {
  return std::isalpha(static_cast<unsigned char>(ch_val)) != 0 || ch_val == '_';
}

[[nodiscard]] bool isIdentContinue(char ch_val) noexcept {
  return std::isalnum(static_cast<unsigned char>(ch_val)) != 0 || ch_val == '_' || ch_val == '.';
}

[[nodiscard]] Token scanTwoCharOrSingle(std::string_view src, std::size_t &pos) noexcept {
  const std::size_t start = pos;
  const char cur = src[pos];
  const char nxt = (pos + 1U < src.size()) ? src[pos + 1U] : '\0';
  ++pos;

  if (cur == '=' && nxt == '=') {
    ++pos;
    return {.kind = TokenKind::EqEq, .text = src.substr(start, 2U), .pos = start};
  }
  if (cur == '!' && nxt == '=') {
    ++pos;
    return {.kind = TokenKind::BangEq, .text = src.substr(start, 2U), .pos = start};
  }
  if (cur == '<' && nxt == '=') {
    ++pos;
    return {.kind = TokenKind::Le, .text = src.substr(start, 2U), .pos = start};
  }
  if (cur == '>' && nxt == '=') {
    ++pos;
    return {.kind = TokenKind::Ge, .text = src.substr(start, 2U), .pos = start};
  }
  if (cur == '&' && nxt == '&') {
    ++pos;
    return {.kind = TokenKind::AndAnd, .text = src.substr(start, 2U), .pos = start};
  }
  if (cur == '|' && nxt == '|') {
    ++pos;
    return {.kind = TokenKind::OrOr, .text = src.substr(start, 2U), .pos = start};
  }

  const auto single = [&](TokenKind kind) {
    return Token{.kind = kind, .text = src.substr(start, 1U), .pos = start};
  };
  switch (cur) {
  case '(':
    return single(TokenKind::LParen);
  case ')':
    return single(TokenKind::RParen);
  case ',':
    return single(TokenKind::Comma);
  case '?':
    return single(TokenKind::Question);
  case ':':
    return single(TokenKind::Colon);
  case '+':
    return single(TokenKind::Plus);
  case '-':
    return single(TokenKind::Minus);
  case '*':
    return single(TokenKind::Star);
  case '/':
    return single(TokenKind::Slash);
  case '%':
    return single(TokenKind::Percent);
  case '^':
    return single(TokenKind::Caret);
  case '!':
    return single(TokenKind::Bang);
  case '<':
    return single(TokenKind::Lt);
  case '>':
    return single(TokenKind::Gt);
  default:
    return single(TokenKind::Invalid);
  }
}

[[nodiscard]] bool parseNumberPrefix(std::string_view slice, double &out_val,
                                     std::size_t &consumed) {
  std::size_t scan = 0U;
  while (scan < slice.size()) {
    const char chr = slice[scan];
    const bool is_num_char = std::isdigit(static_cast<unsigned char>(chr)) != 0 || chr == '.' ||
                             chr == 'e' || chr == 'E' ||
                             ((chr == '+' || chr == '-') && scan > 0U &&
                              (slice[scan - 1U] == 'e' || slice[scan - 1U] == 'E'));
    if (!is_num_char) {
      break;
    }
    ++scan;
  }
  if (scan == 0U) {
    return false;
  }
  const std::string buf(slice.substr(0U, scan));
  errno = 0;
  char *end_ptr = nullptr;
  const double parsed = std::strtod(buf.c_str(), &end_ptr);
  if (errno != 0 || end_ptr == buf.c_str()) {
    return false;
  }
  out_val = parsed;
  consumed = static_cast<std::size_t>(end_ptr - buf.c_str());
  return true;
}

} // namespace

[[nodiscard]] std::vector<Token> tokenize(std::string_view src) {
  std::vector<Token> tokens;
  std::size_t pos = 0U;
  while (pos < src.size()) {
    if (std::isspace(static_cast<unsigned char>(src[pos])) != 0) {
      ++pos;
      continue;
    }
    const std::size_t start = pos;
    const char cur = src[pos];
    if (std::isdigit(static_cast<unsigned char>(cur)) != 0 ||
        (cur == '.' && pos + 1U < src.size() &&
         std::isdigit(static_cast<unsigned char>(src[pos + 1U])) != 0)) {
      double val = 0.0;
      std::size_t len = 0U;
      if (!parseNumberPrefix(src.substr(pos), val, len)) {
        tokens.push_back({.kind = TokenKind::Invalid, .text = src.substr(start, 1U), .pos = start});
        ++pos;
      } else {
        pos += len;
        tokens.push_back({.kind = TokenKind::Number,
                          .text = src.substr(start, len),
                          .num_value = val,
                          .pos = start});
      }
      continue;
    }
    if (isIdentStart(cur)) {
      while (pos < src.size() && isIdentContinue(src[pos])) {
        ++pos;
      }
      tokens.push_back(
          {.kind = TokenKind::Ident, .text = src.substr(start, pos - start), .pos = start});
      continue;
    }
    tokens.push_back(scanTwoCharOrSingle(src, pos));
  }
  tokens.push_back({.kind = TokenKind::End, .text = {}, .pos = src.size()});
  return tokens;
}

} // namespace correlation::pipeline::expr_detail
