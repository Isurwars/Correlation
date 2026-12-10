/**
 * @file ExpressionVMInternal.hpp
 * @brief Internal token and shunting-yard parser declarations for ExpressionVM.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "pipeline/ExpressionVM.hpp"

#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline::expr_detail {

enum class TokenKind : std::uint8_t {
  End = 0,
  Number,
  Ident,
  LParen,
  RParen,
  Comma,
  Question,
  Colon,
  Plus,
  Minus,
  Star,
  Slash,
  Percent,
  Caret,
  Bang,
  EqEq,
  BangEq,
  Lt,
  Le,
  Gt,
  Ge,
  AndAnd,
  OrOr,
  Invalid,
};

struct Token {
  TokenKind kind{TokenKind::End};
  std::string_view text;
  double num_value{0.0};
  std::size_t pos{0U};
};

[[nodiscard]] std::vector<Token> tokenize(std::string_view src);

[[nodiscard]] std::optional<std::string> parseShuntingYard(const std::vector<Token> &tokens,
                                                           std::vector<ExprInstruction> &code,
                                                           std::vector<std::string> &vars);

} // namespace correlation::pipeline::expr_detail
