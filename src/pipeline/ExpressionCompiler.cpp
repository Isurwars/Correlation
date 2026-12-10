/**
 * @file ExpressionCompiler.cpp
 * @brief Shunting-yard bytecode compiler and builtin table for ExpressionVM.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/ExpressionVM.hpp"
#include "pipeline/detail/ExpressionVMInternal.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline {

namespace expr_detail {

namespace {

struct BuiltinSpec {
  std::string_view name;
  ExprBuiltinFunc func;
  std::uint8_t arity;
};

[[nodiscard]] std::optional<BuiltinSpec> lookupBuiltin(std::string_view name) noexcept {
  constexpr std::array<BuiltinSpec, 19> K_BUILTINS{{
      {.name = "abs", .func = ExprBuiltinFunc::Abs, .arity = 1U},
      {.name = "sqrt", .func = ExprBuiltinFunc::Sqrt, .arity = 1U},
      {.name = "sin", .func = ExprBuiltinFunc::Sin, .arity = 1U},
      {.name = "cos", .func = ExprBuiltinFunc::Cos, .arity = 1U},
      {.name = "tan", .func = ExprBuiltinFunc::Tan, .arity = 1U},
      {.name = "asin", .func = ExprBuiltinFunc::Asin, .arity = 1U},
      {.name = "acos", .func = ExprBuiltinFunc::Acos, .arity = 1U},
      {.name = "atan", .func = ExprBuiltinFunc::Atan, .arity = 1U},
      {.name = "exp", .func = ExprBuiltinFunc::Exp, .arity = 1U},
      {.name = "log", .func = ExprBuiltinFunc::Log, .arity = 1U},
      {.name = "log10", .func = ExprBuiltinFunc::Log10, .arity = 1U},
      {.name = "floor", .func = ExprBuiltinFunc::Floor, .arity = 1U},
      {.name = "ceil", .func = ExprBuiltinFunc::Ceil, .arity = 1U},
      {.name = "round", .func = ExprBuiltinFunc::Round, .arity = 1U},
      {.name = "atan2", .func = ExprBuiltinFunc::Atan2, .arity = 2U},
      {.name = "min", .func = ExprBuiltinFunc::Min, .arity = 2U},
      {.name = "max", .func = ExprBuiltinFunc::Max, .arity = 2U},
      {.name = "hypot", .func = ExprBuiltinFunc::Hypot, .arity = 2U},
      {.name = "clamp", .func = ExprBuiltinFunc::Clamp, .arity = 3U},
  }};
  for (const auto &spec : K_BUILTINS) {
    if (spec.name == name) {
      return spec;
    }
  }
  return std::nullopt;
}

enum class OpEntryKind : std::uint8_t {
  LParen = 0,
  FuncCall,
  TernaryQuestion,
  TernaryColon,
  UnaryNeg,
  UnaryNot,
  UnaryPlus,
  Binary,
};

struct OpEntry {
  OpEntryKind kind{OpEntryKind::LParen};
  ExprOpCode opcode{ExprOpCode::Add};
  std::uint32_t operand{0U};
  std::uint8_t arity{0U};
  std::uint8_t arg_count{0U};
  int precedence{0};
  bool right_assoc{false};
};

[[nodiscard]] ExprOpCode callOpForArity(std::uint8_t arity) noexcept {
  if (arity == 1U) {
    return ExprOpCode::Call1;
  }
  if (arity == 2U) {
    return ExprOpCode::Call2;
  }
  return ExprOpCode::Call3;
}

void emitOpEntry(const OpEntry &entry, std::vector<ExprInstruction> &code) {
  if (entry.kind == OpEntryKind::UnaryPlus) {
    return;
  }
  if (entry.kind == OpEntryKind::UnaryNeg) {
    code.push_back({.op = ExprOpCode::Neg});
    return;
  }
  if (entry.kind == OpEntryKind::UnaryNot) {
    code.push_back({.op = ExprOpCode::Not});
    return;
  }
  if (entry.kind == OpEntryKind::Binary) {
    code.push_back({.op = entry.opcode});
    return;
  }
  if (entry.kind == OpEntryKind::TernaryColon) {
    code.push_back({.op = ExprOpCode::Select});
    return;
  }
  if (entry.kind == OpEntryKind::FuncCall) {
    code.push_back({.op = callOpForArity(entry.arity), .operand = entry.operand});
  }
}

[[nodiscard]] std::optional<OpEntry> makeBinaryOp(TokenKind kind) noexcept {
  switch (kind) {
  case TokenKind::OrOr:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Or, .precedence = 2};
  case TokenKind::AndAnd:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::And, .precedence = 3};
  case TokenKind::EqEq:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Eq, .precedence = 4};
  case TokenKind::BangEq:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Neq, .precedence = 4};
  case TokenKind::Lt:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Lt, .precedence = 5};
  case TokenKind::Le:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Le, .precedence = 5};
  case TokenKind::Gt:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Gt, .precedence = 5};
  case TokenKind::Ge:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Ge, .precedence = 5};
  case TokenKind::Plus:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Add, .precedence = 6};
  case TokenKind::Minus:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Sub, .precedence = 6};
  case TokenKind::Star:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Mul, .precedence = 7};
  case TokenKind::Slash:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Div, .precedence = 7};
  case TokenKind::Percent:
    return OpEntry{.kind = OpEntryKind::Binary, .opcode = ExprOpCode::Mod, .precedence = 7};
  case TokenKind::Caret:
    return OpEntry{.kind = OpEntryKind::Binary,
                   .opcode = ExprOpCode::Pow,
                   .precedence = 8,
                   .right_assoc = true};
  default:
    return std::nullopt;
  }
}

[[nodiscard]] bool shouldPopOperator(const OpEntry &top, int prec, bool right_assoc) noexcept {
  if (top.kind == OpEntryKind::LParen || top.kind == OpEntryKind::FuncCall ||
      top.kind == OpEntryKind::TernaryQuestion) {
    return false;
  }
  return right_assoc ? (top.precedence > prec) : (top.precedence >= prec);
}

[[nodiscard]] std::uint32_t internVariable(std::vector<std::string> &vars, std::string_view name) {
  for (std::size_t idx = 0U; idx < vars.size(); ++idx) {
    if (vars[idx] == name) {
      return static_cast<std::uint32_t>(idx);
    }
  }
  vars.emplace_back(name);
  return static_cast<std::uint32_t>(vars.size() - 1U);
}

void pushIdentOperand(std::string_view text, std::vector<ExprInstruction> &code,
                      std::vector<std::string> &vars) {
  if (text == "true") {
    code.push_back({.op = ExprOpCode::PushConst, .literal = 1.0});
  } else if (text == "false") {
    code.push_back({.op = ExprOpCode::PushConst, .literal = 0.0});
  } else if (text == "pi" || text == "PI") {
    code.push_back({.op = ExprOpCode::PushConst, .literal = std::numbers::pi});
  } else if (text == "e" || text == "E") {
    code.push_back({.op = ExprOpCode::PushConst, .literal = std::numbers::e});
  } else {
    code.push_back({.op = ExprOpCode::LoadVar, .operand = internVariable(vars, text)});
  }
}

[[nodiscard]] std::optional<std::string> handleRParen(std::vector<OpEntry> &ops,
                                                      std::vector<ExprInstruction> &code) {
  while (!ops.empty() && ops.back().kind != OpEntryKind::LParen &&
         ops.back().kind != OpEntryKind::FuncCall) {
    if (ops.back().kind == OpEntryKind::TernaryQuestion) {
      return "Unmatched '?' before ')'";
    }
    emitOpEntry(ops.back(), code);
    ops.pop_back();
  }
  if (ops.empty()) {
    return "Unmatched ')'";
  }
  const OpEntry open = ops.back();
  ops.pop_back();
  if (open.kind == OpEntryKind::FuncCall) {
    if (open.arg_count != open.arity) {
      return "Incorrect function argument count: expected " + std::to_string(open.arity) +
             ", got " + std::to_string(open.arg_count);
    }
    emitOpEntry(open, code);
  }
  return std::nullopt;
}

[[nodiscard]] std::optional<std::string> handleComma(std::vector<OpEntry> &ops,
                                                     std::vector<ExprInstruction> &code) {
  while (!ops.empty() && ops.back().kind != OpEntryKind::FuncCall) {
    if (ops.back().kind == OpEntryKind::LParen || ops.back().kind == OpEntryKind::TernaryQuestion) {
      return "Unexpected ',' outside function call";
    }
    emitOpEntry(ops.back(), code);
    ops.pop_back();
  }
  if (ops.empty()) {
    return "Unexpected ',' outside function call";
  }
  ++ops.back().arg_count;
  return std::nullopt;
}

[[nodiscard]] std::optional<std::string> handleColon(std::vector<OpEntry> &ops,
                                                     std::vector<ExprInstruction> &code) {
  while (!ops.empty() && ops.back().kind != OpEntryKind::TernaryQuestion) {
    if (ops.back().kind == OpEntryKind::LParen || ops.back().kind == OpEntryKind::FuncCall) {
      return "Unexpected ':' without matching '?'";
    }
    emitOpEntry(ops.back(), code);
    ops.pop_back();
  }
  if (ops.empty()) {
    return "Unexpected ':' without matching '?'";
  }
  ops.back().kind = OpEntryKind::TernaryColon;
  ops.back().precedence = 1;
  ops.back().right_assoc = true;
  return std::nullopt;
}

[[nodiscard]] std::optional<std::string>
handleOperandToken(const std::vector<Token> &tokens, std::size_t &idx, std::vector<OpEntry> &ops,
                   std::vector<ExprInstruction> &code, std::vector<std::string> &vars,
                   bool &expect_operand) {
  const Token &tok = tokens[idx];
  if (tok.kind == TokenKind::Number) {
    code.push_back({.op = ExprOpCode::PushConst, .literal = tok.num_value});
    expect_operand = false;
    return std::nullopt;
  }
  if (tok.kind == TokenKind::Ident) {
    if (idx + 1U < tokens.size() && tokens[idx + 1U].kind == TokenKind::LParen) {
      const auto spec = lookupBuiltin(tok.text);
      if (!spec.has_value()) {
        return "Unknown function '" + std::string(tok.text) + "'";
      }
      ops.push_back({.kind = OpEntryKind::FuncCall,
                     .operand = static_cast<std::uint32_t>(spec->func),
                     .arity = spec->arity,
                     .arg_count = 1U});
      ++idx;
      return std::nullopt;
    }
    pushIdentOperand(tok.text, code, vars);
    expect_operand = false;
    return std::nullopt;
  }
  if (tok.kind == TokenKind::LParen) {
    ops.push_back({.kind = OpEntryKind::LParen});
    return std::nullopt;
  }
  if (tok.kind == TokenKind::Minus) {
    ops.push_back({.kind = OpEntryKind::UnaryNeg, .precedence = 9, .right_assoc = true});
    return std::nullopt;
  }
  if (tok.kind == TokenKind::Bang) {
    ops.push_back({.kind = OpEntryKind::UnaryNot, .precedence = 9, .right_assoc = true});
    return std::nullopt;
  }
  if (tok.kind == TokenKind::Plus) {
    ops.push_back({.kind = OpEntryKind::UnaryPlus, .precedence = 9, .right_assoc = true});
    return std::nullopt;
  }
  return "Unexpected token '" + std::string(tok.text) + "' at position " + std::to_string(tok.pos);
}

[[nodiscard]] std::optional<std::string> handleOperatorToken(const Token &tok,
                                                             std::vector<OpEntry> &ops,
                                                             std::vector<ExprInstruction> &code,
                                                             bool &expect_operand) {
  if (tok.kind == TokenKind::RParen) {
    return handleRParen(ops, code);
  }
  if (tok.kind == TokenKind::Comma) {
    expect_operand = true;
    return handleComma(ops, code);
  }
  if (tok.kind == TokenKind::Question) {
    while (!ops.empty() && shouldPopOperator(ops.back(), 1, true)) {
      emitOpEntry(ops.back(), code);
      ops.pop_back();
    }
    ops.push_back({.kind = OpEntryKind::TernaryQuestion, .precedence = 1, .right_assoc = true});
    expect_operand = true;
    return std::nullopt;
  }
  if (tok.kind == TokenKind::Colon) {
    expect_operand = true;
    return handleColon(ops, code);
  }
  if (const auto bin = makeBinaryOp(tok.kind); bin.has_value()) {
    while (!ops.empty() && shouldPopOperator(ops.back(), bin->precedence, bin->right_assoc)) {
      emitOpEntry(ops.back(), code);
      ops.pop_back();
    }
    ops.push_back(*bin);
    expect_operand = true;
    return std::nullopt;
  }
  return "Unexpected token '" + std::string(tok.text) + "' at position " + std::to_string(tok.pos);
}

} // namespace

[[nodiscard]] std::optional<std::string> parseShuntingYard(const std::vector<Token> &tokens,
                                                           std::vector<ExprInstruction> &code,
                                                           std::vector<std::string> &vars) {
  std::vector<OpEntry> ops;
  bool expect_operand = true;

  for (std::size_t idx = 0U; idx < tokens.size(); ++idx) {
    if (tokens[idx].kind == TokenKind::End) {
      break;
    }
    auto err = expect_operand ? handleOperandToken(tokens, idx, ops, code, vars, expect_operand)
                              : handleOperatorToken(tokens[idx], ops, code, expect_operand);
    if (err.has_value()) {
      return err;
    }
  }

  if (expect_operand) {
    return "Incomplete expression: expected operand";
  }
  while (!ops.empty()) {
    if (ops.back().kind == OpEntryKind::LParen || ops.back().kind == OpEntryKind::FuncCall) {
      return "Unclosed '('";
    }
    if (ops.back().kind == OpEntryKind::TernaryQuestion) {
      return "Unmatched '?' without ':'";
    }
    emitOpEntry(ops.back(), code);
    ops.pop_back();
  }
  return std::nullopt;
}

} // namespace expr_detail

using expr_detail::parseShuntingYard;
using expr_detail::tokenize;

std::expected<CompiledExpression, std::string> ExpressionVM::compile(std::string_view expression) {
  CompiledExpression compiled;
  compiled.source_ = std::string(expression);
  const auto tokens = tokenize(expression);
  if (auto err = parseShuntingYard(tokens, compiled.instructions_, compiled.variables_);
      err.has_value()) {
    return std::unexpected(*err);
  }
  return compiled;
}

} // namespace correlation::pipeline
