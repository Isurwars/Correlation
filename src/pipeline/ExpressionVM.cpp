/**
 * @file ExpressionVM.cpp
 * @brief Recursive-descent expression compiler and TBB-parallel stack bytecode VM.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/ExpressionVM.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <numbers>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline {

namespace {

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
      const char *begin_ptr = src.data() + pos;
      const char *end_ptr = src.data() + src.size();
      const auto [ptr, ec] = std::from_chars(begin_ptr, end_ptr, val);
      if (ec != std::errc{}) {
        tokens.push_back({.kind = TokenKind::Invalid, .text = src.substr(start, 1U), .pos = start});
        ++pos;
      } else {
        const auto len = static_cast<std::size_t>(ptr - begin_ptr);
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

enum class VarSourceKind : std::uint8_t {
  Constant = 0,
  PosX,
  PosY,
  PosZ,
  RedPosX,
  RedPosY,
  RedPosZ,
  VelX,
  VelY,
  VelZ,
  ParticleIndex,
  ParticleType,
  PropFloat32,
  PropFloat64,
  PropInt32,
  PropUInt8,
};

struct BoundVariable {
  VarSourceKind kind{VarSourceKind::Constant};
  double constant_val{0.0};
  const core::PropertyColumn *column{nullptr};
  std::size_t comp_idx{0U};
  std::size_t comp_count{1U};
};

[[nodiscard]] std::optional<std::size_t> parseComponentSuffix(std::string_view suffix) noexcept {
  if (suffix == "X" || suffix == "x" || suffix == "0") {
    return 0U;
  }
  if (suffix == "Y" || suffix == "y" || suffix == "1") {
    return 1U;
  }
  if (suffix == "Z" || suffix == "z" || suffix == "2") {
    return 2U;
  }
  if (suffix == "W" || suffix == "w" || suffix == "3") {
    return 3U;
  }
  std::size_t parsed = 0U;
  const auto [ptr, ec] = std::from_chars(suffix.data(), suffix.data() + suffix.size(), parsed);
  if (ec == std::errc{} && ptr == suffix.data() + suffix.size()) {
    return parsed;
  }
  return std::nullopt;
}

[[nodiscard]] BoundVariable bindPropertyColumn(const core::PropertyColumn *col,
                                               std::size_t comp_idx) noexcept {
  if (col == nullptr || comp_idx >= col->componentCount()) {
    return {};
  }
  BoundVariable bound;
  bound.column = col;
  bound.comp_idx = comp_idx;
  bound.comp_count = col->componentCount();
  switch (col->type()) {
  case core::PropertyType::Float32:
  case core::PropertyType::Vec3f:
  case core::PropertyType::Quat4f:
  case core::PropertyType::SymTensor6f:
    bound.kind = VarSourceKind::PropFloat32;
    break;
  case core::PropertyType::Float64:
    bound.kind = VarSourceKind::PropFloat64;
    break;
  case core::PropertyType::Int32:
    bound.kind = VarSourceKind::PropInt32;
    break;
  case core::PropertyType::UInt8:
    bound.kind = VarSourceKind::PropUInt8;
    break;
  }
  return bound;
}

[[nodiscard]] BoundVariable bindVariable(std::string_view name, const core::Cell &cell,
                                         std::size_t frame_index) {
  if (name == "Position.X") {
    return {.kind = VarSourceKind::PosX};
  }
  if (name == "Position.Y") {
    return {.kind = VarSourceKind::PosY};
  }
  if (name == "Position.Z") {
    return {.kind = VarSourceKind::PosZ};
  }
  if (name == "ReducedPosition.X") {
    return {.kind = VarSourceKind::RedPosX};
  }
  if (name == "ReducedPosition.Y") {
    return {.kind = VarSourceKind::RedPosY};
  }
  if (name == "ReducedPosition.Z") {
    return {.kind = VarSourceKind::RedPosZ};
  }
  if (name == "Velocity.X") {
    return {.kind = VarSourceKind::VelX};
  }
  if (name == "Velocity.Y") {
    return {.kind = VarSourceKind::VelY};
  }
  if (name == "Velocity.Z") {
    return {.kind = VarSourceKind::VelZ};
  }
  if (name == "ParticleIndex") {
    return {.kind = VarSourceKind::ParticleIndex};
  }
  if (name == "ParticleType") {
    return {.kind = VarSourceKind::ParticleType};
  }
  if (name == "N") {
    return {.kind = VarSourceKind::Constant, .constant_val = static_cast<double>(cell.atomCount())};
  }
  if (name == "Frame") {
    return {.kind = VarSourceKind::Constant, .constant_val = static_cast<double>(frame_index)};
  }
  if (name == "CellVolume") {
    return {.kind = VarSourceKind::Constant, .constant_val = static_cast<double>(cell.volume())};
  }

  const auto &props = cell.properties();
  if (const auto *direct = props.find(name); direct != nullptr) {
    return bindPropertyColumn(direct, 0U);
  }
  if (const std::size_t dot_pos = name.rfind('.'); dot_pos != std::string_view::npos) {
    const std::string_view base = name.substr(0U, dot_pos);
    const std::string_view suffix = name.substr(dot_pos + 1U);
    if (const auto comp = parseComponentSuffix(suffix); comp.has_value()) {
      if (const auto *col = props.find(base); col != nullptr) {
        return bindPropertyColumn(col, *comp);
      }
    }
  }
  return {};
}

[[nodiscard]] double loadBoundVar(const BoundVariable &var, const core::Cell &cell,
                                  std::size_t atom_idx) noexcept {
  const auto &atoms = cell.atoms();
  switch (var.kind) {
  case VarSourceKind::Constant:
    return var.constant_val;
  case VarSourceKind::PosX:
    return static_cast<double>(atoms[atom_idx].position().x());
  case VarSourceKind::PosY:
    return static_cast<double>(atoms[atom_idx].position().y());
  case VarSourceKind::PosZ:
    return static_cast<double>(atoms[atom_idx].position().z());
  case VarSourceKind::RedPosX:
    return static_cast<double>((cell.inverseLatticeVectors() * atoms[atom_idx].position()).x());
  case VarSourceKind::RedPosY:
    return static_cast<double>((cell.inverseLatticeVectors() * atoms[atom_idx].position()).y());
  case VarSourceKind::RedPosZ:
    return static_cast<double>((cell.inverseLatticeVectors() * atoms[atom_idx].position()).z());
  case VarSourceKind::VelX:
    return static_cast<double>(cell.atomVelocity(atom_idx).x());
  case VarSourceKind::VelY:
    return static_cast<double>(cell.atomVelocity(atom_idx).y());
  case VarSourceKind::VelZ:
    return static_cast<double>(cell.atomVelocity(atom_idx).z());
  case VarSourceKind::ParticleIndex:
    return static_cast<double>(atom_idx);
  case VarSourceKind::ParticleType:
    return static_cast<double>(atoms[atom_idx].element().id.value);
  case VarSourceKind::PropFloat32:
    return static_cast<double>(var.column->asFloat32()[(atom_idx * var.comp_count) + var.comp_idx]);
  case VarSourceKind::PropFloat64:
    return var.column->asFloat64()[(atom_idx * var.comp_count) + var.comp_idx];
  case VarSourceKind::PropInt32:
    return static_cast<double>(var.column->asInt32()[(atom_idx * var.comp_count) + var.comp_idx]);
  case VarSourceKind::PropUInt8:
    return static_cast<double>(var.column->asUInt8()[(atom_idx * var.comp_count) + var.comp_idx]);
  }
  return 0.0;
}

[[nodiscard]] double evalUnaryFunc(ExprBuiltinFunc func, double val) noexcept {
  switch (func) {
  case ExprBuiltinFunc::Abs:
    return std::abs(val);
  case ExprBuiltinFunc::Sqrt:
    return (val >= 0.0) ? std::sqrt(val) : 0.0;
  case ExprBuiltinFunc::Sin:
    return std::sin(val);
  case ExprBuiltinFunc::Cos:
    return std::cos(val);
  case ExprBuiltinFunc::Tan:
    return std::tan(val);
  case ExprBuiltinFunc::Asin:
    return std::asin(std::clamp(val, -1.0, 1.0));
  case ExprBuiltinFunc::Acos:
    return std::acos(std::clamp(val, -1.0, 1.0));
  case ExprBuiltinFunc::Atan:
    return std::atan(val);
  case ExprBuiltinFunc::Exp:
    return std::exp(val);
  case ExprBuiltinFunc::Log:
    return (val > 0.0) ? std::log(val) : 0.0;
  case ExprBuiltinFunc::Log10:
    return (val > 0.0) ? std::log10(val) : 0.0;
  case ExprBuiltinFunc::Floor:
    return std::floor(val);
  case ExprBuiltinFunc::Ceil:
    return std::ceil(val);
  case ExprBuiltinFunc::Round:
    return std::round(val);
  default:
    return val;
  }
}

[[nodiscard]] double evalBinaryFunc(ExprBuiltinFunc func, double lhs, double rhs) noexcept {
  switch (func) {
  case ExprBuiltinFunc::Atan2:
    return std::atan2(lhs, rhs);
  case ExprBuiltinFunc::Min:
    return std::min(lhs, rhs);
  case ExprBuiltinFunc::Max:
    return std::max(lhs, rhs);
  case ExprBuiltinFunc::Hypot:
    return std::hypot(lhs, rhs);
  default:
    return 0.0;
  }
}

[[nodiscard]] double evalBinaryOp(ExprOpCode opcode, double lhs, double rhs) noexcept {
  switch (opcode) {
  case ExprOpCode::Add:
    return lhs + rhs;
  case ExprOpCode::Sub:
    return lhs - rhs;
  case ExprOpCode::Mul:
    return lhs * rhs;
  case ExprOpCode::Div:
    return (std::abs(rhs) > 1e-15) ? (lhs / rhs) : 0.0;
  case ExprOpCode::Mod:
    return (std::abs(rhs) > 1e-15) ? std::fmod(lhs, rhs) : 0.0;
  case ExprOpCode::Pow:
    return std::pow(lhs, rhs);
  case ExprOpCode::Eq:
    return (std::abs(lhs - rhs) <= 1e-9) ? 1.0 : 0.0;
  case ExprOpCode::Neq:
    return (std::abs(lhs - rhs) > 1e-9) ? 1.0 : 0.0;
  case ExprOpCode::Lt:
    return (lhs < rhs) ? 1.0 : 0.0;
  case ExprOpCode::Le:
    return (lhs <= rhs) ? 1.0 : 0.0;
  case ExprOpCode::Gt:
    return (lhs > rhs) ? 1.0 : 0.0;
  case ExprOpCode::Ge:
    return (lhs >= rhs) ? 1.0 : 0.0;
  case ExprOpCode::And:
    return ((lhs != 0.0) && (rhs != 0.0)) ? 1.0 : 0.0;
  case ExprOpCode::Or:
    return ((lhs != 0.0) || (rhs != 0.0)) ? 1.0 : 0.0;
  default:
    return 0.0;
  }
}

[[nodiscard]] double executeBytecode(const std::vector<ExprInstruction> &code,
                                     const std::vector<BoundVariable> &bound_vars,
                                     const core::Cell &cell, std::size_t atom_idx,
                                     std::vector<double> &stack) {
  stack.clear();
  for (const auto &inst : code) {
    switch (inst.op) {
    case ExprOpCode::PushConst:
      stack.push_back(inst.literal);
      break;
    case ExprOpCode::LoadVar:
      stack.push_back(loadBoundVar(bound_vars[inst.operand], cell, atom_idx));
      break;
    case ExprOpCode::Neg:
      stack.back() = -stack.back();
      break;
    case ExprOpCode::Not:
      stack.back() = (stack.back() == 0.0) ? 1.0 : 0.0;
      break;
    case ExprOpCode::Call1:
      stack.back() = evalUnaryFunc(static_cast<ExprBuiltinFunc>(inst.operand), stack.back());
      break;
    case ExprOpCode::Call2: {
      const double rhs = stack.back();
      stack.pop_back();
      stack.back() = evalBinaryFunc(static_cast<ExprBuiltinFunc>(inst.operand), stack.back(), rhs);
      break;
    }
    case ExprOpCode::Call3: {
      const double hi_val = stack.back();
      stack.pop_back();
      const double lo_val = stack.back();
      stack.pop_back();
      stack.back() = std::clamp(stack.back(), lo_val, hi_val);
      break;
    }
    case ExprOpCode::Select: {
      const double false_val = stack.back();
      stack.pop_back();
      const double true_val = stack.back();
      stack.pop_back();
      stack.back() = (stack.back() != 0.0) ? true_val : false_val;
      break;
    }
    default: {
      const double rhs = stack.back();
      stack.pop_back();
      stack.back() = evalBinaryOp(inst.op, stack.back(), rhs);
      break;
    }
    }
  }
  return stack.empty() ? 0.0 : stack.back();
}

} // namespace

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

std::vector<double> CompiledExpression::evaluatePerAtom(const core::Cell &cell,
                                                        std::size_t frame_index) const {
  const std::size_t n_atoms = cell.atomCount();
  std::vector<double> results(n_atoms, 0.0);
  if (n_atoms == 0U || instructions_.empty()) {
    return results;
  }

  std::vector<BoundVariable> bound_vars;
  bound_vars.reserve(variables_.size());
  for (const auto &var_name : variables_) {
    bound_vars.push_back(bindVariable(var_name, cell, frame_index));
  }

  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, n_atoms, 256U),
                    [&](const tbb::blocked_range<std::size_t> &range) {
                      std::vector<double> stack;
                      stack.reserve(32U);
                      for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                        results[idx] = executeBytecode(instructions_, bound_vars, cell, idx, stack);
                      }
                    });
  return results;
}

} // namespace correlation::pipeline
