/**
 * @file ExpressionVM.cpp
 * @brief Stack-based bytecode executor and per-atom variable binder for CompiledExpression.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/ExpressionVM.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <optional>
#include <string>
#include <string_view>
#include <system_error>
#include <vector>

namespace correlation::pipeline {

namespace {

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
