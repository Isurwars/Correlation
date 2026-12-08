/**
 * @file ExpressionVM.hpp
 * @brief Zero-dependency C++23 recursive-descent compiler and flat stack bytecode VM for
 * vectorized per-atom mathematical and boolean expressions over Cell and PropertyTable data.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline {

/**
 * @enum ExprOpCode
 * @brief Stack virtual machine bytecode instructions for ExpressionVM.
 */
enum class ExprOpCode : std::uint8_t {
  PushConst,
  LoadVar,
  Neg,
  Not,
  Add,
  Sub,
  Mul,
  Div,
  Mod,
  Pow,
  Eq,
  Neq,
  Lt,
  Le,
  Gt,
  Ge,
  And,
  Or,
  Select,
  Call1,
  Call2,
  Call3,
};

/**
 * @enum ExprBuiltinFunc
 * @brief Built-in mathematical functions supported by ExpressionVM.
 */
enum class ExprBuiltinFunc : std::uint8_t {
  Abs = 0,
  Sqrt,
  Sin,
  Cos,
  Tan,
  Asin,
  Acos,
  Atan,
  Exp,
  Log,
  Log10,
  Floor,
  Ceil,
  Round,
  Atan2,
  Min,
  Max,
  Hypot,
  Clamp,
};

/**
 * @struct ExprInstruction
 * @brief Single flat bytecode instruction executed by the ExpressionVM stack machine.
 */
struct ExprInstruction {
  ExprOpCode op{ExprOpCode::PushConst};
  std::uint32_t operand{0U};
  double literal{0.0};
};

/**
 * @class CompiledExpression
 * @brief Immutable compiled bytecode program with pre-indexed variable symbols.
 */
class CompiledExpression {
public:
  CompiledExpression() = default;

  [[nodiscard]] const std::string &source() const noexcept { return source_; }
  [[nodiscard]] const std::vector<ExprInstruction> &instructions() const noexcept {
    return instructions_;
  }
  [[nodiscard]] const std::vector<std::string> &variables() const noexcept { return variables_; }
  [[nodiscard]] bool empty() const noexcept { return instructions_.empty(); }

  /**
   * @brief Evaluates the compiled expression across every atom in cell in parallel (TBB).
   * @param[in] cell Periodic simulation cell (with optional PropertyTable columns and velocities).
   * @param[in] frame_index Current frame index exposed as variable `Frame`.
   * @return Per-atom double results (size == cell.atomCount()).
   */
  [[nodiscard]] std::vector<double> evaluatePerAtom(const core::Cell &cell,
                                                    std::size_t frame_index = 0U) const;

private:
  friend class ExpressionVM;
  std::string source_;
  std::vector<ExprInstruction> instructions_;
  std::vector<std::string> variables_;
};

/**
 * @class ExpressionVM
 * @brief Compiles OVITO-compatible math/boolean expressions into flat stack bytecode.
 *
 * Supported built-in variables:
 * - `Position.X`, `Position.Y`, `Position.Z`
 * - `ReducedPosition.X`, `ReducedPosition.Y`, `ReducedPosition.Z`
 * - `Velocity.X`, `Velocity.Y`, `Velocity.Z`
 * - `ParticleIndex`, `ParticleType`, `Selection`, `N`, `Frame`, `CellVolume`
 * - Any PropertyTable column name (scalar or `.X`/`.Y`/`.Z`/`.W`/`.<idx>` component).
 */
class ExpressionVM {
public:
  /**
   * @brief Compiles an expression string into stack bytecode.
   * @param[in] expression Expression source text.
   * @return CompiledExpression on success, or descriptive syntax error message on failure.
   */
  [[nodiscard]] static std::expected<CompiledExpression, std::string>
  compile(std::string_view expression);
};

} // namespace correlation::pipeline
