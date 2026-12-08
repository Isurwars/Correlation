/**
 * @file IModifier.hpp
 * @brief Pure abstract modifier interface, evaluation context, and deterministic 64-bit FNV-1a
 * parameter hashing helpers for the Correlation modifier pipeline.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "pipeline/PipelineState.hpp"

#include <bit>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string_view>

namespace correlation::pipeline {

/**
 * @brief Deterministic 64-bit FNV-1a hash of a byte string.
 */
[[nodiscard]] constexpr std::uint64_t fnv1a64(std::string_view text) noexcept {
  std::uint64_t hash = 14695981039346656037ULL;
  for (const char ch_val : text) {
    hash ^= static_cast<std::uint8_t>(ch_val);
    hash *= 1099511628211ULL;
  }
  return hash;
}

/**
 * @brief Mixes a 64-bit value into an existing hash seed (Boost/splitmix64 avalanche).
 */
[[nodiscard]] constexpr std::uint64_t hashCombine64(std::uint64_t seed,
                                                    std::uint64_t val) noexcept {
  seed ^= val + 0x9e3779b97f4a7c15ULL + (seed << 6U) + (seed >> 2U);
  return seed;
}

/**
 * @brief Mixes a float into a 64-bit hash seed via bit-exact representation.
 */
[[nodiscard]] inline std::uint64_t hashFloat(std::uint64_t seed, float val) noexcept {
  return hashCombine64(seed, static_cast<std::uint64_t>(std::bit_cast<std::uint32_t>(val)));
}

/**
 * @brief Mixes a double into a 64-bit hash seed via bit-exact representation.
 */
[[nodiscard]] inline std::uint64_t hashDouble(std::uint64_t seed, double val) noexcept {
  return hashCombine64(seed, std::bit_cast<std::uint64_t>(val));
}

/**
 * @struct EvalContext
 * @brief Read-only contextual inputs supplied to modifiers during pipeline evaluation.
 */
struct EvalContext {
  std::size_t frame_index{0U};
  std::uint64_t source_id{0U};                 ///< Stable hash identifying the input dataset/cell.
  const core::Trajectory *trajectory{nullptr}; ///< Optional parent trajectory for multi-frame ops.
  const core::Cell *reference_cell{nullptr};   ///< Optional reference frame (e.g., frame 0).
  analysis::AnalysisSettings analysis_settings{};
  std::function<void(float, std::string_view)> progress_callback;
};

/**
 * @class IModifier
 * @brief Pure abstract base class for composable, non-destructive pipeline modifiers.
 */
class IModifier {
public:
  virtual ~IModifier() = default;

  /**
   * @brief Stable machine-readable identifier for this modifier type (e.g., "calculator.ptm").
   */
  [[nodiscard]] virtual std::string_view typeId() const noexcept = 0;

  /**
   * @brief Human-readable label shown in the UI modifier stack.
   */
  [[nodiscard]] virtual std::string_view displayName() const = 0;

  /**
   * @brief Returns whether this modifier is active during pipeline evaluation.
   */
  [[nodiscard]] bool isEnabled() const noexcept { return enabled_; }

  /**
   * @brief Enables or disables this modifier without removing it from the stack.
   */
  void setEnabled(bool enabled) noexcept { enabled_ = enabled; }

  /**
   * @brief Returns a deterministic 64-bit hash of the modifier's configuration parameters.
   *
   * Used by PipelineEngine's prefix LRU cache to skip recomputation when upstream parameters are
   * unchanged.
   */
  [[nodiscard]] virtual std::uint64_t paramHash() const noexcept = 0;

  /**
   * @brief Applies this modifier to the Copy-on-Write PipelineState.
   * @param[in,out] state Pipeline state to inspect and/or mutate via CoW accessors.
   * @param[in] ctx Read-only evaluation context (frame index, reference cell, settings).
   */
  virtual void apply(PipelineState &state, const EvalContext &ctx) const = 0;

private:
  bool enabled_{true};
};

} // namespace correlation::pipeline
