/**
 * @file PipelineEngine.hpp
 * @brief Composable non-destructive modifier stack evaluator with prefix-hashed LRU caching.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "pipeline/IModifier.hpp"
#include "pipeline/PipelineState.hpp"

#include <cstddef>
#include <cstdint>
#include <list>
#include <memory>
#include <mutex>
#include <unordered_map>
#include <vector>

namespace correlation::pipeline {

/**
 * @struct PipelineCacheStats
 * @brief Telemetry counters for PipelineEngine prefix LRU cache performance.
 */
struct PipelineCacheStats {
  std::size_t hits{0U};
  std::size_t misses{0U};
  std::size_t modifier_executions{0U};
  std::size_t cached_entries{0U};
};

/**
 * @class PipelineEngine
 * @brief Evaluates an ordered stack of IModifier nodes over a Copy-on-Write PipelineState with
 * thread-safe prefix-chained LRU caching.
 */
class PipelineEngine {
public:
  explicit PipelineEngine(std::size_t max_cache_entries = 32U);

  /** @name Modifier Stack Management */
  ///@{
  void append(std::shared_ptr<IModifier> modifier);
  void insert(std::size_t index, std::shared_ptr<IModifier> modifier);
  bool remove(std::size_t index);
  bool move(std::size_t from_index, std::size_t to_index);
  void clearModifiers();

  [[nodiscard]] std::size_t modifierCount() const noexcept { return modifiers_.size(); }
  [[nodiscard]] std::shared_ptr<IModifier> modifierAt(std::size_t index) const;
  [[nodiscard]] const std::vector<std::shared_ptr<IModifier>> &modifiers() const noexcept {
    return modifiers_;
  }
  ///@}

  /** @name Evaluation & Caching */
  ///@{
  /**
   * @brief Evaluates all enabled modifiers over an input Cell and EvalContext.
   * @param[in] source_cell Input frame cell.
   * @param[in] ctx Evaluation context (frame index, source ID, optional reference cell).
   * @return Resulting Copy-on-Write PipelineState.
   */
  [[nodiscard]] PipelineState evaluate(const core::Cell &source_cell,
                                       const EvalContext &ctx = {}) const;

  /**
   * @brief Evaluates all enabled modifiers on a specific frame of a Trajectory.
   * @param[in] trajectory Source trajectory (frame 0 is automatically provided as reference_cell).
   * @param[in] frame_index Zero-based frame index.
   * @param[in] settings Optional AnalysisSettings forwarded to generic calculators.
   * @return Resulting Copy-on-Write PipelineState.
   */
  [[nodiscard]] PipelineState evaluateFrame(const core::Trajectory &trajectory,
                                            std::size_t frame_index,
                                            const analysis::AnalysisSettings &settings = {}) const;

  void clearCache() const;
  void setMaxCacheEntries(std::size_t max_entries);
  [[nodiscard]] PipelineCacheStats cacheStats() const;
  ///@}

private:
  struct LruEntry {
    std::uint64_t key{0U};
    PipelineState state;
  };

  [[nodiscard]] std::optional<PipelineState> lookupCache(std::uint64_t key) const;
  void storeCache(std::uint64_t key, const PipelineState &state) const;

  std::vector<std::shared_ptr<IModifier>> modifiers_;
  std::size_t max_cache_entries_{32U};

  mutable std::mutex cache_mutex_;
  mutable std::list<LruEntry> lru_list_;
  mutable std::unordered_map<std::uint64_t, std::list<LruEntry>::iterator> lru_index_;
  mutable PipelineCacheStats stats_;
};

} // namespace correlation::pipeline
