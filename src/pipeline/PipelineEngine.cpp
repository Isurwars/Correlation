/**
 * @file PipelineEngine.cpp
 * @brief Prefix-hashed LRU caching evaluator for the Correlation non-destructive modifier pipeline.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/PipelineEngine.hpp"

#include <algorithm>
#include <stdexcept>
#include <utility>

namespace correlation::pipeline {

namespace {

[[nodiscard]] std::uint64_t computeCellFingerprint(const core::Cell &cell) noexcept {
  std::uint64_t seed = 0x517cc1b727220a95ULL;
  seed = hashCombine64(seed, static_cast<std::uint64_t>(cell.atomCount()));
  seed = hashDouble(seed, static_cast<double>(cell.volume()));
  const auto &atoms = cell.atoms();
  if (!atoms.empty()) {
    const auto &first = atoms.front().position();
    const auto &last = atoms.back().position();
    seed = hashDouble(seed, static_cast<double>(first.x()));
    seed = hashDouble(seed, static_cast<double>(first.y()));
    seed = hashDouble(seed, static_cast<double>(first.z()));
    seed = hashDouble(seed, static_cast<double>(last.x()));
    seed = hashDouble(seed, static_cast<double>(last.y()));
    seed = hashDouble(seed, static_cast<double>(last.z()));
  }
  return seed;
}

[[nodiscard]] std::uint64_t computeStageKey(std::uint64_t prev_key,
                                            const IModifier &modifier) noexcept {
  std::uint64_t key = hashCombine64(prev_key, fnv1a64(modifier.typeId()));
  key = hashCombine64(key, modifier.paramHash());
  return key;
}

} // namespace

PipelineEngine::PipelineEngine(std::size_t max_cache_entries)
    : max_cache_entries_(std::max<std::size_t>(max_cache_entries, 1U)) {}

void PipelineEngine::append(std::shared_ptr<IModifier> modifier) {
  if (modifier != nullptr) {
    modifiers_.push_back(std::move(modifier));
  }
}

void PipelineEngine::insert(std::size_t index, std::shared_ptr<IModifier> modifier) {
  if (modifier == nullptr) {
    return;
  }
  const std::size_t clamped = std::min(index, modifiers_.size());
  modifiers_.insert(modifiers_.begin() + static_cast<std::ptrdiff_t>(clamped), std::move(modifier));
}

bool PipelineEngine::remove(std::size_t index) {
  if (index >= modifiers_.size()) {
    return false;
  }
  modifiers_.erase(modifiers_.begin() + static_cast<std::ptrdiff_t>(index));
  return true;
}

bool PipelineEngine::move(std::size_t from_index, std::size_t to_index) {
  if (from_index >= modifiers_.size() || to_index >= modifiers_.size()) {
    return false;
  }
  if (from_index == to_index) {
    return true;
  }
  auto item = std::move(modifiers_[from_index]);
  modifiers_.erase(modifiers_.begin() + static_cast<std::ptrdiff_t>(from_index));
  modifiers_.insert(modifiers_.begin() + static_cast<std::ptrdiff_t>(to_index), std::move(item));
  return true;
}

void PipelineEngine::clearModifiers() { modifiers_.clear(); }

std::shared_ptr<IModifier> PipelineEngine::modifierAt(std::size_t index) const {
  if (index >= modifiers_.size()) {
    return nullptr;
  }
  return modifiers_[index];
}

std::optional<PipelineState> PipelineEngine::lookupCache(std::uint64_t key) const {
  const std::scoped_lock lock(cache_mutex_);
  const auto iter = lru_index_.find(key);
  if (iter == lru_index_.end()) {
    return std::nullopt;
  }
  lru_list_.splice(lru_list_.begin(), lru_list_, iter->second);
  return iter->second->state;
}

void PipelineEngine::storeCache(std::uint64_t key, const PipelineState &state) const {
  const std::scoped_lock lock(cache_mutex_);
  const auto iter = lru_index_.find(key);
  if (iter != lru_index_.end()) {
    iter->second->state = state;
    lru_list_.splice(lru_list_.begin(), lru_list_, iter->second);
    return;
  }
  lru_list_.push_front(LruEntry{.key = key, .state = state});
  lru_index_.emplace(key, lru_list_.begin());
  while (lru_list_.size() > max_cache_entries_) {
    const std::uint64_t evict_key = lru_list_.back().key;
    lru_index_.erase(evict_key);
    lru_list_.pop_back();
  }
  stats_.cached_entries = lru_list_.size();
}

PipelineState PipelineEngine::evaluate(const core::Cell &source_cell,
                                       const EvalContext &ctx) const {
  std::vector<const IModifier *> active;
  active.reserve(modifiers_.size());
  for (const auto &mod : modifiers_) {
    if (mod != nullptr && mod->isEnabled()) {
      active.push_back(mod.get());
    }
  }

  const std::uint64_t source_key =
      (ctx.source_id != 0U) ? ctx.source_id : computeCellFingerprint(source_cell);
  std::uint64_t base_key = hashCombine64(source_key, static_cast<std::uint64_t>(ctx.frame_index));
  if (ctx.reference_cell != nullptr) {
    base_key = hashCombine64(base_key, computeCellFingerprint(*ctx.reference_cell));
  }

  // Build prefix hash chain: prefix_keys[0] = base input, prefix_keys[i+1] = after active[i]
  std::vector<std::uint64_t> prefix_keys;
  prefix_keys.reserve(active.size() + 1U);
  prefix_keys.push_back(base_key);
  for (const IModifier *mod : active) {
    prefix_keys.push_back(computeStageKey(prefix_keys.back(), *mod));
  }

  // Find longest cached prefix from the end backwards
  std::size_t start_stage = 0U;
  PipelineState state;
  bool found_cached = false;
  for (std::size_t stage = active.size(); stage > 0U; --stage) {
    if (auto cached = lookupCache(prefix_keys[stage]); cached.has_value()) {
      state = std::move(*cached);
      start_stage = stage;
      found_cached = true;
      break;
    }
  }

  {
    const std::scoped_lock lock(cache_mutex_);
    if (found_cached) {
      ++stats_.hits;
    } else {
      ++stats_.misses;
    }
  }

  if (!found_cached) {
    state = PipelineState(source_cell, ctx.frame_index);
  }

  for (std::size_t stage = start_stage; stage < active.size(); ++stage) {
    const IModifier *mod = active[stage];
    if (ctx.progress_callback) {
      const float frac = static_cast<float>(stage) / static_cast<float>(active.size());
      ctx.progress_callback(frac, mod->displayName());
    }
    mod->apply(state, ctx);
    {
      const std::scoped_lock lock(cache_mutex_);
      ++stats_.modifier_executions;
    }
    storeCache(prefix_keys[stage + 1U], state);
  }

  if (ctx.progress_callback) {
    ctx.progress_callback(1.0F, "Complete");
  }
  return state;
}

PipelineState PipelineEngine::evaluateFrame(const core::Trajectory &trajectory,
                                            std::size_t frame_index,
                                            const analysis::AnalysisSettings &settings) const {
  const auto &frames = trajectory.getFrames();
  if (frame_index >= frames.size()) {
    throw std::out_of_range("PipelineEngine::evaluateFrame: frame_index out of range");
  }
  EvalContext ctx;
  ctx.frame_index = frame_index;
  ctx.source_id = computeCellFingerprint(frames[frame_index]);
  ctx.trajectory = &trajectory;
  ctx.reference_cell = &frames.front();
  ctx.analysis_settings = settings;
  return evaluate(frames[frame_index], ctx);
}

void PipelineEngine::clearCache() const {
  const std::scoped_lock lock(cache_mutex_);
  lru_list_.clear();
  lru_index_.clear();
  stats_ = {};
}

void PipelineEngine::setMaxCacheEntries(std::size_t max_entries) {
  const std::scoped_lock lock(cache_mutex_);
  max_cache_entries_ = std::max<std::size_t>(max_entries, 1U);
  while (lru_list_.size() > max_cache_entries_) {
    const std::uint64_t evict_key = lru_list_.back().key;
    lru_index_.erase(evict_key);
    lru_list_.pop_back();
  }
  stats_.cached_entries = lru_list_.size();
}

PipelineCacheStats PipelineEngine::cacheStats() const {
  const std::scoped_lock lock(cache_mutex_);
  return stats_;
}

} // namespace correlation::pipeline
