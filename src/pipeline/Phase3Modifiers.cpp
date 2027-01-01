/**
 * @file Phase3Modifiers.cpp
 * @brief Implementation of Phase 3 OVITO-Pro parity modifiers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/Phase3Modifiers.hpp"

#include "calculators/spatial/CellListTraversal.hpp"
#include "math/Constants.hpp"
#include "utils/NumberParse.hpp"
#include "utils/TextParse.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace correlation::pipeline {

namespace {

[[nodiscard]] std::vector<std::uint8_t> readSelectionMask(const core::Cell &cell,
                                                          bool only_selected) {
  const std::size_t natoms = cell.atomCount();
  std::vector<std::uint8_t> mask(natoms, 1U);
  if (!only_selected) {
    return mask;
  }
  const auto *sel = cell.properties().find("Selection");
  if (sel == nullptr) {
    return mask;
  }
  const auto span = sel->tryAs<std::uint8_t>();
  if (!span.has_value() || span->size() != natoms) {
    return mask;
  }
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    mask[idx] = ((*span)[idx] != 0U) ? 1U : 0U;
  }
  return mask;
}

[[nodiscard]] std::string formatIndexList(const std::vector<std::size_t> &indices) {
  std::ostringstream oss;
  for (std::size_t pos = 0U; pos < indices.size(); ++pos) {
    if (pos > 0U) {
      oss << ",";
    }
    oss << indices[pos];
  }
  return oss.str();
}

[[nodiscard]] std::vector<std::size_t> parseIndexList(std::string_view text) {
  std::vector<std::size_t> out;
  std::istringstream iss{std::string(text)};
  std::string token;
  while (std::getline(iss, token, ',')) {
    const std::string_view trimmed = correlation::utils::trimView(token);
    if (const auto parsed = correlation::utils::parseInt<std::size_t>(trimmed)) {
      out.push_back(*parsed);
    }
  }
  std::ranges::sort(out);
  const auto [erase_begin, erase_end] = std::ranges::unique(out);
  out.erase(erase_begin, erase_end);
  return out;
}

struct ParamBounds {
  double min_val{0.0};
  double max_val{100.0};
};

[[nodiscard]] ModifierParamDescriptor makeIntParam(std::string key, std::string label,
                                                   std::int64_t val, ParamBounds bounds) {
  ModifierParamDescriptor desc{};
  desc.key = std::move(key);
  desc.label = std::move(label);
  desc.type = ModifierParamType::Int;
  desc.int_value = val;
  desc.min_value = bounds.min_val;
  desc.max_value = bounds.max_val;
  return desc;
}

[[nodiscard]] ModifierParamDescriptor makeFloatParam(std::string key, std::string label, double val,
                                                     ParamBounds bounds) {
  ModifierParamDescriptor desc{};
  desc.key = std::move(key);
  desc.label = std::move(label);
  desc.type = ModifierParamType::Float;
  desc.float_value = val;
  desc.min_value = bounds.min_val;
  desc.max_value = bounds.max_val;
  return desc;
}

[[nodiscard]] ModifierParamDescriptor makeBoolParam(std::string key, std::string label, bool val) {
  ModifierParamDescriptor desc{};
  desc.key = std::move(key);
  desc.label = std::move(label);
  desc.type = ModifierParamType::Bool;
  desc.bool_value = val;
  return desc;
}

[[nodiscard]] ModifierParamDescriptor makeStringParam(std::string key, std::string label,
                                                      std::string val) {
  ModifierParamDescriptor desc{};
  desc.key = std::move(key);
  desc.label = std::move(label);
  desc.type = ModifierParamType::String;
  desc.string_value = std::move(val);
  return desc;
}

} // namespace

// ============================================================================
// SmoothTrajectoryModifier
// ============================================================================

std::uint64_t SmoothTrajectoryModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.window_size));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.use_pbc ? 1U : 0U));
  return seed;
}

void SmoothTrajectoryModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  if (ctx.trajectory == nullptr || ctx.trajectory->getFrameCount() <= 1U ||
      params_.window_size <= 1) {
    return;
  }
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  const std::size_t nframes = ctx.trajectory->getFrameCount();
  if (natoms == 0U || ctx.frame_index >= nframes) {
    return;
  }

  const std::size_t half = static_cast<std::size_t>(params_.window_size) / 2U;
  const std::size_t begin = ctx.frame_index > half ? ctx.frame_index - half : 0U;
  const std::size_t end = std::min(nframes, ctx.frame_index + half + 1U);

  auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    const auto base_pos = atoms[idx].position();
    double sum_dx = 0.0;
    double sum_dy = 0.0;
    double sum_dz = 0.0;
    std::size_t count = 0U;

    for (std::size_t frame = begin; frame < end; ++frame) {
      const auto &other_cell = ctx.trajectory->getFrame(frame);
      if (idx >= other_cell.atomCount()) {
        continue;
      }
      auto diff = other_cell.atoms()[idx].position() - base_pos;
      if (params_.use_pbc) {
        diff = cell.minimumImage(diff);
      }
      sum_dx += static_cast<double>(diff.x());
      sum_dy += static_cast<double>(diff.y());
      sum_dz += static_cast<double>(diff.z());
      ++count;
    }

    if (count > 0U) {
      const double inv_n = 1.0 / static_cast<double>(count);
      atoms[idx].setPosition({
          base_pos.x() + static_cast<real_t>(sum_dx * inv_n),
          base_pos.y() + static_cast<real_t>(sum_dy * inv_n),
          base_pos.z() + static_cast<real_t>(sum_dz * inv_n),
      });
    }
  }
  state.setAttribute("smooth.window_frames", static_cast<double>(end - begin));
}

std::vector<ModifierParamDescriptor> SmoothTrajectoryModifier::describeParams() const {
  return {
      makeIntParam("window_size", "Window Size (frames)", params_.window_size,
                   {.min_val = 1.0, .max_val = 101.0}),
      makeBoolParam("use_pbc", "Use PBC", params_.use_pbc),
  };
}

bool SmoothTrajectoryModifier::setParam(std::string_view key,
                                        const ModifierParamDescriptor &value) {
  if (key == "window_size") {
    params_.window_size = static_cast<int>(std::clamp<std::int64_t>(value.int_value, 1, 101));
    return true;
  }
  if (key == "use_pbc") {
    params_.use_pbc = value.bool_value;
    return true;
  }
  return false;
}

// ============================================================================
// CoordinationAnalysisModifier
// ============================================================================

std::uint64_t CoordinationAnalysisModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashDouble(seed, params_.cutoff);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.num_bins));
  seed = hashCombine64(seed, fnv1a64(params_.table_name));
  return seed;
}

void CoordinationAnalysisModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  const int nbins = std::max(1, params_.num_bins);
  if (natoms == 0U || params_.cutoff <= 0.0) {
    return;
  }

  auto &cn_col = cell.properties().addColumn("Coordination", core::PropertyType::Int32, natoms, {},
                                             "count");
  const auto cn_span = cn_col.asInt32();
  std::ranges::fill(cn_span, 0);

  std::vector<double> counts(static_cast<std::size_t>(nbins), 0.0);
  const double bin_w = params_.cutoff / static_cast<double>(nbins);

  calculators::detail::forEachPairWithin(
      cell, static_cast<real_t>(params_.cutoff), true,
      [&](std::size_t atom_a, std::size_t atom_b, real_t dist_sq,
          const math::Vector3<real_t> & /*rij*/) {
        cn_span[atom_a] += 1;
        cn_span[atom_b] += 1;
        const double dist = std::sqrt(static_cast<double>(dist_sq));
        const int bin = std::min(nbins - 1, std::max(0, static_cast<int>(dist / bin_w)));
        counts[static_cast<std::size_t>(bin)] += 2.0;
      });

  double sum_cn = 0.0;
  int max_cn = 0;
  for (const std::int32_t val : cn_span) {
    sum_cn += static_cast<double>(val);
    max_cn = std::max(max_cn, static_cast<int>(val));
  }

  const double rho = static_cast<double>(natoms) / std::max(1e-9, static_cast<double>(cell.volume()));
  std::vector<double> radii(static_cast<std::size_t>(nbins), 0.0);
  std::vector<double> gr_vals(static_cast<std::size_t>(nbins), 0.0);
  for (int bin = 0; bin < nbins; ++bin) {
    const double r_low = static_cast<double>(bin) * bin_w;
    const double r_high = r_low + bin_w;
    radii[static_cast<std::size_t>(bin)] = 0.5 * (r_low + r_high);
    const double shell_vol =
        (4.0 / 3.0) * math::PI * (r_high * r_high * r_high - r_low * r_low * r_low);
    const double ideal = static_cast<double>(natoms) * rho * shell_vol;
    gr_vals[static_cast<std::size_t>(bin)] =
        ideal > 0.0 ? counts[static_cast<std::size_t>(bin)] / ideal : 0.0;
  }

  DataTable table{};
  table.title = "Coordination RDF g(r)";
  table.x_label = "Distance r (A)";
  table.y_label = "g(r)";
  table.column_names = {"r_a", "g_r", "count"};
  table.columns["r_a"] = std::move(radii);
  table.columns["g_r"] = std::move(gr_vals);
  table.columns["count"] = std::move(counts);
  state.mutableTables().insert_or_assign(params_.table_name, std::move(table));

  state.setAttribute("coordination.mean", sum_cn / static_cast<double>(natoms));
  state.setAttribute("coordination.max", static_cast<double>(max_cn));
}

std::vector<ModifierParamDescriptor> CoordinationAnalysisModifier::describeParams() const {
  return {
      makeFloatParam("cutoff", "Cutoff (A)", params_.cutoff, {.min_val = 0.5, .max_val = 20.0}),
      makeIntParam("num_bins", "Histogram Bins", params_.num_bins,
                   {.min_val = 5.0, .max_val = 500.0}),
  };
}

bool CoordinationAnalysisModifier::setParam(std::string_view key,
                                            const ModifierParamDescriptor &value) {
  if (key == "cutoff") {
    params_.cutoff = std::clamp(value.float_value, 0.5, 20.0);
    return true;
  }
  if (key == "num_bins") {
    params_.num_bins = static_cast<int>(std::clamp<std::int64_t>(value.int_value, 5, 500));
    return true;
  }
  return false;
}

// ============================================================================
// TrajectoryLinesModifier
// ============================================================================

std::uint64_t TrajectoryLinesModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.start_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.end_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.stride));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.only_selected ? 1U : 0U));
  seed = hashFloat(seed, params_.tube_radius);
  return seed;
}

void TrajectoryLinesModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  if (ctx.trajectory == nullptr || ctx.trajectory->getFrameCount() < 2U) {
    return;
  }
  const std::size_t nframes = ctx.trajectory->getFrameCount();
  const std::size_t begin = static_cast<std::size_t>(std::max(0, params_.start_frame));
  const std::size_t end = params_.end_frame < 0
                              ? nframes
                              : std::min(nframes, static_cast<std::size_t>(params_.end_frame) + 1U);
  const std::size_t step = static_cast<std::size_t>(std::max(1, params_.stride));
  if (begin + step >= end) {
    return;
  }

  const auto &base_cell = state.cell();
  const std::size_t natoms = base_cell.atomCount();
  const auto active = readSelectionMask(base_cell, params_.only_selected);
  auto &arrows = state.mutableArrows();

  std::size_t emitted = 0U;
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    if (active[idx] == 0U || idx >= ctx.trajectory->getFrame(begin).atomCount()) {
      continue;
    }
    auto cur_unwrapped = ctx.trajectory->getFrame(begin).atoms()[idx].position();
    for (std::size_t frame = begin + step; frame < end; frame += step) {
      const auto &frame_cell = ctx.trajectory->getFrame(frame);
      if (idx >= frame_cell.atomCount()) {
        break;
      }
      const auto prev_raw = ctx.trajectory->getFrame(frame - step).atoms()[idx].position();
      const auto delta = frame_cell.minimumImage(frame_cell.atoms()[idx].position() - prev_raw);
      render3d::ArrowInstance seg{};
      seg.origin = {static_cast<float>(cur_unwrapped.x()), static_cast<float>(cur_unwrapped.y()),
                    static_cast<float>(cur_unwrapped.z())};
      seg.vector = {static_cast<float>(delta.x()), static_cast<float>(delta.y()),
                    static_cast<float>(delta.z())};
      seg.shaft_radius = params_.tube_radius;
      seg.head_radius = 0.0F;
      seg.color = {.r = 90, .g = 210, .b = 250, .a = 220};
      arrows.push_back(seg);
      cur_unwrapped = cur_unwrapped + delta;
      ++emitted;
    }
  }
  state.setAttribute("trajectory_lines.segments", static_cast<double>(emitted));
}

std::vector<ModifierParamDescriptor> TrajectoryLinesModifier::describeParams() const {
  return {
      makeIntParam("stride", "Frame Stride", params_.stride, {.min_val = 1.0, .max_val = 100.0}),
      makeBoolParam("only_selected", "Only Selected", params_.only_selected),
      makeFloatParam("tube_radius", "Tube Radius (A)", static_cast<double>(params_.tube_radius),
                     {.min_val = 0.01, .max_val = 0.5}),
  };
}

bool TrajectoryLinesModifier::setParam(std::string_view key,
                                       const ModifierParamDescriptor &value) {
  if (key == "stride") {
    params_.stride = static_cast<int>(std::clamp<std::int64_t>(value.int_value, 1, 100));
    return true;
  }
  if (key == "only_selected") {
    params_.only_selected = value.bool_value;
    return true;
  }
  if (key == "tube_radius") {
    params_.tube_radius = static_cast<float>(std::clamp(value.float_value, 0.01, 0.5));
    return true;
  }
  return false;
}

// ============================================================================
// ManualSelectionModifier
// ============================================================================

ManualSelectionModifier::ManualSelectionModifier(std::vector<std::size_t> atom_indices) {
  setAtomIndices(std::move(atom_indices));
}

void ManualSelectionModifier::setAtomIndices(std::vector<std::size_t> indices) {
  std::ranges::sort(indices);
  const auto [erase_begin, erase_end] = std::ranges::unique(indices);
  indices.erase(erase_begin, erase_end);
  atom_indices_ = std::move(indices);
}

void ManualSelectionModifier::addIndex(std::size_t index) {
  if (std::ranges::binary_search(atom_indices_, index)) {
    return;
  }
  atom_indices_.push_back(index);
  std::ranges::sort(atom_indices_);
}

void ManualSelectionModifier::removeIndex(std::size_t index) {
  std::erase(atom_indices_, index);
}

std::uint64_t ManualSelectionModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, atom_indices_.size());
  for (const std::size_t idx : atom_indices_) {
    seed = hashCombine64(seed, idx);
  }
  return seed;
}

void ManualSelectionModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  if (natoms == 0U) {
    return;
  }
  auto &sel_col = cell.properties().addColumn("Selection", core::PropertyType::UInt8, natoms);
  const auto span = sel_col.asUInt8();
  std::ranges::fill(span, std::uint8_t{0U});

  std::size_t selected = 0U;
  for (const std::size_t idx : atom_indices_) {
    if (idx < natoms) {
      span[idx] = 1U;
      ++selected;
    }
  }
  state.setAttribute("selection.count", static_cast<double>(selected));
}

std::vector<ModifierParamDescriptor> ManualSelectionModifier::describeParams() const {
  return {
      makeStringParam("atom_indices", "Atom Indices (CSV)", formatIndexList(atom_indices_)),
  };
}

bool ManualSelectionModifier::setParam(std::string_view key,
                                       const ModifierParamDescriptor &value) {
  if (key == "atom_indices") {
    setAtomIndices(parseIndexList(value.string_value));
    return true;
  }
  return false;
}

} // namespace correlation::pipeline
