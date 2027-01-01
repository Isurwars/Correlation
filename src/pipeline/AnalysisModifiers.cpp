/**
 * @file AnalysisModifiers.cpp
 * @brief Implementation of OVITO-parity pipeline modifiers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/AnalysisModifiers.hpp"

#include "calculators/spatial/CellListTraversal.hpp"
#include "calculators/spatial/VoronoiCalculator.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <numeric>
#include <string>
#include <utility>
#include <vector>

namespace correlation::pipeline {

namespace {

[[nodiscard]] const core::Cell *resolveReferenceCell(const EvalContext &ctx,
                                                     int reference_frame) noexcept {
  if (ctx.trajectory != nullptr && reference_frame >= 0 &&
      static_cast<std::size_t>(reference_frame) < ctx.trajectory->getFrames().size()) {
    return &ctx.trajectory->getFrames()[static_cast<std::size_t>(reference_frame)];
  }
  return ctx.reference_cell;
}

[[nodiscard]] math::Vector3<real_t> computeDisplacement(const core::Cell &current,
                                                        const core::Cell &reference,
                                                        std::size_t atom_idx,
                                                        const DisplacementVectorsParams &params) {
  const auto &cur_pos = current.atoms()[atom_idx].position();
  const auto &ref_pos = reference.atoms()[atom_idx].position();
  if (params.affine_mapping) {
    const auto cur_frac = current.inverseLatticeVectors() * cur_pos;
    const auto ref_frac = reference.inverseLatticeVectors() * ref_pos;
    math::Vector3<real_t> dfrac = cur_frac - ref_frac;
    if (params.use_pbc) {
      dfrac.x() -= std::round(dfrac.x());
      dfrac.y() -= std::round(dfrac.y());
      dfrac.z() -= std::round(dfrac.z());
    }
    return current.latticeVectors() * dfrac;
  }
  if (params.use_pbc) {
    return current.minimumImage(cur_pos - ref_pos);
  }
  return cur_pos - ref_pos;
}

[[nodiscard]] std::pair<std::size_t, std::size_t>
clampFrameRange(std::size_t total_frames, int start_frame, int end_frame) noexcept {
  const std::size_t begin =
      start_frame > 0 ? std::min(static_cast<std::size_t>(start_frame), total_frames) : 0U;
  const std::size_t end = (end_frame >= 0 && std::cmp_less(end_frame, total_frames))
                              ? static_cast<std::size_t>(end_frame) + 1U
                              : total_frames;
  return {begin, end};
}

using FrameScalarExtractor = double (*)(const core::Cell &);

[[nodiscard]] double extractEnergyScalar(const core::Cell &frame) noexcept {
  return static_cast<double>(frame.getEnergy());
}

[[nodiscard]] double extractVolumeScalar(const core::Cell &frame) noexcept {
  return static_cast<double>(frame.volume());
}

[[nodiscard]] double extractAtomCountScalar(const core::Cell &frame) noexcept {
  return static_cast<double>(frame.atomCount());
}

[[nodiscard]] double extractDensityScalar(const core::Cell &frame) noexcept {
  const auto vol = static_cast<double>(frame.volume());
  return vol > 0.0 ? static_cast<double>(frame.atomCount()) / vol : 0.0;
}

struct FrameScalarRule {
  std::string_view quantity;
  FrameScalarExtractor extractor;
};

constexpr std::array<FrameScalarRule, 4> K_FRAME_SCALAR_RULES{{
    {.quantity = "Energy", .extractor = &extractEnergyScalar},
    {.quantity = "Volume", .extractor = &extractVolumeScalar},
    {.quantity = "AtomCount", .extractor = &extractAtomCountScalar},
    {.quantity = "Density", .extractor = &extractDensityScalar},
}};

[[nodiscard]] double extractFrameScalar(const core::Cell &frame, std::string_view quantity) {
  for (const FrameScalarRule &rule : K_FRAME_SCALAR_RULES) {
    if (rule.quantity == quantity) {
      return rule.extractor(frame);
    }
  }
  const auto *col = frame.properties().find(quantity);
  if (col == nullptr || col->rowCount() == 0U) {
    return 0.0;
  }
  std::vector<float> vals;
  col->extractScalarValues(vals, -1);
  double sum = 0.0;
  for (const float val : vals) {
    sum += static_cast<double>(val);
  }
  return vals.empty() ? 0.0 : sum / static_cast<double>(vals.size());
}

[[nodiscard]] std::vector<float> extractFilteredScalars(const core::Cell &cell,
                                                        const std::string &property_name,
                                                        int component, bool only_selected) {
  const auto *col = cell.properties().find(property_name);
  if (col == nullptr) {
    return {};
  }
  std::vector<float> raw;
  col->extractScalarValues(raw, component);
  if (!only_selected) {
    return raw;
  }
  const auto *sel_col = cell.properties().find("Selection");
  if (sel_col == nullptr) {
    return raw;
  }
  const auto sel_span = sel_col->tryAs<std::uint8_t>();
  if (!sel_span.has_value() || sel_span->size() != raw.size()) {
    return raw;
  }
  std::vector<float> filtered;
  filtered.reserve(raw.size());
  for (std::size_t idx = 0U; idx < raw.size(); ++idx) {
    if ((*sel_span)[idx] != 0U) {
      filtered.push_back(raw[idx]);
    }
  }
  return filtered;
}

[[nodiscard]] double resolvePairCutoff(const core::Cell &cell, std::size_t idx_a, std::size_t idx_b,
                                       const CreateBondsParams &params) {
  if (!params.use_element_radii) {
    return params.uniform_cutoff;
  }
  const auto rad_a =
      static_cast<double>(physics::getCovalentRadius(cell.atoms()[idx_a].element().symbol));
  const auto rad_b =
      static_cast<double>(physics::getCovalentRadius(cell.atoms()[idx_b].element().symbol));
  return (rad_a + rad_b) * params.radius_scale;
}

} // namespace

// ============================================================================
// DisplacementVectorsModifier
// ============================================================================

std::uint64_t DisplacementVectorsModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.reference_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.use_pbc ? 1U : 0U));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.affine_mapping ? 1U : 0U));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.emit_arrows ? 1U : 0U));
  seed = hashFloat(seed, params_.arrow_scale);
  seed = hashFloat(seed, params_.min_magnitude);
  return seed;
}

void DisplacementVectorsModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  const core::Cell *ref_cell = resolveReferenceCell(ctx, params_.reference_frame);
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  if (ref_cell == nullptr || ref_cell->atomCount() != natoms || natoms == 0U) {
    return;
  }

  auto &disp_col = cell.properties().addColumn("Displacement", core::PropertyType::Vec3f, natoms,
                                               {"dx", "dy", "dz"}, "A");
  auto &mag_col = cell.properties().addColumn("Displacement Magnitude", core::PropertyType::Float32,
                                              natoms, {}, "A");
  const auto disp_span = disp_col.asFloat32();
  const auto mag_span = mag_col.asFloat32();

  std::vector<render3d::ArrowInstance> new_arrows;
  if (params_.emit_arrows) {
    new_arrows.reserve(natoms);
  }

  double sum_mag = 0.0;
  double max_mag = 0.0;
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    const auto vec = computeDisplacement(cell, *ref_cell, idx, params_);
    const auto dx_val = static_cast<float>(vec.x());
    const auto dy_val = static_cast<float>(vec.y());
    const auto dz_val = static_cast<float>(vec.z());
    const float mag = std::sqrt(dx_val * dx_val + dy_val * dy_val + dz_val * dz_val);
    disp_span[idx * 3U + 0U] = dx_val;
    disp_span[idx * 3U + 1U] = dy_val;
    disp_span[idx * 3U + 2U] = dz_val;
    mag_span[idx] = mag;
    sum_mag += static_cast<double>(mag);
    max_mag = std::max(max_mag, static_cast<double>(mag));

    if (params_.emit_arrows && mag >= params_.min_magnitude) {
      const auto &ref_pos = ref_cell->atoms()[idx].position();
      render3d::ArrowInstance arrow{};
      arrow.origin = {static_cast<float>(ref_pos.x()), static_cast<float>(ref_pos.y()),
                      static_cast<float>(ref_pos.z())};
      arrow.vector = {dx_val * params_.arrow_scale, dy_val * params_.arrow_scale,
                      dz_val * params_.arrow_scale};
      new_arrows.push_back(arrow);
    }
  }

  if (params_.emit_arrows) {
    auto &arrows = state.mutableArrows();
    arrows.insert(arrows.end(), new_arrows.begin(), new_arrows.end());
  }
  state.setAttribute("displacement.mean", sum_mag / static_cast<double>(natoms));
  state.setAttribute("displacement.max", max_mag);
}

// ============================================================================
// CreateBondsModifier
// ============================================================================

std::uint64_t CreateBondsModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashDouble(seed, params_.uniform_cutoff);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.use_element_radii ? 1U : 0U));
  seed = hashDouble(seed, params_.radius_scale);
  return seed;
}

void CreateBondsModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  if (natoms == 0U) {
    return;
  }

  auto &bond_col =
      cell.properties().addColumn("Bond Count", core::PropertyType::Int32, natoms, {}, "count");
  const auto counts = bond_col.asInt32();
  std::ranges::fill(counts, 0);

  std::int64_t total_bonds = 0;
  for (std::size_t idx_a = 0U; idx_a < natoms; ++idx_a) {
    const auto &pos_a = cell.atoms()[idx_a].position();
    for (std::size_t idx_b = idx_a + 1U; idx_b < natoms; ++idx_b) {
      const double cutoff = resolvePairCutoff(cell, idx_a, idx_b, params_);
      const auto delta = cell.minimumImage(cell.atoms()[idx_b].position() - pos_a);
      const double dist2 = static_cast<double>(delta.x()) * static_cast<double>(delta.x()) +
                           static_cast<double>(delta.y()) * static_cast<double>(delta.y()) +
                           static_cast<double>(delta.z()) * static_cast<double>(delta.z());
      if (dist2 > 1e-12 && dist2 <= cutoff * cutoff) {
        ++counts[idx_a];
        ++counts[idx_b];
        ++total_bonds;
      }
    }
  }

  state.setAttribute("bonds.total_count", total_bonds);
  state.setAttribute("bonds.mean_coordination",
                     (2.0 * static_cast<double>(total_bonds)) / static_cast<double>(natoms));
}

// ============================================================================
// HistogramModifier
// ============================================================================

std::uint64_t HistogramModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(params_.property_name));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.component));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.num_bins));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.fix_range ? 1U : 0U));
  seed = hashDouble(seed, params_.range_min);
  seed = hashDouble(seed, params_.range_max);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.only_selected ? 1U : 0U));
  seed = hashCombine64(seed, fnv1a64(params_.table_name));
  return seed;
}

void HistogramModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const auto vals = extractFilteredScalars(state.cell(), params_.property_name, params_.component,
                                           params_.only_selected);
  const int nbins = std::max(1, params_.num_bins);
  if (vals.empty()) {
    return;
  }

  double min_val = params_.range_min;
  double max_val = params_.range_max;
  if (!params_.fix_range) {
    const auto [min_it, max_it] = std::ranges::minmax_element(vals);
    min_val = static_cast<double>(*min_it);
    max_val = static_cast<double>(*max_it);
  }
  if (max_val <= min_val) {
    max_val = min_val + 1.0;
  }

  const double width = (max_val - min_val) / static_cast<double>(nbins);
  std::vector<double> centers(static_cast<std::size_t>(nbins), 0.0);
  std::vector<double> counts(static_cast<std::size_t>(nbins), 0.0);
  std::vector<double> density(static_cast<std::size_t>(nbins), 0.0);
  for (int bin = 0; bin < nbins; ++bin) {
    centers[static_cast<std::size_t>(bin)] = min_val + (static_cast<double>(bin) + 0.5) * width;
  }

  double mean = 0.0;
  double m2_acc = 0.0;
  std::size_t finite_count = 0U;
  std::size_t in_range_count = 0U;
  for (const float raw : vals) {
    const auto val = static_cast<double>(raw);
    if (!std::isfinite(val)) {
      continue;
    }
    ++finite_count;
    const double delta = val - mean;
    mean += delta / static_cast<double>(finite_count);
    m2_acc += delta * (val - mean);
    if (val < min_val || val > max_val) {
      continue;
    }
    const auto bin = std::min(nbins - 1, std::max(0, static_cast<int>((val - min_val) / width)));
    counts[static_cast<std::size_t>(bin)] += 1.0;
    ++in_range_count;
  }

  const double norm = static_cast<double>(in_range_count) * width;
  for (int bin = 0; bin < nbins; ++bin) {
    density[static_cast<std::size_t>(bin)] =
        norm > 0.0 ? counts[static_cast<std::size_t>(bin)] / norm : 0.0;
  }

  const double var =
      finite_count > 0U ? std::max(0.0, m2_acc / static_cast<double>(finite_count)) : 0.0;

  DataTable table{};
  table.title = "Histogram: " + params_.property_name;
  table.x_label = params_.property_name;
  table.y_label = "Count";
  table.column_names = {"bin_center", "count", "density"};
  table.columns["bin_center"] = std::move(centers);
  table.columns["count"] = std::move(counts);
  table.columns["density"] = std::move(density);

  state.mutableTables().insert_or_assign(params_.table_name, std::move(table));
  state.setAttribute("histogram.mean", mean);
  state.setAttribute("histogram.std", std::sqrt(var));
}

// ============================================================================
// SpatialBinningModifier
// ============================================================================

std::uint64_t SpatialBinningModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(params_.property_name));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.component));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.axis));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.num_bins));
  seed = hashCombine64(seed, fnv1a64(params_.table_name));
  return seed;
}

void SpatialBinningModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const auto &cell = state.cell();
  const std::size_t natoms = cell.atomCount();
  const int nbins = std::max(1, params_.num_bins);
  const int axis = std::clamp(params_.axis, 0, 2);
  if (natoms == 0U) {
    return;
  }

  std::vector<float> prop_vals;
  if (!params_.property_name.empty()) {
    prop_vals = extractFilteredScalars(cell, params_.property_name, params_.component, false);
  }
  const bool has_prop = (prop_vals.size() == natoms);

  const auto &lat = cell.latticeVectors();
  const auto axis_len = static_cast<double>(math::norm(lat[axis]));
  const double bin_vol = static_cast<double>(cell.volume()) / static_cast<double>(nbins);

  std::vector<double> positions(static_cast<std::size_t>(nbins), 0.0);
  std::vector<double> counts(static_cast<std::size_t>(nbins), 0.0);
  std::vector<double> sums(static_cast<std::size_t>(nbins), 0.0);
  for (int bin = 0; bin < nbins; ++bin) {
    positions[static_cast<std::size_t>(bin)] =
        (static_cast<double>(bin) + 0.5) * axis_len / static_cast<double>(nbins);
  }

  const auto &inv_lat = cell.inverseLatticeVectors();
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    const auto frac = inv_lat * cell.atoms()[idx].position();
    auto coord = static_cast<double>(frac.z());
    if (axis == 0) {
      coord = static_cast<double>(frac.x());
    } else if (axis == 1) {
      coord = static_cast<double>(frac.y());
    }
    coord -= std::floor(coord);
    if (!std::isfinite(coord)) {
      continue;
    }
    const auto bin =
        std::min(nbins - 1, std::max(0, static_cast<int>(coord * static_cast<double>(nbins))));
    counts[static_cast<std::size_t>(bin)] += 1.0;
    if (has_prop && std::isfinite(prop_vals[idx])) {
      sums[static_cast<std::size_t>(bin)] += static_cast<double>(prop_vals[idx]);
    }
  }

  std::vector<double> means(static_cast<std::size_t>(nbins), 0.0);
  std::vector<double> density(static_cast<std::size_t>(nbins), 0.0);
  for (int bin = 0; bin < nbins; ++bin) {
    const auto ubin = static_cast<std::size_t>(bin);
    means[ubin] = (has_prop && counts[ubin] > 0.0) ? sums[ubin] / counts[ubin] : 0.0;
    density[ubin] = bin_vol > 0.0 ? counts[ubin] / bin_vol : 0.0;
  }

  DataTable table{};
  table.title = "Spatial Binning";
  table.x_label = "Position (A)";
  table.y_label = has_prop ? params_.property_name : "Number Density (A^-3)";
  table.column_names = {"position_a", "mean", "count", "density"};
  table.columns["position_a"] = std::move(positions);
  table.columns["mean"] = std::move(means);
  table.columns["count"] = std::move(counts);
  table.columns["density"] = std::move(density);

  state.mutableTables().insert_or_assign(params_.table_name, std::move(table));
}

// ============================================================================
// UnwrapTrajectoriesModifier
// ============================================================================

std::uint64_t UnwrapTrajectoriesModifier::paramHash() const noexcept { return fnv1a64(typeId()); }

void UnwrapTrajectoriesModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  if (ctx.trajectory == nullptr || ctx.trajectory->getFrameCount() <= 1U || ctx.frame_index == 0U) {
    state.setAttribute("trajectory.unwrapped", true);
    return;
  }

  const std::size_t target_frame = std::min(ctx.frame_index, ctx.trajectory->getFrameCount() - 1U);
  const auto &frame0 = ctx.trajectory->getFrame(0U);
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  if (frame0.atomCount() != natoms) {
    return;
  }

  std::vector<math::Vector3<double>> unwrapped(natoms);
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    const auto pos = frame0.atoms()[idx].position();
    unwrapped[idx] = {static_cast<double>(pos.x()), static_cast<double>(pos.y()),
                      static_cast<double>(pos.z())};
  }

  for (std::size_t f_idx = 1U; f_idx <= target_frame; ++f_idx) {
    const auto &prev = ctx.trajectory->getFrame(f_idx - 1U);
    const auto &curr = ctx.trajectory->getFrame(f_idx);
    if (prev.atomCount() != natoms || curr.atomCount() != natoms) {
      break;
    }
    for (std::size_t idx = 0U; idx < natoms; ++idx) {
      const auto delta =
          curr.minimumImage(curr.atoms()[idx].position() - prev.atoms()[idx].position());
      unwrapped[idx].x() += static_cast<double>(delta.x());
      unwrapped[idx].y() += static_cast<double>(delta.y());
      unwrapped[idx].z() += static_cast<double>(delta.z());
    }
  }

  auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    atoms[idx].setPosition({static_cast<real_t>(unwrapped[idx].x()),
                            static_cast<real_t>(unwrapped[idx].y()),
                            static_cast<real_t>(unwrapped[idx].z())});
  }
  state.setAttribute("trajectory.unwrapped", true);
}

// ============================================================================
// TimeAveragingModifier
// ============================================================================

std::uint64_t TimeAveragingModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(params_.property_name));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.start_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.end_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.stride));
  seed = hashCombine64(seed, fnv1a64(params_.output_property));
  return seed;
}

void TimeAveragingModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  if (ctx.trajectory == nullptr || ctx.trajectory->getFrameCount() == 0U) {
    return;
  }
  const auto [begin, end] =
      clampFrameRange(ctx.trajectory->getFrameCount(), params_.start_frame, params_.end_frame);
  const std::size_t step = static_cast<std::size_t>(std::max(1, params_.stride));
  if (begin >= end) {
    return;
  }

  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  std::vector<double> atom_sum(natoms, 0.0);
  std::int64_t per_atom_frame_count = 0;
  double mean = 0.0;
  double m2_acc = 0.0;
  std::int64_t frame_count = 0;

  for (std::size_t f_idx = begin; f_idx < end; f_idx += step) {
    const auto &frame = ctx.trajectory->getFrame(f_idx);
    const double val = extractFrameScalar(frame, params_.property_name);
    ++frame_count;
    const double delta = val - mean;
    mean += delta / static_cast<double>(frame_count);
    m2_acc += delta * (val - mean);

    if (const auto *col = frame.properties().find(params_.property_name);
        col != nullptr && col->rowCount() == natoms) {
      std::vector<float> vals;
      col->extractScalarValues(vals, -1);
      if (vals.size() == natoms) {
        ++per_atom_frame_count;
        for (std::size_t idx = 0U; idx < natoms; ++idx) {
          atom_sum[idx] += static_cast<double>(vals[idx]);
        }
      }
    }
  }

  if (frame_count == 0) {
    return;
  }
  const double var = std::max(0.0, m2_acc / static_cast<double>(frame_count));

  if (per_atom_frame_count > 0 && natoms > 0U) {
    const double inv_atom_n = 1.0 / static_cast<double>(per_atom_frame_count);
    auto &out_col =
        cell.properties().addColumn(params_.output_property, core::PropertyType::Float32, natoms);
    const auto out_span = out_col.asFloat32();
    for (std::size_t idx = 0U; idx < natoms; ++idx) {
      out_span[idx] = static_cast<float>(atom_sum[idx] * inv_atom_n);
    }
  }

  state.setAttribute("time_avg.mean", mean);
  state.setAttribute("time_avg.std", std::sqrt(var));
  state.setAttribute("time_avg.frame_count", frame_count);
}

// ============================================================================
// TimeSeriesModifier
// ============================================================================

std::uint64_t TimeSeriesModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(params_.quantity));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.start_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.end_frame));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.stride));
  seed = hashCombine64(seed, fnv1a64(params_.table_name));
  return seed;
}

void TimeSeriesModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  if (ctx.trajectory == nullptr || ctx.trajectory->getFrameCount() == 0U) {
    return;
  }
  const auto [begin, end] =
      clampFrameRange(ctx.trajectory->getFrameCount(), params_.start_frame, params_.end_frame);
  const std::size_t step = static_cast<std::size_t>(std::max(1, params_.stride));
  if (begin >= end) {
    return;
  }

  std::vector<double> frames;
  std::vector<double> values;
  for (std::size_t f_idx = begin; f_idx < end; f_idx += step) {
    frames.push_back(static_cast<double>(f_idx));
    values.push_back(extractFrameScalar(ctx.trajectory->getFrame(f_idx), params_.quantity));
  }

  DataTable table{};
  table.title = "Time Series: " + params_.quantity;
  table.x_label = "Frame";
  table.y_label = params_.quantity;
  table.column_names = {"frame", params_.quantity};
  table.columns["frame"] = std::move(frames);
  table.columns[params_.quantity] = std::move(values);

  state.mutableTables().insert_or_assign(params_.table_name, std::move(table));
}

// ============================================================================
// VoronoiAnalysisModifier
// ============================================================================

std::uint64_t VoronoiAnalysisModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.use_radical ? 1U : 0U));
  seed = hashCombine64(seed, fnv1a64(params_.table_name));
  return seed;
}

void VoronoiAnalysisModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  if (natoms == 0U) {
    return;
  }

  const auto vdata = calculators::VoronoiCalculator::computeVoronoiCells(cell, params_.use_radical);
  const std::size_t count = std::min(natoms, vdata.volumes.size());

  auto &vol_col =
      cell.properties().addColumn("Voronoi Volume", core::PropertyType::Float32, natoms, {}, "A^3");
  auto &sph_col =
      cell.properties().addColumn("Voronoi Sphericity", core::PropertyType::Float32, natoms);
  auto &cn_col = cell.properties().addColumn("Voronoi Coordination", core::PropertyType::Int32,
                                             natoms, {}, "count");
  const auto vol_span = vol_col.asFloat32();
  const auto sph_span = sph_col.asFloat32();
  const auto cn_span = cn_col.asInt32();
  std::ranges::fill(vol_span, 0.0F);
  std::ranges::fill(sph_span, 0.0F);
  std::ranges::fill(cn_span, 0);

  std::vector<double> col_idx(count, 0.0);
  std::vector<double> col_vol(count, 0.0);
  std::vector<double> col_cn(count, 0.0);
  std::vector<double> col_sph(count, 0.0);

  double total_volume = 0.0;
  double total_cn = 0.0;
  for (std::size_t idx = 0U; idx < count; ++idx) {
    const auto vol = static_cast<double>(vdata.volumes[idx]);
    const auto sph =
        idx < vdata.sphericities.size() ? static_cast<double>(vdata.sphericities[idx]) : 0.0;
    const int coord_num = idx < vdata.coordination_numbers.size() ? vdata.coordination_numbers[idx] : 0;

    vol_span[idx] = static_cast<float>(vol);
    sph_span[idx] = static_cast<float>(sph);
    cn_span[idx] = static_cast<std::int32_t>(coord_num);

    col_idx[idx] = static_cast<double>(idx);
    col_vol[idx] = vol;
    col_cn[idx] = static_cast<double>(coord_num);
    col_sph[idx] = sph;

    total_volume += vol;
    total_cn += static_cast<double>(coord_num);
  }

  DataTable table{};
  table.title = params_.use_radical ? "Radical Voronoi Analysis" : "Voronoi Analysis";
  table.x_label = "Atom Index";
  table.y_label = "Voronoi Volume (A^3)";
  table.column_names = {"atom_index", "volume_a3", "coordination", "sphericity"};
  table.columns["atom_index"] = std::move(col_idx);
  table.columns["volume_a3"] = std::move(col_vol);
  table.columns["coordination"] = std::move(col_cn);
  table.columns["sphericity"] = std::move(col_sph);
  state.mutableTables().insert_or_assign(params_.table_name, std::move(table));

  state.setAttribute("voronoi.total_volume", total_volume);
  state.setAttribute("voronoi.mean_volume",
                     count > 0U ? total_volume / static_cast<double>(count) : 0.0);
  state.setAttribute("voronoi.mean_coordination",
                     count > 0U ? total_cn / static_cast<double>(count) : 0.0);
}

// ============================================================================
// ClusterAnalysisModifier
// ============================================================================

namespace {

[[nodiscard]] std::size_t findRoot(std::vector<std::size_t> &parent, std::size_t node) noexcept {
  while (parent[node] != node) {
    parent[node] = parent[parent[node]];
    node = parent[node];
  }
  return node;
}

void uniteSets(std::vector<std::size_t> &parent, std::vector<std::size_t> &sizes, std::size_t idx_a,
               std::size_t idx_b) noexcept {
  std::size_t root_a = findRoot(parent, idx_a);
  std::size_t root_b = findRoot(parent, idx_b);
  if (root_a == root_b) {
    return;
  }
  if (sizes[root_a] < sizes[root_b]) {
    std::swap(root_a, root_b);
  }
  parent[root_b] = root_a;
  sizes[root_a] += sizes[root_b];
}

struct ClusterMetric {
  std::size_t root{0U};
  std::vector<std::size_t> members;
  std::array<double, 3> com{0.0, 0.0, 0.0};
  double rg{0.0};
};

[[nodiscard]] ClusterMetric computeClusterGeometry(const core::Cell &cell,
                                                   std::size_t root,
                                                   std::vector<std::size_t> members) {
  ClusterMetric metric{};
  metric.root = root;
  metric.members = std::move(members);
  if (metric.members.empty()) {
    return metric;
  }

  const auto &atoms = cell.atoms();
  const auto &anchor = atoms[metric.members.front()].position();
  const auto &lat = cell.latticeVectors();
  const auto &inv_lat = cell.inverseLatticeVectors();

  std::vector<std::array<double, 3>> unwrapped;
  unwrapped.reserve(metric.members.size());
  double sum_x = 0.0;
  double sum_y = 0.0;
  double sum_z = 0.0;

  for (const std::size_t idx : metric.members) {
    const auto delta = atoms[idx].position() - anchor;
    auto dfrac = inv_lat * delta;
    dfrac.x() -= std::round(dfrac.x());
    dfrac.y() -= std::round(dfrac.y());
    dfrac.z() -= std::round(dfrac.z());
    const auto mic = lat * dfrac;
    const std::array<double, 3> pos{
        static_cast<double>(anchor.x() + mic.x()),
        static_cast<double>(anchor.y() + mic.y()),
        static_cast<double>(anchor.z() + mic.z()),
    };
    sum_x += pos[0];
    sum_y += pos[1];
    sum_z += pos[2];
    unwrapped.push_back(pos);
  }

  const auto inv_n = 1.0 / static_cast<double>(unwrapped.size());
  metric.com = {sum_x * inv_n, sum_y * inv_n, sum_z * inv_n};

  double rg2 = 0.0;
  for (const auto &pos : unwrapped) {
    const double delta_x = pos[0] - metric.com[0];
    const double delta_y = pos[1] - metric.com[1];
    const double delta_z = pos[2] - metric.com[2];
    rg2 += delta_x * delta_x + delta_y * delta_y + delta_z * delta_z;
  }
  metric.rg = std::sqrt(rg2 * inv_n);
  return metric;
}

[[nodiscard]] std::vector<std::uint8_t> buildClusterActiveMask(const core::Cell &cell,
                                                               bool only_selected) {
  const std::size_t natoms = cell.atomCount();
  std::vector<std::uint8_t> active(natoms, 1U);
  if (!only_selected) {
    return active;
  }
  const auto *sel = cell.properties().find("Selection");
  if (sel == nullptr) {
    return active;
  }
  const auto sel_span = sel->tryAs<std::uint8_t>();
  if (!sel_span.has_value() || sel_span->size() != natoms) {
    return active;
  }
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    active[idx] = ((*sel_span)[idx] != 0U) ? 1U : 0U;
  }
  return active;
}

} // namespace

std::uint64_t ClusterAnalysisModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashDouble(seed, params_.cutoff);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.sort_by_size ? 1U : 0U));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.only_selected ? 1U : 0U));
  seed = hashCombine64(seed, fnv1a64(params_.table_name));
  return seed;
}

void ClusterAnalysisModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t natoms = cell.atomCount();
  if (natoms == 0U || params_.cutoff <= 0.0) {
    return;
  }

  const auto active = buildClusterActiveMask(cell, params_.only_selected);

  std::vector<std::size_t> parent(natoms, 0U);
  std::ranges::iota(parent, 0U);
  std::vector<std::size_t> sizes(natoms, 1U);

  const auto cutoff_r = static_cast<real_t>(params_.cutoff);
  calculators::detail::forEachPairWithin(
      cell, cutoff_r, true,
      [&](std::size_t atom_a, std::size_t atom_b, real_t /*r2*/,
          const math::Vector3<real_t> & /*rij*/) {
        if (active[atom_a] != 0U && active[atom_b] != 0U) {
          uniteSets(parent, sizes, atom_a, atom_b);
        }
      });

  std::map<std::size_t, std::vector<std::size_t>> grouped;
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    if (active[idx] != 0U) {
      grouped[findRoot(parent, idx)].push_back(idx);
    }
  }

  std::vector<ClusterMetric> clusters;
  clusters.reserve(grouped.size());
  for (auto &[root, members] : grouped) {
    clusters.push_back(computeClusterGeometry(cell, root, std::move(members)));
  }

  if (params_.sort_by_size) {
    std::ranges::sort(clusters, [](const ClusterMetric &lhs, const ClusterMetric &rhs) {
      if (lhs.members.size() != rhs.members.size()) {
        return lhs.members.size() > rhs.members.size();
      }
      return lhs.root < rhs.root;
    });
  }

  auto &id_col = cell.properties().addColumn("Cluster", core::PropertyType::Int32, natoms);
  auto &sz_col = cell.properties().addColumn("Cluster Size", core::PropertyType::Int32, natoms);
  const auto atom_cluster_id = id_col.asInt32();
  const auto atom_cluster_size = sz_col.asInt32();
  std::ranges::fill(atom_cluster_id, 0);
  std::ranges::fill(atom_cluster_size, 0);

  std::vector<double> col_id;
  std::vector<double> col_size;
  std::vector<double> col_cx;
  std::vector<double> col_cy;
  std::vector<double> col_cz;
  std::vector<double> col_rg;
  col_id.reserve(clusters.size());
  col_size.reserve(clusters.size());
  col_cx.reserve(clusters.size());
  col_cy.reserve(clusters.size());
  col_cz.reserve(clusters.size());
  col_rg.reserve(clusters.size());

  std::size_t largest = 0U;
  for (std::size_t cidx = 0U; cidx < clusters.size(); ++cidx) {
    const auto cid = static_cast<std::int32_t>(cidx + 1U);
    const auto csize = static_cast<std::int32_t>(clusters[cidx].members.size());
    largest = std::max(largest, clusters[cidx].members.size());
    for (const std::size_t aidx : clusters[cidx].members) {
      atom_cluster_id[aidx] = cid;
      atom_cluster_size[aidx] = csize;
    }
    col_id.push_back(static_cast<double>(cid));
    col_size.push_back(static_cast<double>(csize));
    col_cx.push_back(clusters[cidx].com[0]);
    col_cy.push_back(clusters[cidx].com[1]);
    col_cz.push_back(clusters[cidx].com[2]);
    col_rg.push_back(clusters[cidx].rg);
  }

  DataTable table{};
  table.title = "Cluster Analysis";
  table.x_label = "Cluster ID";
  table.y_label = "Cluster Size (atoms)";
  table.column_names = {"cluster_id", "size", "com_x", "com_y", "com_z", "rg"};
  table.columns["cluster_id"] = std::move(col_id);
  table.columns["size"] = std::move(col_size);
  table.columns["com_x"] = std::move(col_cx);
  table.columns["com_y"] = std::move(col_cy);
  table.columns["com_z"] = std::move(col_cz);
  table.columns["rg"] = std::move(col_rg);
  state.mutableTables().insert_or_assign(params_.table_name, std::move(table));

  state.setAttribute("cluster.count", static_cast<double>(clusters.size()));
  state.setAttribute("cluster.largest_size", static_cast<double>(largest));
}

} // namespace correlation::pipeline
