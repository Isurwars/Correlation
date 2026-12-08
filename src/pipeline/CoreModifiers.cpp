/**
 * @file CoreModifiers.cpp
 * @brief Implementations of the 14 OVITO-parity core selection, property, color, geometric,
 * periodic-wrapping, slicing, and dataset-combination modifiers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/CoreModifiers.hpp"
#include "core/PropertyTable.hpp"
#include "pipeline/ExpressionVM.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::pipeline {

namespace {

[[nodiscard]] float toFloat(real_t val) noexcept {
  if constexpr (std::is_same_v<real_t, float>) {
    return val;
  } else {
    return static_cast<float>(val);
  }
}

[[nodiscard]] std::uint64_t hashBool(std::uint64_t seed, bool flag) noexcept {
  return hashCombine64(seed, flag ? 1ULL : 0ULL);
}

[[nodiscard]] double readPropertyScalar(const core::PropertyColumn &col, std::size_t row,
                                        std::size_t comp) noexcept {
  const std::size_t stride = col.componentCount();
  const std::size_t flat = (row * stride) + std::min(comp, stride - 1U);
  switch (col.type()) {
  case core::PropertyType::Float32:
  case core::PropertyType::Vec3f:
  case core::PropertyType::Quat4f:
  case core::PropertyType::SymTensor6f:
    return static_cast<double>(col.asFloat32()[flat]);
  case core::PropertyType::Float64:
    return col.asFloat64()[flat];
  case core::PropertyType::Int32:
    return static_cast<double>(col.asInt32()[flat]);
  case core::PropertyType::UInt8:
    return static_cast<double>(col.asUInt8()[flat]);
  }
  return 0.0;
}

void copyFilteredColumn(const core::PropertyColumn &src, const std::vector<std::size_t> &keep,
                        core::PropertyTable &dst_table) {
  auto &dst = dst_table.addColumn(src.name(), src.type(), keep.size(), src.componentNames(),
                                  src.unit());
  const std::size_t stride = src.componentCount();
  switch (src.type()) {
  case core::PropertyType::Float32:
  case core::PropertyType::Vec3f:
  case core::PropertyType::Quat4f:
  case core::PropertyType::SymTensor6f: {
    const auto src_span = src.asFloat32();
    const auto dst_span = dst.asFloat32();
    for (std::size_t out_i = 0U; out_i < keep.size(); ++out_i) {
      for (std::size_t comp = 0U; comp < stride; ++comp) {
        dst_span[(out_i * stride) + comp] = src_span[(keep[out_i] * stride) + comp];
      }
    }
    break;
  }
  case core::PropertyType::Float64: {
    const auto src_span = src.asFloat64();
    const auto dst_span = dst.asFloat64();
    for (std::size_t out_i = 0U; out_i < keep.size(); ++out_i) {
      dst_span[out_i] = src_span[keep[out_i]];
    }
    break;
  }
  case core::PropertyType::Int32: {
    const auto src_span = src.asInt32();
    const auto dst_span = dst.asInt32();
    for (std::size_t out_i = 0U; out_i < keep.size(); ++out_i) {
      dst_span[out_i] = src_span[keep[out_i]];
    }
    break;
  }
  case core::PropertyType::UInt8: {
    const auto src_span = src.asUInt8();
    const auto dst_span = dst.asUInt8();
    for (std::size_t out_i = 0U; out_i < keep.size(); ++out_i) {
      dst_span[out_i] = src_span[keep[out_i]];
    }
    break;
  }
  }
}

void compactCellByIndices(core::Cell &cell, const std::vector<std::size_t> &keep) {
  const auto &lat = cell.latticeVectors();
  core::Cell filtered(lat[0], lat[1], lat[2]);
  const auto &old_atoms = cell.atoms();
  const bool has_vel = cell.hasVelocities();

  for (std::size_t out_i = 0U; out_i < keep.size(); ++out_i) {
    const std::size_t src_i = keep[out_i];
    filtered.addAtom(old_atoms[src_i].element().symbol, old_atoms[src_i].position());
    if (has_vel) {
      filtered.setAtomVelocity(out_i, cell.atomVelocity(src_i));
    }
  }

  for (const auto &col_name : cell.properties().columnNames()) {
    if (const auto *src_col = cell.properties().find(col_name); src_col != nullptr) {
      copyFilteredColumn(*src_col, keep, filtered.properties());
    }
  }
  cell = std::move(filtered);
}

[[nodiscard]] std::array<float, 3> sampleColormap(std::string_view name, double norm_t) noexcept {
  const double clamped = std::clamp(norm_t, 0.0, 1.0);
  if (name == "grayscale") {
    const auto gray = static_cast<float>(clamped);
    return {gray, gray, gray};
  }
  if (name == "coolwarm") {
    constexpr std::array<std::array<float, 3>, 3> K_STOPS{
        {{0.23F, 0.30F, 0.75F}, {0.87F, 0.87F, 0.87F}, {0.71F, 0.02F, 0.15F}}};
    const double scaled = clamped * 2.0;
    const std::size_t idx = (scaled >= 1.0) ? 1U : 0U;
    const auto frac = static_cast<float>(scaled - static_cast<double>(idx));
    return {
        K_STOPS.at(idx)[0] + (frac * (K_STOPS.at(idx + 1U)[0] - K_STOPS.at(idx)[0])),
        K_STOPS.at(idx)[1] + (frac * (K_STOPS.at(idx + 1U)[1] - K_STOPS.at(idx)[1])),
        K_STOPS.at(idx)[2] + (frac * (K_STOPS.at(idx + 1U)[2] - K_STOPS.at(idx)[2])),
    };
  }
  // 5-stop Viridis / Plasma approximation
  constexpr std::array<std::array<float, 3>, 5> K_VIRIDIS{{
      {0.267F, 0.005F, 0.329F},
      {0.230F, 0.322F, 0.546F},
      {0.128F, 0.567F, 0.551F},
      {0.369F, 0.789F, 0.383F},
      {0.993F, 0.906F, 0.144F},
  }};
  constexpr std::array<std::array<float, 3>, 5> K_PLASMA{{
      {0.050F, 0.030F, 0.528F},
      {0.494F, 0.012F, 0.658F},
      {0.798F, 0.280F, 0.470F},
      {0.973F, 0.586F, 0.254F},
      {0.940F, 0.975F, 0.131F},
  }};
  const auto &lut = (name == "plasma") ? K_PLASMA : K_VIRIDIS;
  const double scaled = clamped * 4.0;
  const std::size_t idx = std::min<std::size_t>(3U, static_cast<std::size_t>(scaled));
  const auto frac = static_cast<float>(scaled - static_cast<double>(idx));
  return {
      lut.at(idx)[0] + (frac * (lut.at(idx + 1U)[0] - lut.at(idx)[0])),
      lut.at(idx)[1] + (frac * (lut.at(idx + 1U)[1] - lut.at(idx)[1])),
      lut.at(idx)[2] + (frac * (lut.at(idx + 1U)[2] - lut.at(idx)[2])),
  };
}

} // namespace

// -----------------------------------------------------------------------------
// 1. ExpressionSelectionModifier
// -----------------------------------------------------------------------------

std::uint64_t ExpressionSelectionModifier::paramHash() const noexcept {
  return hashCombine64(fnv1a64(typeId()), fnv1a64(expression_));
}

void ExpressionSelectionModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  const auto compiled = ExpressionVM::compile(expression_);
  if (!compiled.has_value()) {
    throw std::invalid_argument("ExpressionSelectionModifier syntax error: " + compiled.error());
  }
  const auto values = compiled->evaluatePerAtom(state.cell(), ctx.frame_index);
  auto &cell = state.mutableCell();
  auto &col = cell.properties().addColumn("Selection", core::PropertyType::UInt8, cell.atomCount());
  const auto sel = col.asUInt8();
  std::int64_t count = 0;
  for (std::size_t idx = 0U; idx < values.size(); ++idx) {
    sel[idx] = (values[idx] != 0.0) ? 1U : 0U;
    count += static_cast<std::int64_t>(sel[idx]);
  }
  state.setAttribute("selection.count", count);
}

// -----------------------------------------------------------------------------
// 2. SelectTypeModifier
// -----------------------------------------------------------------------------

std::uint64_t SelectTypeModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  for (const auto &sym : element_symbols_) {
    seed = hashCombine64(seed, fnv1a64(sym));
  }
  return seed;
}

void SelectTypeModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  auto &col = cell.properties().addColumn("Selection", core::PropertyType::UInt8, cell.atomCount());
  const auto sel = col.asUInt8();
  const auto &atoms = cell.atoms();
  std::int64_t count = 0;
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const bool matched = std::ranges::find(element_symbols_, atoms[idx].element().symbol) !=
                         element_symbols_.end();
    sel[idx] = matched ? 1U : 0U;
    count += static_cast<std::int64_t>(sel[idx]);
  }
  state.setAttribute("selection.count", count);
}

// -----------------------------------------------------------------------------
// 3. ExpandSelectionModifier
// -----------------------------------------------------------------------------

std::uint64_t ExpandSelectionModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashDouble(seed, cutoff_radius_);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(num_iterations_));
  return seed;
}

void ExpandSelectionModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const auto *existing = cell.properties().find("Selection");
  if (existing == nullptr || existing->type() != core::PropertyType::UInt8) {
    return;
  }
  const auto &atoms = cell.atoms();
  const std::size_t n_atoms = atoms.size();
  const double cut_sq = cutoff_radius_ * cutoff_radius_;
  std::vector<std::uint8_t> current(existing->asUInt8().begin(), existing->asUInt8().end());
  std::vector<std::uint8_t> next_sel = current;

  for (std::size_t iter = 0U; iter < num_iterations_; ++iter) {
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      if (current[idx] == 0U) {
        continue;
      }
      for (std::size_t jdx = 0U; jdx < n_atoms; ++jdx) {
        if (next_sel[jdx] != 0U) {
          continue;
        }
        const auto diff = cell.minimumImage(atoms[jdx].position() - atoms[idx].position());
        if (static_cast<double>(math::dot(diff, diff)) <= cut_sq) {
          next_sel[jdx] = 1U;
        }
      }
    }
    current = next_sel;
  }

  auto &col = cell.properties().addColumn("Selection", core::PropertyType::UInt8, n_atoms);
  const auto out = col.asUInt8();
  std::int64_t count = 0;
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    out[idx] = current[idx];
    count += static_cast<std::int64_t>(current[idx]);
  }
  state.setAttribute("selection.count", count);
}

// -----------------------------------------------------------------------------
// 4. InvertSelectionModifier
// -----------------------------------------------------------------------------

std::uint64_t InvertSelectionModifier::paramHash() const noexcept { return fnv1a64(typeId()); }

void InvertSelectionModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t n_atoms = cell.atomCount();
  std::vector<std::uint8_t> inverted(n_atoms, 1U);
  if (const auto *existing = cell.properties().find("Selection");
      existing != nullptr && existing->type() == core::PropertyType::UInt8) {
    const auto span = existing->asUInt8();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      inverted[idx] = (span[idx] != 0U) ? 0U : 1U;
    }
  }
  auto &col = cell.properties().addColumn("Selection", core::PropertyType::UInt8, n_atoms);
  const auto out = col.asUInt8();
  std::int64_t count = 0;
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    out[idx] = inverted[idx];
    count += static_cast<std::int64_t>(inverted[idx]);
  }
  state.setAttribute("selection.count", count);
}

// -----------------------------------------------------------------------------
// 5. DeleteSelectedModifier
// -----------------------------------------------------------------------------

std::uint64_t DeleteSelectedModifier::paramHash() const noexcept { return fnv1a64(typeId()); }

void DeleteSelectedModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const auto *sel_col = state.cell().properties().find("Selection");
  if (sel_col == nullptr || sel_col->type() != core::PropertyType::UInt8) {
    return;
  }
  const auto sel = sel_col->asUInt8();
  std::vector<std::size_t> keep;
  keep.reserve(sel.size());
  for (std::size_t idx = 0U; idx < sel.size(); ++idx) {
    if (sel[idx] == 0U) {
      keep.push_back(idx);
    }
  }
  const std::size_t deleted = sel.size() - keep.size();
  if (deleted > 0U) {
    compactCellByIndices(state.mutableCell(), keep);
  }
  state.setAttribute("delete.count", static_cast<std::int64_t>(deleted));
  state.setAttribute("selection.count", static_cast<std::int64_t>(0));
}

// -----------------------------------------------------------------------------
// 6. ComputePropertyModifier
// -----------------------------------------------------------------------------

std::uint64_t ComputePropertyModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(output_property_));
  seed = hashCombine64(seed, fnv1a64(expression_));
  return hashBool(seed, only_selected_);
}

void ComputePropertyModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  const auto compiled = ExpressionVM::compile(expression_);
  if (!compiled.has_value()) {
    throw std::invalid_argument("ComputePropertyModifier syntax error: " + compiled.error());
  }
  const auto values = compiled->evaluatePerAtom(state.cell(), ctx.frame_index);
  auto &cell = state.mutableCell();
  const auto *sel_col = only_selected_ ? cell.properties().find("Selection") : nullptr;
  auto &col = cell.properties().addColumn(output_property_, core::PropertyType::Float32,
                                          cell.atomCount());
  const auto out = col.asFloat32();
  for (std::size_t idx = 0U; idx < values.size(); ++idx) {
    if (sel_col != nullptr && sel_col->type() == core::PropertyType::UInt8 &&
        sel_col->asUInt8()[idx] == 0U) {
      continue;
    }
    out[idx] = static_cast<float>(values[idx]);
  }
}

// -----------------------------------------------------------------------------
// 7. ColorCodingModifier
// -----------------------------------------------------------------------------

std::uint64_t ColorCodingModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(params_.source_property));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.component));
  seed = hashDouble(seed, params_.min_value);
  seed = hashDouble(seed, params_.max_value);
  seed = hashBool(seed, params_.auto_range);
  return hashCombine64(seed, fnv1a64(params_.colormap));
}

void ColorCodingModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const auto *src = state.cell().properties().find(params_.source_property);
  if (src == nullptr) {
    return;
  }
  const std::size_t n_atoms = state.cell().atomCount();
  std::vector<double> vals(n_atoms, 0.0);
  double lo_val = params_.min_value;
  double hi_val = params_.max_value;
  if (params_.auto_range && n_atoms > 0U) {
    lo_val = std::numeric_limits<double>::infinity();
    hi_val = -std::numeric_limits<double>::infinity();
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      vals[idx] = readPropertyScalar(*src, idx, params_.component);
      lo_val = std::min(lo_val, vals[idx]);
      hi_val = std::max(hi_val, vals[idx]);
    }
  } else {
    for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
      vals[idx] = readPropertyScalar(*src, idx, params_.component);
    }
  }
  const double span_val = (hi_val > lo_val + 1e-12) ? (hi_val - lo_val) : 1.0;

  auto &cell = state.mutableCell();
  auto &color_col = cell.properties().addColumn("Color", core::PropertyType::Vec3f, n_atoms,
                                                {"R", "G", "B"});
  const auto rgb_out = color_col.asFloat32();
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    const auto rgb = sampleColormap(params_.colormap, (vals[idx] - lo_val) / span_val);
    rgb_out[(idx * 3U) + 0U] = rgb[0];
    rgb_out[(idx * 3U) + 1U] = rgb[1];
    rgb_out[(idx * 3U) + 2U] = rgb[2];
  }
}

// -----------------------------------------------------------------------------
// 8. AssignColorModifier
// -----------------------------------------------------------------------------

std::uint64_t AssignColorModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashFloat(seed, color_[0]);
  seed = hashFloat(seed, color_[1]);
  seed = hashFloat(seed, color_[2]);
  return hashBool(seed, only_selected_);
}

void AssignColorModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t n_atoms = cell.atomCount();
  const auto *sel_col = only_selected_ ? cell.properties().find("Selection") : nullptr;
  auto &color_col = cell.properties().addColumn("Color", core::PropertyType::Vec3f, n_atoms,
                                                {"R", "G", "B"});
  const auto rgb_out = color_col.asFloat32();
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    if (sel_col != nullptr && sel_col->type() == core::PropertyType::UInt8 &&
        sel_col->asUInt8()[idx] == 0U) {
      continue;
    }
    rgb_out[(idx * 3U) + 0U] = color_[0];
    rgb_out[(idx * 3U) + 1U] = color_[1];
    rgb_out[(idx * 3U) + 2U] = color_[2];
  }
}

// -----------------------------------------------------------------------------
// 9. FreezePropertyModifier
// -----------------------------------------------------------------------------

std::uint64_t FreezePropertyModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, fnv1a64(source_property_));
  return hashCombine64(seed, fnv1a64(destination_property_));
}

void FreezePropertyModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  if (ctx.reference_cell == nullptr) {
    return;
  }
  const auto *ref_col = ctx.reference_cell->properties().find(source_property_);
  if (ref_col == nullptr || ref_col->rowCount() != state.cell().atomCount()) {
    return;
  }
  const std::string dst_name =
      destination_property_.empty() ? source_property_ : destination_property_;
  std::vector<std::size_t> identity(ref_col->rowCount());
  for (std::size_t idx = 0U; idx < identity.size(); ++idx) {
    identity[idx] = idx;
  }
  auto &dst_table = state.mutableCell().properties();
  copyFilteredColumn(*ref_col, identity, dst_table);
  if (dst_name != source_property_) {
    if (const auto *copied = dst_table.find(source_property_); copied != nullptr) {
      auto &renamed = dst_table.addColumn(dst_name, copied->type(), copied->rowCount(),
                                          copied->componentNames(), copied->unit());
      if (copied->type() == core::PropertyType::Float64) {
        std::ranges::copy(copied->asFloat64(), renamed.asFloat64().begin());
      } else if (copied->type() == core::PropertyType::Int32) {
        std::ranges::copy(copied->asInt32(), renamed.asInt32().begin());
      } else if (copied->type() == core::PropertyType::UInt8) {
        std::ranges::copy(copied->asUInt8(), renamed.asUInt8().begin());
      } else {
        std::ranges::copy(copied->asFloat32(), renamed.asFloat32().begin());
      }
      dst_table.remove(source_property_);
    }
  }
}

// -----------------------------------------------------------------------------
// 10. AffineTransformModifier
// -----------------------------------------------------------------------------

std::uint64_t AffineTransformModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  for (const auto &row : params_.matrix) {
    for (const double val : row) {
      seed = hashDouble(seed, val);
    }
  }
  for (const double val : params_.translation) {
    seed = hashDouble(seed, val);
  }
  seed = hashBool(seed, params_.transform_atoms);
  seed = hashBool(seed, params_.transform_box);
  return hashBool(seed, params_.only_selected);
}

void AffineTransformModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const auto transform_vec = [&](const math::Vector3<real_t> &vec, bool add_trans) {
    const auto vx_d = static_cast<double>(vec.x());
    const auto vy_d = static_cast<double>(vec.y());
    const auto vz_d = static_cast<double>(vec.z());
    const double out_x = (params_.matrix[0][0] * vx_d) + (params_.matrix[0][1] * vy_d) +
                         (params_.matrix[0][2] * vz_d) +
                         (add_trans ? params_.translation[0] : 0.0);
    const double out_y = (params_.matrix[1][0] * vx_d) + (params_.matrix[1][1] * vy_d) +
                         (params_.matrix[1][2] * vz_d) +
                         (add_trans ? params_.translation[1] : 0.0);
    const double out_z = (params_.matrix[2][0] * vx_d) + (params_.matrix[2][1] * vy_d) +
                         (params_.matrix[2][2] * vz_d) +
                         (add_trans ? params_.translation[2] : 0.0);
    return math::Vector3<real_t>{static_cast<real_t>(out_x), static_cast<real_t>(out_y),
                                 static_cast<real_t>(out_z)};
  };

  if (params_.transform_box) {
    const auto &lat = cell.latticeVectors();
    core::Cell rebuilt(transform_vec(lat[0], false), transform_vec(lat[1], false),
                       transform_vec(lat[2], false));
    const auto &old_atoms = cell.atoms();
    const bool has_vel = cell.hasVelocities();
    for (std::size_t idx = 0U; idx < old_atoms.size(); ++idx) {
      rebuilt.addAtom(old_atoms[idx].element().symbol, old_atoms[idx].position());
      if (has_vel) {
        rebuilt.setAtomVelocity(idx, cell.atomVelocity(idx));
      }
    }
    rebuilt.properties() = cell.properties();
    cell = std::move(rebuilt);
  }
  if (params_.transform_atoms) {
    const auto *sel_col = params_.only_selected ? cell.properties().find("Selection") : nullptr;
    auto &atoms = cell.atoms();
    for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
      if (sel_col != nullptr && sel_col->type() == core::PropertyType::UInt8 &&
          sel_col->asUInt8()[idx] == 0U) {
        continue;
      }
      atoms[idx].setPosition(transform_vec(atoms[idx].position(), true));
    }
  }
}

// -----------------------------------------------------------------------------
// 11. ReplicateModifier
// -----------------------------------------------------------------------------

std::uint64_t ReplicateModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(rep_x_));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(rep_y_));
  return hashCombine64(seed, static_cast<std::uint64_t>(rep_z_));
}

void ReplicateModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const std::size_t rx_c = std::max<std::size_t>(rep_x_, 1U);
  const std::size_t ry_c = std::max<std::size_t>(rep_y_, 1U);
  const std::size_t rz_c = std::max<std::size_t>(rep_z_, 1U);
  if (rx_c == 1U && ry_c == 1U && rz_c == 1U) {
    return;
  }
  state.mutableCell() = state.cell().replicate(static_cast<int>(rx_c), static_cast<int>(ry_c),
                                               static_cast<int>(rz_c));
}

// -----------------------------------------------------------------------------
// 12. WrapUnwrapPBCModifier
// -----------------------------------------------------------------------------

std::uint64_t WrapUnwrapPBCModifier::paramHash() const noexcept {
  return hashCombine64(fnv1a64(typeId()), static_cast<std::uint64_t>(mode_));
}

void WrapUnwrapPBCModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  auto &cell = state.mutableCell();
  auto &atoms = cell.atoms();
  if (mode_ == PbcWrapMode::Wrap) {
    const auto &inv_lat = cell.inverseLatticeVectors();
    const auto &lat = cell.latticeVectors();
    for (auto &atom : atoms) {
      const auto frac = inv_lat * atom.position();
      const auto fx_w = static_cast<real_t>(static_cast<double>(frac.x()) -
                                            std::floor(static_cast<double>(frac.x())));
      const auto fy_w = static_cast<real_t>(static_cast<double>(frac.y()) -
                                            std::floor(static_cast<double>(frac.y())));
      const auto fz_w = static_cast<real_t>(static_cast<double>(frac.z()) -
                                            std::floor(static_cast<double>(frac.z())));
      atom.setPosition((lat[0] * fx_w) + (lat[1] * fy_w) + (lat[2] * fz_w));
    }
    return;
  }
  if (ctx.reference_cell != nullptr && ctx.reference_cell->atomCount() == atoms.size()) {
    const auto &ref_atoms = ctx.reference_cell->atoms();
    for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
      const auto delta = cell.minimumImage(atoms[idx].position() - ref_atoms[idx].position());
      atoms[idx].setPosition(ref_atoms[idx].position() + delta);
    }
  }
}

// -----------------------------------------------------------------------------
// 13. SlicePlaneModifier
// -----------------------------------------------------------------------------

std::uint64_t SlicePlaneModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashBool(seed, config_.enabled);
  seed = hashFloat(seed, config_.normal.x());
  seed = hashFloat(seed, config_.normal.y());
  seed = hashFloat(seed, config_.normal.z());
  seed = hashFloat(seed, config_.offset);
  seed = hashFloat(seed, config_.slab_width);
  seed = hashBool(seed, config_.invert);
  return hashBool(seed, delete_outside_);
}

void SlicePlaneModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  if (!delete_outside_) {
    state.setSlicePlane(config_);
    return;
  }
  if (!config_.enabled) {
    return;
  }
  const auto &atoms = state.cell().atoms();
  std::vector<std::size_t> keep;
  keep.reserve(atoms.size());
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto &pos = atoms[idx].position();
    const math::Vector3<float> pos_f{toFloat(pos.x()), toFloat(pos.y()), toFloat(pos.z())};
    if (config_.isPointVisible(pos_f)) {
      keep.push_back(idx);
    }
  }
  if (keep.size() < atoms.size()) {
    compactCellByIndices(state.mutableCell(), keep);
  }
}

// -----------------------------------------------------------------------------
// 14. CombineDatasetsModifier
// -----------------------------------------------------------------------------

std::uint64_t CombineDatasetsModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(secondary_cell_.atomCount()));
  return hashDouble(seed, static_cast<double>(secondary_cell_.volume()));
}

void CombineDatasetsModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto &cell = state.mutableCell();
  const std::size_t primary_count = cell.atomCount();
  for (const auto &atom : secondary_cell_.atoms()) {
    cell.addAtom(atom.element().symbol, atom.position());
  }
  auto &tag = cell.properties().addColumn("dataset.id", core::PropertyType::UInt8, cell.atomCount());
  const auto span = tag.asUInt8();
  for (std::size_t idx = 0U; idx < span.size(); ++idx) {
    span[idx] = (idx < primary_count) ? 0U : 1U;
  }
}

} // namespace correlation::pipeline
