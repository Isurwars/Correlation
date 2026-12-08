/**
 * @file PropertyTable.cpp
 * @brief Implementation of cache-aligned SoA PropertyColumn and PropertyTable.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/PropertyTable.hpp"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <sstream>
#include <utility>

namespace correlation::core {

namespace {

[[nodiscard]] std::vector<std::string> defaultComponentNames(PropertyType type) {
  switch (type) {
  case PropertyType::Float32:
  case PropertyType::Float64:
  case PropertyType::Int32:
  case PropertyType::UInt8:
    return {};
  case PropertyType::Vec3f:
    return {"x", "y", "z"};
  case PropertyType::Quat4f:
    return {"w", "x", "y", "z"};
  case PropertyType::SymTensor6f:
    return {"xx", "yy", "zz", "xy", "xz", "yz"};
  }
  return {};
}

[[nodiscard]] PropertyColumn::StorageVariant makeStorage(PropertyType type,
                                                         std::size_t total_elements) {
  switch (type) {
  case PropertyType::Float32:
  case PropertyType::Vec3f:
  case PropertyType::Quat4f:
  case PropertyType::SymTensor6f:
    return AlignedVector<float>(total_elements, 0.0F);
  case PropertyType::Float64:
    return AlignedVector<double>(total_elements, 0.0);
  case PropertyType::Int32:
    return AlignedVector<std::int32_t>(total_elements, 0);
  case PropertyType::UInt8:
    return AlignedVector<std::uint8_t>(total_elements, 0U);
  }
  return AlignedVector<float>(total_elements, 0.0F);
}

template <typename T> void replicateVector(AlignedVector<T> &vec, std::size_t factor) {
  if (factor <= 1U || vec.empty()) {
    return;
  }
  const std::size_t orig_size = vec.size();
  vec.resize(orig_size * factor);
  for (std::size_t copy_idx = 1U; copy_idx < factor; ++copy_idx) {
    std::copy_n(vec.data(), orig_size, vec.data() + (copy_idx * orig_size));
  }
}

void extractFloatNorms(std::span<const float> data, std::size_t row_count,
                       std::size_t component_count, std::vector<float> &out) {
  out.resize(row_count);
  if (component_count == 1U) {
    std::copy_n(data.data(), row_count, out.data());
    return;
  }
  for (std::size_t row = 0U; row < row_count; ++row) {
    const std::size_t base = row * component_count;
    float sum_sq = 0.0F;
    for (std::size_t comp = 0U; comp < component_count; ++comp) {
      const float val = data[base + comp];
      sum_sq += val * val;
    }
    out[row] = std::sqrt(sum_sq);
  }
}

void extractFloatComponent(std::span<const float> data, std::size_t row_count,
                           std::size_t component_count, std::size_t comp_idx,
                           std::vector<float> &out) {
  out.resize(row_count);
  for (std::size_t row = 0U; row < row_count; ++row) {
    out[row] = data[(row * component_count) + comp_idx];
  }
}

} // namespace

PropertyColumn::PropertyColumn(std::string name, PropertyType type, std::size_t row_count,
                               std::vector<std::string> component_names, std::string unit)
    : name_(std::move(name)), type_(type), row_count_(row_count),
      component_count_(propertyComponentCount(type)),
      component_names_(component_names.empty() ? defaultComponentNames(type)
                                               : std::move(component_names)),
      unit_(std::move(unit)), storage_(makeStorage(type, row_count * component_count_)) {
  if (name_.empty()) {
    throw std::invalid_argument("PropertyColumn name must not be empty");
  }
}

void PropertyColumn::resize(std::size_t new_row_count) {
  row_count_ = new_row_count;
  const std::size_t total = row_count_ * component_count_;
  std::visit([total](auto &vec) { vec.resize(total); }, storage_);
}

void PropertyColumn::reserve(std::size_t target_row_count) {
  const std::size_t total = target_row_count * component_count_;
  std::visit([total](auto &vec) { vec.reserve(total); }, storage_);
}

void PropertyColumn::clear() noexcept {
  row_count_ = 0U;
  if (auto *fvec = std::get_if<AlignedVector<float>>(&storage_)) {
    fvec->clear();
  } else if (auto *dvec = std::get_if<AlignedVector<double>>(&storage_)) {
    dvec->clear();
  } else if (auto *ivec = std::get_if<AlignedVector<std::int32_t>>(&storage_)) {
    ivec->clear();
  } else if (auto *uvec = std::get_if<AlignedVector<std::uint8_t>>(&storage_)) {
    uvec->clear();
  }
}

void PropertyColumn::replicateRows(std::size_t factor) {
  if (factor == 0U) {
    throw std::invalid_argument("Replication factor must be >= 1");
  }
  if (factor == 1U || row_count_ == 0U) {
    return;
  }
  std::visit([factor](auto &vec) { replicateVector(vec, factor); }, storage_);
  row_count_ *= factor;
}

std::span<float> PropertyColumn::asFloat32() {
  auto *vec = std::get_if<AlignedVector<float>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not Float32-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<double> PropertyColumn::asFloat64() {
  auto *vec = std::get_if<AlignedVector<double>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not Float64-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<std::int32_t> PropertyColumn::asInt32() {
  auto *vec = std::get_if<AlignedVector<std::int32_t>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not Int32-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<std::uint8_t> PropertyColumn::asUInt8() {
  auto *vec = std::get_if<AlignedVector<std::uint8_t>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not UInt8-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<const float> PropertyColumn::asFloat32() const {
  const auto *vec = std::get_if<AlignedVector<float>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not Float32-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<const double> PropertyColumn::asFloat64() const {
  const auto *vec = std::get_if<AlignedVector<double>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not Float64-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<const std::int32_t> PropertyColumn::asInt32() const {
  const auto *vec = std::get_if<AlignedVector<std::int32_t>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not Int32-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<const std::uint8_t> PropertyColumn::asUInt8() const {
  const auto *vec = std::get_if<AlignedVector<std::uint8_t>>(&storage_);
  if (vec == nullptr) {
    throw std::invalid_argument("PropertyColumn '" + name_ + "' is not UInt8-backed");
  }
  return {vec->data(), vec->size()};
}

std::span<const std::byte> PropertyColumn::rawBytes() const noexcept {
  if (const auto *vec = std::get_if<AlignedVector<float>>(&storage_)) {
    return std::as_bytes(std::span{vec->data(), vec->size()});
  }
  if (const auto *vec = std::get_if<AlignedVector<double>>(&storage_)) {
    return std::as_bytes(std::span{vec->data(), vec->size()});
  }
  if (const auto *vec = std::get_if<AlignedVector<std::int32_t>>(&storage_)) {
    return std::as_bytes(std::span{vec->data(), vec->size()});
  }
  if (const auto *vec = std::get_if<AlignedVector<std::uint8_t>>(&storage_)) {
    return std::as_bytes(std::span{vec->data(), vec->size()});
  }
  return {};
}

std::span<std::byte> PropertyColumn::rawBytesMutable() noexcept {
  if (auto *vec = std::get_if<AlignedVector<float>>(&storage_)) {
    return std::as_writable_bytes(std::span{vec->data(), vec->size()});
  }
  if (auto *vec = std::get_if<AlignedVector<double>>(&storage_)) {
    return std::as_writable_bytes(std::span{vec->data(), vec->size()});
  }
  if (auto *vec = std::get_if<AlignedVector<std::int32_t>>(&storage_)) {
    return std::as_writable_bytes(std::span{vec->data(), vec->size()});
  }
  if (auto *vec = std::get_if<AlignedVector<std::uint8_t>>(&storage_)) {
    return std::as_writable_bytes(std::span{vec->data(), vec->size()});
  }
  return {};
}

void PropertyColumn::extractScalarValues(std::vector<float> &out, int component) const {
  if (std::cmp_greater_equal(component, component_count_)) {
    throw std::out_of_range("Component index out of range for PropertyColumn '" + name_ + "'");
  }

  if (const auto *fvec = std::get_if<AlignedVector<float>>(&storage_)) {
    const std::span<const float> span{fvec->data(), fvec->size()};
    if (component < 0) {
      extractFloatNorms(span, row_count_, component_count_, out);
    } else {
      extractFloatComponent(span, row_count_, component_count_, static_cast<std::size_t>(component),
                            out);
    }
    return;
  }

  out.resize(row_count_);
  std::visit(
      [&out, this](const auto &vec) {
        using ElemT = std::decay_t<decltype(vec)>::value_type;
        if constexpr (!std::is_same_v<ElemT, float>) {
          for (std::size_t row = 0U; row < row_count_; ++row) {
            out[row] = static_cast<float>(vec[row]);
          }
        }
      },
      storage_);
}

std::string PropertyColumn::formatValue(std::size_t row, std::size_t component) const {
  if (row >= row_count_ || component >= component_count_) {
    throw std::out_of_range("Index out of range in PropertyColumn::formatValue");
  }
  const std::size_t idx = (row * component_count_) + component;
  std::ostringstream oss;
  std::visit(
      [&oss, idx](const auto &vec) {
        using ElemT = std::decay_t<decltype(vec)>::value_type;
        if constexpr (std::is_same_v<ElemT, std::uint8_t>) {
          oss << static_cast<unsigned int>(vec[idx]);
        } else {
          oss << vec[idx];
        }
      },
      storage_);
  return oss.str();
}

// ============================================================================
// PropertyTable
// ============================================================================

PropertyTable::PropertyTable(const PropertyTable &other) {
  columns_.reserve(other.columns_.size());
  for (const auto &col : other.columns_) {
    columns_.push_back(std::make_unique<PropertyColumn>(*col));
  }
  rebuildIndex();
}

PropertyTable &PropertyTable::operator=(const PropertyTable &other) {
  if (this == &other) {
    return *this;
  }
  columns_.clear();
  columns_.reserve(other.columns_.size());
  for (const auto &col : other.columns_) {
    columns_.push_back(std::make_unique<PropertyColumn>(*col));
  }
  rebuildIndex();
  return *this;
}

bool PropertyTable::contains(std::string_view name) const noexcept {
  return name_index_.contains(name);
}

PropertyColumn &PropertyTable::addColumn(std::string name, PropertyType type, std::size_t row_count,
                                         std::vector<std::string> component_names,
                                         std::string unit) {
  auto new_col = std::make_unique<PropertyColumn>(std::move(name), type, row_count,
                                                  std::move(component_names), std::move(unit));
  const std::string_view key = new_col->name();
  const auto iter = name_index_.find(key);
  if (iter != name_index_.end()) {
    const std::size_t slot = iter->second;
    columns_[slot] = std::move(new_col);
    rebuildIndex();
    return *columns_[slot];
  }

  const std::size_t slot = columns_.size();
  columns_.push_back(std::move(new_col));
  name_index_.emplace(columns_[slot]->name(), slot);
  return *columns_[slot];
}

PropertyColumn *PropertyTable::find(std::string_view name) noexcept {
  const auto iter = name_index_.find(name);
  if (iter == name_index_.end()) {
    return nullptr;
  }
  return columns_[iter->second].get();
}

const PropertyColumn *PropertyTable::find(std::string_view name) const noexcept {
  const auto iter = name_index_.find(name);
  if (iter == name_index_.end()) {
    return nullptr;
  }
  return columns_[iter->second].get();
}

PropertyColumn &PropertyTable::at(std::string_view name) {
  if (auto *col = find(name)) {
    return *col;
  }
  throw std::out_of_range("PropertyTable column not found: " + std::string(name));
}

const PropertyColumn &PropertyTable::at(std::string_view name) const {
  if (const auto *col = find(name)) {
    return *col;
  }
  throw std::out_of_range("PropertyTable column not found: " + std::string(name));
}

bool PropertyTable::remove(std::string_view name) noexcept {
  const auto iter = name_index_.find(name);
  if (iter == name_index_.end()) {
    return false;
  }
  const auto slot = static_cast<std::ptrdiff_t>(iter->second);
  columns_.erase(columns_.begin() + slot);
  rebuildIndex();
  return true;
}

void PropertyTable::clear() noexcept {
  name_index_.clear();
  columns_.clear();
}

std::vector<std::string> PropertyTable::columnNames() const {
  std::vector<std::string> names;
  names.reserve(columns_.size());
  for (const auto &col : columns_) {
    names.push_back(col->name());
  }
  return names;
}

void PropertyTable::resizeRows(std::size_t new_row_count) {
  for (auto &col : columns_) {
    col->resize(new_row_count);
  }
}

void PropertyTable::replicateRows(std::size_t factor) {
  for (auto &col : columns_) {
    col->replicateRows(factor);
  }
}

void PropertyTable::rebuildIndex() {
  name_index_.clear();
  name_index_.reserve(columns_.size());
  for (std::size_t idx = 0U; idx < columns_.size(); ++idx) {
    name_index_.emplace(columns_[idx]->name(), idx);
  }
}

} // namespace correlation::core
