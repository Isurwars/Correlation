/**
 * @file PropertyTable.hpp
 * @brief Cache-aligned Structure-of-Arrays (SoA) container for arbitrary per-atom properties.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <type_traits>
#include <unordered_map>
#include <variant>
#include <vector>

namespace correlation::core {

/**
 * @enum PropertyType
 * @brief Supported typed column layouts in PropertyTable.
 */
enum class PropertyType : std::uint8_t {
  Float32 = 0,     ///< 1-component 32-bit float scalar.
  Float64 = 1,     ///< 1-component 64-bit double scalar.
  Int32 = 2,       ///< 1-component signed 32-bit integer (IDs, occupancy, grain ID).
  UInt8 = 3,       ///< 1-component unsigned 8-bit integer (structure type, selection mask).
  Vec3f = 4,       ///< 3-component float vector (x, y, z).
  Quat4f = 5,      ///< 4-component float quaternion (w, x, y, z) or RGBA.
  SymTensor6f = 6, ///< 6-component symmetric 3x3 float tensor (xx, yy, zz, xy, xz, yz).
};

/**
 * @brief Returns the number of scalar components per row for a given PropertyType.
 * @param[in] type Property column layout type.
 * @return Component count (1, 3, 4, or 6).
 */
[[nodiscard]] constexpr std::size_t propertyComponentCount(PropertyType type) noexcept {
  switch (type) {
  case PropertyType::Float32:
  case PropertyType::Float64:
  case PropertyType::Int32:
  case PropertyType::UInt8:
    return 1U;
  case PropertyType::Vec3f:
    return 3U;
  case PropertyType::Quat4f:
    return 4U;
  case PropertyType::SymTensor6f:
    return 6U;
  }
  return 1U;
}

/**
 * @brief Returns the byte size of a single scalar element for a given PropertyType.
 * @param[in] type Property column layout type.
 * @return Element size in bytes (1, 4, or 8).
 */
[[nodiscard]] constexpr std::size_t propertyScalarByteSize(PropertyType type) noexcept {
  switch (type) {
  case PropertyType::Float32:
  case PropertyType::Int32:
  case PropertyType::Vec3f:
  case PropertyType::Quat4f:
  case PropertyType::SymTensor6f:
    return 4U;
  case PropertyType::Float64:
    return 8U;
  case PropertyType::UInt8:
    return 1U;
  }
  return 4U;
}

/**
 * @brief STL-compatible allocator guaranteeing cache-line aligned allocations.
 * @tparam T Allocated value type.
 * @tparam AlignmentTag std::integral_constant specifying required power-of-two byte alignment.
 */
template <typename T, typename AlignmentTag = std::integral_constant<std::size_t, 64>>
class AlignedAllocator {
public:
  static constexpr std::size_t K_ALIGNMENT = AlignmentTag::value;
  static_assert((K_ALIGNMENT & (K_ALIGNMENT - 1U)) == 0U, "Alignment must be a power of two");
  static_assert(K_ALIGNMENT >= alignof(T), "Alignment must be >= alignof(T)");

  using value_type = T;
  using propagate_on_container_move_assignment = std::true_type;
  using is_always_equal = std::true_type;

  constexpr AlignedAllocator() noexcept = default;

  template <typename U>
  constexpr AlignedAllocator(const AlignedAllocator<U, AlignmentTag> & /*other*/) noexcept {}

  [[nodiscard]] T *allocate(std::size_t count) const {
    if (count == 0U) {
      return nullptr;
    }
    if (count > (std::size_t(-1) / sizeof(T))) {
      throw std::bad_array_new_length();
    }
    const std::size_t bytes = count * sizeof(T);
    return static_cast<T *>(::operator new(bytes, std::align_val_t{K_ALIGNMENT}));
  }

  void deallocate(T *ptr, std::size_t /*count*/) const noexcept {
    ::operator delete(ptr, std::align_val_t{K_ALIGNMENT});
  }

  template <typename U>
  [[nodiscard]] constexpr bool
  operator==(const AlignedAllocator<U, AlignmentTag> & /*other*/) const noexcept {
    return true;
  }
};

/// 64-byte cache-line aligned contiguous vector for SIMD/GPU-friendly SoA storage.
template <typename T> using AlignedVector = std::vector<T, AlignedAllocator<T>>;

/**
 * @class PropertyColumn
 * @brief Single named, typed, cache-aligned column of per-atom values.
 */
class PropertyColumn {
public:
  using StorageVariant = std::variant<AlignedVector<float>, AlignedVector<double>,
                                      AlignedVector<std::int32_t>, AlignedVector<std::uint8_t>>;

  /**
   * @brief Constructs a zero-initialized PropertyColumn.
   * @param[in] name Unique column identifier (e.g., "csp", "ptm.orientation").
   * @param[in] type Data layout type.
   * @param[in] row_count Number of rows (typically atom count).
   * @param[in] component_names Optional names for each component.
   * @param[in] unit Optional physical unit string (e.g., "A", "eV", "").
   */
  PropertyColumn(std::string name, PropertyType type, std::size_t row_count,
                 std::vector<std::string> component_names = {}, std::string unit = {});

  [[nodiscard]] const std::string &name() const noexcept { return name_; }
  [[nodiscard]] PropertyType type() const noexcept { return type_; }
  [[nodiscard]] std::size_t rowCount() const noexcept { return row_count_; }
  [[nodiscard]] std::size_t componentCount() const noexcept { return component_count_; }
  [[nodiscard]] bool empty() const noexcept { return row_count_ == 0U; }
  [[nodiscard]] const std::vector<std::string> &componentNames() const noexcept {
    return component_names_;
  }
  [[nodiscard]] const std::string &unit() const noexcept { return unit_; }
  void setUnit(std::string unit) noexcept { unit_ = std::move(unit); }

  /**
   * @brief Resizes the column to hold new_row_count rows (zero-initializing new entries).
   * @param[in] new_row_count Target row count.
   */
  void resize(std::size_t new_row_count);

  /**
   * @brief Reserves contiguous capacity for target_row_count rows.
   * @param[in] target_row_count Target row capacity.
   */
  void reserve(std::size_t target_row_count);

  /**
   * @brief Clears all rows while preserving metadata and type.
   */
  void clear() noexcept;

  /**
   * @brief Replicates all existing rows sequentially factor times (for supercell expansion).
   * @param[in] factor Replication multiplier (>= 1).
   */
  void replicateRows(std::size_t factor);

  /** @name Typed Mutable Span Accessors */
  ///@{
  [[nodiscard]] std::span<float> asFloat32();
  [[nodiscard]] std::span<double> asFloat64();
  [[nodiscard]] std::span<std::int32_t> asInt32();
  [[nodiscard]] std::span<std::uint8_t> asUInt8();
  ///@}

  /** @name Typed Immutable Span Accessors */
  ///@{
  [[nodiscard]] std::span<const float> asFloat32() const;
  [[nodiscard]] std::span<const double> asFloat64() const;
  [[nodiscard]] std::span<const std::int32_t> asInt32() const;
  [[nodiscard]] std::span<const std::uint8_t> asUInt8() const;
  ///@}

  /**
   * @brief Non-throwing typed span lookup returning std::nullopt on type mismatch.
   * @tparam T Scalar storage type (float, double, std::int32_t, or std::uint8_t).
   */
  template <typename T> [[nodiscard]] std::optional<std::span<T>> tryAs() noexcept {
    if (auto *vec = std::get_if<AlignedVector<T>>(&storage_)) {
      return std::span<T>(vec->data(), vec->size());
    }
    return std::nullopt;
  }

  /**
   * @brief Non-throwing const typed span lookup returning std::nullopt on type mismatch.
   * @tparam T Scalar storage type (float, double, std::int32_t, or std::uint8_t).
   */
  template <typename T> [[nodiscard]] std::optional<std::span<const T>> tryAs() const noexcept {
    if (const auto *vec = std::get_if<AlignedVector<T>>(&storage_)) {
      return std::span<const T>(vec->data(), vec->size());
    }
    return std::nullopt;
  }

  /**
   * @brief Returns a raw read-only byte view over the contiguous aligned storage.
   */
  [[nodiscard]] std::span<const std::byte> rawBytes() const noexcept;

  /**
   * @brief Returns a raw mutable byte view over the contiguous aligned storage.
   */
  [[nodiscard]] std::span<std::byte> rawBytesMutable() noexcept;

  /**
   * @brief Extracts a per-row float scalar representation for visualization or histogramming.
   *
   * For multi-component columns (Vec3f, Quat4f, SymTensor6f):
   * - component < 0 computes the Euclidean/Frobenius norm per row.
   * - component >= 0 extracts that specific component index.
   *
   * @param[out] out Destination vector resized to rowCount().
   * @param[in] component Component index, or -1 for scalar/norm mode.
   * @throws std::out_of_range If component >= static_cast<int>(componentCount()).
   */
  void extractScalarValues(std::vector<float> &out, int component = -1) const;

  /**
   * @brief Formats a single row and component as a string for tabular export.
   * @param[in] row Row index.
   * @param[in] component Component index.
   * @return String representation of the value.
   */
  [[nodiscard]] std::string formatValue(std::size_t row, std::size_t component = 0U) const;

private:
  std::string name_;
  PropertyType type_{PropertyType::Float32};
  std::size_t row_count_{0U};
  std::size_t component_count_{1U};
  std::vector<std::string> component_names_;
  std::string unit_;
  StorageVariant storage_;
};

/**
 * @class PropertyTable
 * @brief Ordered collection of named PropertyColumn instances attached to a Cell or Frame.
 *
 * Uses zero heap allocations when empty, preserving memory footprint for cells without
 * dynamic per-atom properties.
 */
class PropertyTable {
public:
  PropertyTable() = default;
  PropertyTable(const PropertyTable &other);
  PropertyTable &operator=(const PropertyTable &other);
  PropertyTable(PropertyTable &&other) noexcept = default;
  PropertyTable &operator=(PropertyTable &&other) noexcept = default;
  ~PropertyTable() = default;

  /**
   * @brief Checks whether any property columns are present.
   */
  [[nodiscard]] bool empty() const noexcept { return columns_.empty(); }

  /**
   * @brief Returns the number of stored property columns.
   */
  [[nodiscard]] std::size_t columnCount() const noexcept { return columns_.size(); }

  /**
   * @brief Returns the row count of the first column, or 0 if empty.
   */
  [[nodiscard]] std::size_t rowCount() const noexcept {
    return columns_.empty() ? 0U : columns_.front()->rowCount();
  }

  /**
   * @brief Checks whether a column with the given name exists.
   * @param[in] name Column name.
   */
  [[nodiscard]] bool contains(std::string_view name) const noexcept;

  /**
   * @brief Creates or replaces a named column with the specified type and row count.
   * @param[in] name Unique column name.
   * @param[in] type Column layout type.
   * @param[in] row_count Number of rows to allocate.
   * @param[in] component_names Optional custom component labels.
   * @param[in] unit Optional unit string.
   * @return Reference to the newly created or replaced PropertyColumn.
   */
  PropertyColumn &addColumn(std::string name, PropertyType type, std::size_t row_count,
                            std::vector<std::string> component_names = {}, std::string unit = {});

  /**
   * @brief Finds a mutable column by name, or returns nullptr if absent.
   */
  [[nodiscard]] PropertyColumn *find(std::string_view name) noexcept;

  /**
   * @brief Finds an immutable column by name, or returns nullptr if absent.
   */
  [[nodiscard]] const PropertyColumn *find(std::string_view name) const noexcept;

  /**
   * @brief Returns a mutable reference to a named column, throwing std::out_of_range if missing.
   */
  [[nodiscard]] PropertyColumn &at(std::string_view name);

  /**
   * @brief Returns an immutable reference to a named column, throwing std::out_of_range if missing.
   */
  [[nodiscard]] const PropertyColumn &at(std::string_view name) const;

  /**
   * @brief Removes a column by name.
   * @param[in] name Column name to remove.
   * @return True if the column existed and was removed.
   */
  bool remove(std::string_view name) noexcept;

  /**
   * @brief Removes all columns from the table.
   */
  void clear() noexcept;

  /**
   * @brief Returns column names in deterministic insertion order.
   */
  [[nodiscard]] std::vector<std::string> columnNames() const;

  /**
   * @brief Resizes all existing columns to new_row_count.
   */
  void resizeRows(std::size_t new_row_count);

  /**
   * @brief Replicates rows of all columns sequentially factor times.
   */
  void replicateRows(std::size_t factor);

private:
  void rebuildIndex();

  std::vector<std::unique_ptr<PropertyColumn>> columns_;
  std::unordered_map<std::string_view, std::size_t> name_index_;
};

} // namespace correlation::core
