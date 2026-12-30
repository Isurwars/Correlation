/**
 * @file PipelineState.hpp
 * @brief Copy-on-Write (CoW) state container passed through the composable modifier pipeline.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "core/Cell.hpp"
#include "render3d/Scene3D.hpp"

#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <optional>
#include <string>
#include <variant>
#include <vector>

namespace correlation::pipeline {

/**
 * @brief Strongly-typed global attribute value stored on a PipelineState.
 */
using AttributeValue = std::variant<std::int64_t, double, bool, std::string>;

/**
 * @struct DataTable
 * @brief Named tabular output produced by analysis modifiers (Histogram, SpatialBinning,
 *        TimeSeries), mirroring OVITO's DataTable.
 */
struct DataTable {
  std::string title;
  std::string x_label;
  std::string y_label;
  std::vector<std::string> column_names;
  std::map<std::string, std::vector<double>> columns;

  [[nodiscard]] std::size_t rowCount() const noexcept {
    if (columns.empty()) {
      return 0U;
    }
    return columns.begin()->second.size();
  }

  [[nodiscard]] bool hasColumn(const std::string &name) const noexcept {
    return columns.contains(name);
  }
};

/**
 * @class CowPtr
 * @brief Lightweight Copy-on-Write smart pointer backed by std::shared_ptr.
 *
 * Copying a CowPtr is O(1) and shares the underlying immutable object. Calling write() lazily
 * clones the object only when use_count() > 1, preserving value semantics with zero-copy caching.
 *
 * @tparam T Copy-constructible payload type.
 */
template <typename T> class CowPtr {
public:
  CowPtr() : ptr_(std::make_shared<T>()) {}
  explicit CowPtr(T value) : ptr_(std::make_shared<T>(std::move(value))) {}
  explicit CowPtr(std::shared_ptr<T> shared)
      : ptr_(shared ? std::move(shared) : std::make_shared<T>()) {}

  [[nodiscard]] const T &read() const noexcept { return *ptr_; }

  [[nodiscard]] std::shared_ptr<const T> sharedConst() const noexcept { return ptr_; }

  [[nodiscard]] T &write() {
    if (ptr_.use_count() > 1L) {
      ptr_ = std::make_shared<T>(*ptr_);
    }
    return *ptr_;
  }

  [[nodiscard]] long useCount() const noexcept { return ptr_.use_count(); }

  [[nodiscard]] const void *rawAddress() const noexcept { return ptr_.get(); }

private:
  std::shared_ptr<T> ptr_;
};

/**
 * @class PipelineState
 * @brief Copy-on-Write snapshot holding atomistic cell data, per-atom properties, 3D meshes,
 * arrow/tube glyphs, analysis histograms, slice configuration, and global attributes.
 */
class PipelineState {
public:
  PipelineState() = default;

  explicit PipelineState(core::Cell cell, std::size_t frame_index = 0U)
      : cell_(std::move(cell)), frame_index_(frame_index) {}

  [[nodiscard]] std::size_t frameIndex() const noexcept { return frame_index_; }
  void setFrameIndex(std::size_t frame_index) noexcept { frame_index_ = frame_index; }

  /** @name Cell & Per-Atom Properties (CoW) */
  ///@{
  [[nodiscard]] const core::Cell &cell() const noexcept { return cell_.read(); }
  [[nodiscard]] std::shared_ptr<const core::Cell> sharedCell() const noexcept {
    return cell_.sharedConst();
  }
  [[nodiscard]] core::Cell &mutableCell() { return cell_.write(); }
  [[nodiscard]] long cellShareCount() const noexcept { return cell_.useCount(); }
  [[nodiscard]] const void *cellAddress() const noexcept { return cell_.rawAddress(); }
  ///@}

  /** @name 3D Triangle Meshes (CoW) */
  ///@{
  [[nodiscard]] const std::vector<render3d::MeshInstance> &meshes() const noexcept {
    return meshes_.read();
  }
  [[nodiscard]] std::vector<render3d::MeshInstance> &mutableMeshes() { return meshes_.write(); }
  [[nodiscard]] long meshesShareCount() const noexcept { return meshes_.useCount(); }
  ///@}

  /** @name 3D Arrow & Tube Glyphs (CoW) */
  ///@{
  [[nodiscard]] const std::vector<render3d::ArrowInstance> &arrows() const noexcept {
    return arrows_.read();
  }
  [[nodiscard]] std::vector<render3d::ArrowInstance> &mutableArrows() { return arrows_.write(); }
  [[nodiscard]] long arrowsShareCount() const noexcept { return arrows_.useCount(); }
  ///@}

  /** @name 2D Distribution Histograms (CoW) */
  ///@{
  [[nodiscard]] const std::map<std::string, analysis::Histogram> &histograms() const noexcept {
    return histograms_.read();
  }
  [[nodiscard]] std::map<std::string, analysis::Histogram> &mutableHistograms() {
    return histograms_.write();
  }
  ///@}

  /** @name Tabular Data Outputs (CoW) */
  ///@{
  [[nodiscard]] const std::map<std::string, DataTable> &tables() const noexcept {
    return tables_.read();
  }
  [[nodiscard]] std::map<std::string, DataTable> &mutableTables() { return tables_.write(); }
  [[nodiscard]] bool hasTable(const std::string &name) const noexcept {
    return tables_.read().contains(name);
  }
  ///@}

  /** @name Global Scalar/String Attributes (CoW) */
  ///@{
  [[nodiscard]] const std::map<std::string, AttributeValue> &attributes() const noexcept {
    return attributes_.read();
  }

  void setAttribute(std::string key, AttributeValue value) {
    attributes_.write().insert_or_assign(std::move(key), std::move(value));
  }

  [[nodiscard]] bool hasAttribute(const std::string &key) const noexcept {
    return attributes_.read().contains(key);
  }

  template <typename T> [[nodiscard]] std::optional<T> getAttribute(const std::string &key) const {
    const auto &attrs = attributes_.read();
    const auto iter = attrs.find(key);
    if (iter == attrs.end()) {
      return std::nullopt;
    }
    if (const auto *val = std::get_if<T>(&iter->second)) {
      return *val;
    }
    return std::nullopt;
  }
  ///@}

  /** @name Optional Oblique Slice Plane */
  ///@{
  [[nodiscard]] const std::optional<render3d::SlicePlaneConfig> &slicePlane() const noexcept {
    return slice_plane_;
  }
  void setSlicePlane(std::optional<render3d::SlicePlaneConfig> plane) noexcept {
    slice_plane_ = plane;
  }
  ///@}

private:
  CowPtr<core::Cell> cell_;
  CowPtr<std::vector<render3d::MeshInstance>> meshes_;
  CowPtr<std::vector<render3d::ArrowInstance>> arrows_;
  CowPtr<std::map<std::string, analysis::Histogram>> histograms_;
  CowPtr<std::map<std::string, DataTable>> tables_;
  CowPtr<std::map<std::string, AttributeValue>> attributes_;
  std::optional<render3d::SlicePlaneConfig> slice_plane_;
  std::size_t frame_index_{0U};
};

} // namespace correlation::pipeline
