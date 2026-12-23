/**
 * @file VolumetricGrid.hpp
 * @brief Periodic 3D scalar volumetric grid attached to a simulation Cell
 *        (charge density, electrostatic potential, ELF, spin density).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::core {

/**
 * @brief Periodic 3D scalar field sampled on a regular fractional grid over a Cell.
 *
 * Values are stored in contiguous row-major (C) order:
 * `linear_index = (ix * ny + iy) * nz + iz`.
 */
class VolumetricGrid {
public:
  VolumetricGrid() = default;

  /**
   * @brief Constructs a zero-initialized volumetric grid.
   * @param[in] cell Periodic simulation cell defining the grid domain.
   * @param[in] dims Grid dimensions {nx, ny, nz} (all must be > 0).
   * @param[in] name Semantic name (e.g. "charge_density", "potential").
   * @param[in] units Physical units string (e.g. "e/A^3", "eV").
   */
  VolumetricGrid(Cell cell, std::array<size_t, 3> dims, std::string name = {},
                 std::string units = {});

  /**
   * @brief Constructs a volumetric grid from existing row-major scalar values.
   * @param[in] cell Periodic simulation cell defining the grid domain.
   * @param[in] dims Grid dimensions {nx, ny, nz} (all must be > 0).
   * @param[in] values Contiguous values of length nx * ny * nz.
   * @param[in] name Semantic name.
   * @param[in] units Physical units string.
   */
  VolumetricGrid(Cell cell, std::array<size_t, 3> dims, std::vector<double> values,
                 std::string name = {}, std::string units = {});

  /** @name Accessors */
  ///@{
  [[nodiscard]] const Cell &cell() const noexcept { return cell_; }
  [[nodiscard]] const std::array<size_t, 3> &dims() const noexcept { return dims_; }
  [[nodiscard]] size_t size() const noexcept { return data_.size(); }
  [[nodiscard]] bool empty() const noexcept { return data_.empty(); }
  [[nodiscard]] const std::string &name() const noexcept { return name_; }
  [[nodiscard]] const std::string &units() const noexcept { return units_; }
  [[nodiscard]] const std::vector<double> &data() const noexcept { return data_; }
  [[nodiscard]] std::vector<double> &data() noexcept { return data_; }
  [[nodiscard]] std::span<const double> span() const noexcept { return data_; }
  [[nodiscard]] std::span<double> span() noexcept { return data_; }

  /**
   * @brief Volume of a single grid voxel in cubic Angstroms.
   */
  [[nodiscard]] double voxelVolume() const noexcept;
  ///@}

  /** @name Indexing & Interpolation */
  ///@{
  /**
   * @brief Converts periodic integer grid indices (possibly negative or >= dim) to linear index.
   */
  [[nodiscard]] size_t wrappedIndex(int64_t ix, int64_t iy, int64_t iz) const noexcept;

  /**
   * @brief Bounds-checked element access.
   */
  [[nodiscard]] double at(size_t ix, size_t iy, size_t iz) const;

  /**
   * @brief Mutable bounds-checked element access.
   */
  [[nodiscard]] double &at(size_t ix, size_t iy, size_t iz);

  /**
   * @brief Periodic-wrapped element access.
   */
  [[nodiscard]] double atWrapped(int64_t ix, int64_t iy, int64_t iz) const noexcept;

  /**
   * @brief Periodic trilinear interpolation at fractional coordinates (fx, fy, fz).
   */
  [[nodiscard]] double sampleFractional(double fx, double fy, double fz) const noexcept;

  /**
   * @brief Periodic trilinear interpolation at Cartesian coordinates (in Angstroms).
   */
  [[nodiscard]] double sampleCartesian(const math::Vector3<real_t> &pos) const noexcept;
  ///@}

  /** @name Reductions & Grid Arithmetic */
  ///@{
  /**
   * @brief Integrates the scalar field over the cell volume: sum(data) * voxelVolume().
   */
  [[nodiscard]] double integrate() const noexcept;

  [[nodiscard]] double minValue() const noexcept;
  [[nodiscard]] double maxValue() const noexcept;

  /**
   * @brief Computes the planar average along one crystallographic axis (0=a, 1=b, 2=c).
   * @param[in] axis Axis index in {0, 1, 2}.
   * @return Vector of length dims()[axis] containing plane-averaged values.
   */
  [[nodiscard]] std::vector<double> planarAverage(size_t axis) const;

  /**
   * @brief Computes voxel-wise difference (*this - other) if grid dimensions match.
   * @param[in] other Reference grid with identical dimensions.
   * @param[in] result_name Optional name for the difference grid.
   * @return Difference VolumetricGrid or an error string if dimensions differ.
   */
  [[nodiscard]] std::expected<VolumetricGrid, std::string>
  difference(const VolumetricGrid &other, std::string_view result_name = "difference") const;
  ///@}

private:
  Cell cell_;
  std::array<size_t, 3> dims_{0, 0, 0};
  std::vector<double> data_;
  std::string name_;
  std::string units_;
};

} // namespace correlation::core
