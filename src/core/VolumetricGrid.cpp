/**
 * @file VolumetricGrid.cpp
 * @brief Implementation of periodic 3D scalar VolumetricGrid.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/VolumetricGrid.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <stdexcept>
#include <utility>

namespace correlation::core {

namespace {

[[nodiscard]] size_t wrapCoord(int64_t idx, size_t dim) noexcept {
  const auto n = static_cast<int64_t>(dim);
  const int64_t rem = idx % n;
  return static_cast<size_t>(rem < 0 ? rem + n : rem);
}

void validateDims(const std::array<size_t, 3> &dims) {
  if (dims[0] == 0 || dims[1] == 0 || dims[2] == 0) {
    throw std::invalid_argument("VolumetricGrid: all grid dimensions must be > 0.");
  }
}

} // namespace

VolumetricGrid::VolumetricGrid(Cell cell, std::array<size_t, 3> dims, std::string name,
                               std::string units)
    : cell_(std::move(cell)), dims_(dims), name_(std::move(name)), units_(std::move(units)) {
  validateDims(dims_);
  data_.assign(dims_[0] * dims_[1] * dims_[2], 0.0);
}

VolumetricGrid::VolumetricGrid(Cell cell, std::array<size_t, 3> dims, std::vector<double> values,
                               std::string name, std::string units)
    : cell_(std::move(cell)), dims_(dims), data_(std::move(values)), name_(std::move(name)),
      units_(std::move(units)) {
  validateDims(dims_);
  const size_t expected = dims_[0] * dims_[1] * dims_[2];
  if (data_.size() != expected) {
    throw std::invalid_argument("VolumetricGrid: data size (" + std::to_string(data_.size()) +
                                ") does not match nx*ny*nz (" + std::to_string(expected) + ").");
  }
}

double VolumetricGrid::voxelVolume() const noexcept {
  if (data_.empty()) {
    return 0.0;
  }
  return static_cast<double>(cell_.volume()) / static_cast<double>(data_.size());
}

size_t VolumetricGrid::wrappedIndex(int64_t ix, int64_t iy, int64_t iz) const noexcept {
  const size_t wx = wrapCoord(ix, dims_[0]);
  const size_t wy = wrapCoord(iy, dims_[1]);
  const size_t wz = wrapCoord(iz, dims_[2]);
  return (wx * dims_[1] + wy) * dims_[2] + wz;
}

double VolumetricGrid::at(size_t ix, size_t iy, size_t iz) const {
  if (ix >= dims_[0] || iy >= dims_[1] || iz >= dims_[2]) {
    throw std::out_of_range("VolumetricGrid::at: index out of bounds.");
  }
  return data_[(ix * dims_[1] + iy) * dims_[2] + iz];
}

double &VolumetricGrid::at(size_t ix, size_t iy, size_t iz) {
  if (ix >= dims_[0] || iy >= dims_[1] || iz >= dims_[2]) {
    throw std::out_of_range("VolumetricGrid::at: index out of bounds.");
  }
  return data_[(ix * dims_[1] + iy) * dims_[2] + iz];
}

double VolumetricGrid::atWrapped(int64_t ix, int64_t iy, int64_t iz) const noexcept {
  if (data_.empty()) {
    return 0.0;
  }
  return data_[wrappedIndex(ix, iy, iz)];
}

double VolumetricGrid::sampleFractional(double fx, double fy, double fz) const noexcept {
  if (data_.empty()) {
    return 0.0;
  }

  const double gx = (fx - std::floor(fx)) * static_cast<double>(dims_[0]);
  const double gy = (fy - std::floor(fy)) * static_cast<double>(dims_[1]);
  const double gz = (fz - std::floor(fz)) * static_cast<double>(dims_[2]);

  const auto i0 = static_cast<int64_t>(std::floor(gx));
  const auto j0 = static_cast<int64_t>(std::floor(gy));
  const auto k0 = static_cast<int64_t>(std::floor(gz));

  const double tx = gx - static_cast<double>(i0);
  const double ty = gy - static_cast<double>(j0);
  const double tz = gz - static_cast<double>(k0);

  const double c000 = atWrapped(i0, j0, k0);
  const double c100 = atWrapped(i0 + 1, j0, k0);
  const double c010 = atWrapped(i0, j0 + 1, k0);
  const double c110 = atWrapped(i0 + 1, j0 + 1, k0);
  const double c001 = atWrapped(i0, j0, k0 + 1);
  const double c101 = atWrapped(i0 + 1, j0, k0 + 1);
  const double c011 = atWrapped(i0, j0 + 1, k0 + 1);
  const double c111 = atWrapped(i0 + 1, j0 + 1, k0 + 1);

  const double c00 = c000 * (1.0 - tx) + c100 * tx;
  const double c10 = c010 * (1.0 - tx) + c110 * tx;
  const double c01 = c001 * (1.0 - tx) + c101 * tx;
  const double c11 = c011 * (1.0 - tx) + c111 * tx;

  const double c0 = c00 * (1.0 - ty) + c10 * ty;
  const double c1 = c01 * (1.0 - ty) + c11 * ty;

  return c0 * (1.0 - tz) + c1 * tz;
}

double VolumetricGrid::sampleCartesian(const math::Vector3<real_t> &pos) const noexcept {
  if (data_.empty()) {
    return 0.0;
  }
  const auto frac = cell_.inverseLatticeVectors() * pos;
  return sampleFractional(static_cast<double>(frac.x()), static_cast<double>(frac.y()),
                          static_cast<double>(frac.z()));
}

double VolumetricGrid::integrate() const noexcept {
  if (data_.empty()) {
    return 0.0;
  }
  const double sum = std::accumulate(data_.begin(), data_.end(), 0.0);
  return sum * voxelVolume();
}

double VolumetricGrid::minValue() const noexcept {
  if (data_.empty()) {
    return 0.0;
  }
  return *std::ranges::min_element(data_);
}

double VolumetricGrid::maxValue() const noexcept {
  if (data_.empty()) {
    return 0.0;
  }
  return *std::ranges::max_element(data_);
}

std::vector<double> VolumetricGrid::planarAverage(size_t axis) const {
  if (axis > 2) {
    throw std::invalid_argument("VolumetricGrid::planarAverage: axis must be 0, 1, or 2.");
  }
  if (data_.empty()) {
    return {};
  }

  std::vector<double> profile(dims_[axis], 0.0);
  const size_t nx = dims_[0];
  const size_t ny = dims_[1];
  const size_t nz = dims_[2];

  for (size_t ix = 0; ix < nx; ++ix) {
    for (size_t iy = 0; iy < ny; ++iy) {
      const size_t base = (ix * ny + iy) * nz;
      for (size_t iz = 0; iz < nz; ++iz) {
        const size_t bin = (axis == 0) ? ix : ((axis == 1) ? iy : iz);
        profile[bin] += data_[base + iz];
      }
    }
  }

  const size_t plane_elems = (axis == 0) ? (ny * nz) : ((axis == 1) ? (nx * nz) : (nx * ny));
  const double inv_count = 1.0 / static_cast<double>(plane_elems);
  for (double &val : profile) {
    val *= inv_count;
  }
  return profile;
}

std::expected<VolumetricGrid, std::string>
VolumetricGrid::difference(const VolumetricGrid &other, std::string_view result_name) const {
  if (dims_ != other.dims_) {
    return std::unexpected("VolumetricGrid::difference: grid dimensions do not match.");
  }
  std::vector<double> diff(data_.size());
  for (size_t i = 0; i < data_.size(); ++i) {
    diff[i] = data_[i] - other.data_[i];
  }
  return VolumetricGrid(cell_, dims_, std::move(diff), std::string(result_name), units_);
}

} // namespace correlation::core
