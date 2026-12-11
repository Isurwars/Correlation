/**
 * @file mlip_bindings_internal.hpp
 * @brief Shared NumPy buffer helpers and sub-module binder declarations for MLIP Python bindings.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <span>

namespace py = pybind11;

namespace correlation::bindings::mlip_detail {

template <typename T>
[[nodiscard]] py::array_t<T> makeEmptyOr1D(std::span<const T> buffer, size_t count,
                                           py::object &obj) {
  if (buffer.empty() || count == 0) {
    return {};
  }
  const auto count_val = static_cast<py::ssize_t>(count);
  const auto stride = static_cast<py::ssize_t>(sizeof(T));
  return py::array_t<T>({count_val}, {stride}, buffer.data(), obj);
}

template <typename T>
[[nodiscard]] py::array_t<T> makeEmptyOr2D(std::span<const T> buffer, size_t rows, size_t cols,
                                           py::object &obj) {
  if (buffer.empty() || rows == 0 || cols == 0) {
    return {};
  }
  const auto num_rows = static_cast<py::ssize_t>(rows);
  const auto num_cols = static_cast<py::ssize_t>(cols);
  const auto stride_row = static_cast<py::ssize_t>(num_cols * sizeof(T));
  const auto stride_col = static_cast<py::ssize_t>(sizeof(T));
  return py::array_t<T>({num_rows, num_cols}, {stride_row, stride_col}, buffer.data(), obj);
}

template <typename T> [[nodiscard]] py::array_t<T> makeOwned1D(std::span<const T> buffer) {
  return py::array_t<T>(static_cast<py::ssize_t>(buffer.size()), buffer.data());
}

void bindPeriodicGraphData(const py::module_ &mod);
void bindPeriodicGraphBuilder(py::module_ &mod);
void bindMlipOutput(const py::module_ &mod);
void bindSpinChargeCalculators(const py::module_ &mod);
void bindMlipInterface(const py::module_ &mod);
void bindTdos(const py::module_ &mod);
void bindEliashberg(const py::module_ &mod);
void bindFrozenPhonon(const py::module_ &mod);
void bindGraphDescriptors(py::module_ &mod);

} // namespace correlation::bindings::mlip_detail
