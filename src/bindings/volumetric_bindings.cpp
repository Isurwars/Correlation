/**
 * @file volumetric_bindings.cpp
 * @brief pybind11 bindings for PlanarAverageCalculator, BaderAnalyzer, and IsosurfaceExtractor.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "volumetric_bindings.hpp"
#include "calculators/volumetric/BaderAnalyzer.hpp"
#include "calculators/volumetric/IsosurfaceExtractor.hpp"
#include "calculators/volumetric/PlanarAverageCalculator.hpp"
#include "calculators/volumetric/WorkFunctionCalculator.hpp"

#include <algorithm>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>
#include <stdexcept>

namespace py = pybind11;
namespace vol = correlation::calculators::volumetric;

namespace {

template <typename T> T unwrapOrThrow(std::expected<T, std::string> res) {
  if (!res) {
    throw std::runtime_error(res.error());
  }
  return std::move(res.value());
}

template <typename Scalar>
py::array_t<Scalar> copyVec3Array(const std::vector<std::array<Scalar, 3>> &src) {
  py::array_t<Scalar> arr({static_cast<py::ssize_t>(src.size()), static_cast<py::ssize_t>(3)});
  auto view = arr.template mutable_unchecked<2>();
  for (size_t row = 0; row < src.size(); ++row) {
    const auto srow = static_cast<py::ssize_t>(row);
    view(srow, 0) = src[row][0];
    view(srow, 1) = src[row][1];
    view(srow, 2) = src[row][2];
  }
  return arr;
}

} // namespace

void init_volumetric(const py::module_ &mod) {
  py::class_<vol::PlanarAverageResult>(mod, "PlanarAverageResult")
      .def_readonly("axis", &vol::PlanarAverageResult::axis)
      .def_readonly("axis_length_a", &vol::PlanarAverageResult::axis_length_a)
      .def_readonly("positions_a", &vol::PlanarAverageResult::positions_a)
      .def_readonly("planar_average", &vol::PlanarAverageResult::planar_average)
      .def_readonly("macroscopic_average", &vol::PlanarAverageResult::macroscopic_average)
      .def_readonly("vacuum_level", &vol::PlanarAverageResult::vacuum_level)
      .def_readonly("bulk_level", &vol::PlanarAverageResult::bulk_level)
      .def_readonly("work_function_ev", &vol::PlanarAverageResult::work_function_ev);

  py::class_<vol::Slice2D>(mod, "Slice2D")
      .def_readonly("nu", &vol::Slice2D::nu)
      .def_readonly("nv", &vol::Slice2D::nv)
      .def_readonly("width_a", &vol::Slice2D::width_a)
      .def_readonly("height_a", &vol::Slice2D::height_a)
      .def_readonly("min_value", &vol::Slice2D::min_value)
      .def_readonly("max_value", &vol::Slice2D::max_value)
      .def_property_readonly("values", [](const vol::Slice2D &self) {
        py::array_t<double> arr(
            {static_cast<py::ssize_t>(self.nu), static_cast<py::ssize_t>(self.nv)});
        std::ranges::copy(self.values, arr.mutable_data());
        return arr;
      });

  py::class_<vol::PlanarAverageCalculator>(mod, "PlanarAverageCalculator")
      .def_static(
          "compute",
          [](const correlation::core::VolumetricGrid &grid, size_t axis, double macro_window_a,
             std::optional<double> fermi_energy_ev) {
            std::expected<vol::PlanarAverageResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = vol::PlanarAverageCalculator::compute(grid, axis, macro_window_a,
                                                          fermi_energy_ev);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("grid"), py::arg("axis") = 2, py::arg("macro_window_a") = 0.0,
          py::arg("fermi_energy_ev") = std::nullopt)
      .def_static(
          "slice_orthogonal",
          [](const correlation::core::VolumetricGrid &grid, size_t axis, double frac_position) {
            auto res = [&] {
              const py::gil_scoped_release release;
              return vol::PlanarAverageCalculator::sliceOrthogonal(grid, axis, frac_position);
            }();
            return unwrapOrThrow(std::move(res));
          },
          py::arg("grid"), py::arg("axis"), py::arg("frac_position"))
      .def_static(
          "slice_plane",
          [](const correlation::core::VolumetricGrid &grid,
             const std::array<double, 3> &origin_cart, const std::array<double, 3> &u_vec_cart,
             const std::array<double, 3> &v_vec_cart, size_t num_u, size_t num_v) {
            auto res = [&] {
              const py::gil_scoped_release release;
              return vol::PlanarAverageCalculator::slicePlane(grid, origin_cart, u_vec_cart,
                                                              v_vec_cart, num_u, num_v);
            }();
            return unwrapOrThrow(std::move(res));
          },
          py::arg("grid"), py::arg("origin_cart"), py::arg("u_vec_cart"), py::arg("v_vec_cart"),
          py::arg("num_u"), py::arg("num_v"))
      .def_static(
          "charge_density_difference",
          [](const correlation::core::VolumetricGrid &total,
             const std::vector<correlation::core::VolumetricGrid> &subsystems,
             const std::string &result_name) {
            std::expected<correlation::core::VolumetricGrid, std::string> res;
            {
              const py::gil_scoped_release release;
              res = vol::PlanarAverageCalculator::chargeDensityDifference(total, subsystems,
                                                                          result_name);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("total"), py::arg("subsystems"),
          py::arg("result_name") = "charge_density_difference");

  py::class_<vol::BaderOptions>(mod, "BaderOptions")
      .def(py::init<>())
      .def_readwrite("vacuum_tolerance", &vol::BaderOptions::vacuum_tolerance);

  py::class_<vol::BaderAtomResult>(mod, "BaderAtomResult")
      .def_readonly("atom_index", &vol::BaderAtomResult::atom_index)
      .def_readonly("element", &vol::BaderAtomResult::element)
      .def_readonly("charge", &vol::BaderAtomResult::charge)
      .def_readonly("volume_a3", &vol::BaderAtomResult::volume_a3)
      .def_readonly("voxel_count", &vol::BaderAtomResult::voxel_count)
      .def_readonly("max_density", &vol::BaderAtomResult::max_density);

  py::class_<vol::BaderResult>(mod, "BaderResult")
      .def_readonly("atoms", &vol::BaderResult::atoms)
      .def_readonly("total_charge", &vol::BaderResult::total_charge)
      .def_readonly("vacuum_charge", &vol::BaderResult::vacuum_charge)
      .def_readonly("vacuum_voxels", &vol::BaderResult::vacuum_voxels)
      .def_readonly("total_volume_a3", &vol::BaderResult::total_volume_a3)
      .def_readonly("num_maxima", &vol::BaderResult::num_maxima)
      .def_readonly("basin_labels", &vol::BaderResult::basin_labels);

  py::class_<vol::BaderAnalyzer>(mod, "BaderAnalyzer")
      .def_static(
          "analyze",
          [](const correlation::core::VolumetricGrid &grid, const vol::BaderOptions &options) {
            std::expected<vol::BaderResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = vol::BaderAnalyzer::analyze(grid, options);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("grid"), py::arg("options") = vol::BaderOptions{});

  py::class_<vol::IsosurfaceMesh>(mod, "IsosurfaceMesh")
      .def_readonly("isovalue", &vol::IsosurfaceMesh::isovalue)
      .def_readonly("surface_area_a2", &vol::IsosurfaceMesh::surface_area_a2)
      .def_readonly("enclosed_volume_a3", &vol::IsosurfaceMesh::enclosed_volume_a3)
      .def_property_readonly(
          "vertices", [](const vol::IsosurfaceMesh &self) { return copyVec3Array(self.vertices); })
      .def_property_readonly(
          "normals", [](const vol::IsosurfaceMesh &self) { return copyVec3Array(self.normals); })
      .def_property_readonly("triangles", [](const vol::IsosurfaceMesh &self) {
        return copyVec3Array(self.triangles);
      });

  py::class_<vol::IsosurfaceExtractor>(mod, "IsosurfaceExtractor")
      .def_static(
          "extract",
          [](const correlation::core::VolumetricGrid &grid, double isovalue) {
            std::expected<vol::IsosurfaceMesh, std::string> res;
            {
              const py::gil_scoped_release release;
              res = vol::IsosurfaceExtractor::extract(grid, isovalue);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("grid"), py::arg("isovalue"));

  py::class_<vol::WorkFunctionOptions>(mod, "WorkFunctionOptions")
      .def(py::init<>())
      .def_readwrite("axis", &vol::WorkFunctionOptions::axis)
      .def_readwrite("macro_window_a", &vol::WorkFunctionOptions::macro_window_a)
      .def_readwrite("gradient_tol_ev_a", &vol::WorkFunctionOptions::gradient_tol_ev_a)
      .def_readwrite("min_plateau_width_a", &vol::WorkFunctionOptions::min_plateau_width_a)
      .def_readwrite("manual_window_a", &vol::WorkFunctionOptions::manual_window_a);

  py::class_<vol::WorkFunctionResult>(mod, "WorkFunctionResult")
      .def_readonly("planar", &vol::WorkFunctionResult::planar)
      .def_readonly("fermi_energy_ev", &vol::WorkFunctionResult::fermi_energy_ev)
      .def_readonly("vacuum_level_ev", &vol::WorkFunctionResult::vacuum_level_ev)
      .def_readonly("work_function_ev", &vol::WorkFunctionResult::work_function_ev)
      .def_readonly("vacuum_window_start_a", &vol::WorkFunctionResult::vacuum_window_start_a)
      .def_readonly("vacuum_window_end_a", &vol::WorkFunctionResult::vacuum_window_end_a)
      .def_readonly("vacuum_std_ev", &vol::WorkFunctionResult::vacuum_std_ev)
      .def_readonly("work_function_alt_ev", &vol::WorkFunctionResult::work_function_alt_ev)
      .def_readonly("dipole_asymmetry_ev", &vol::WorkFunctionResult::dipole_asymmetry_ev);

  py::class_<vol::WorkFunctionCalculator>(mod, "WorkFunctionCalculator")
      .def_static(
          "calculate",
          [](const correlation::core::VolumetricGrid &grid, double fermi_energy_ev,
             const vol::WorkFunctionOptions &options) {
            std::expected<vol::WorkFunctionResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = vol::WorkFunctionCalculator::calculate(grid, fermi_energy_ev, options);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("potential_grid"), py::arg("fermi_energy_ev"),
          py::arg("options") = vol::WorkFunctionOptions{});
}
