/**
 * @file symmetry_bindings.cpp
 * @brief Pybind11 bindings for SymmetryService, KPathGenerator, and VolumetricGrid.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "symmetry_bindings.hpp"

#include "core/VolumetricGrid.hpp"
#include "core/kspace/KPathGenerator.hpp"
#include "core/symmetry/SymmetryService.hpp"

#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <stdexcept>
#include <vector>

namespace py = pybind11;

namespace {

using correlation::core::Cell;
using correlation::core::VolumetricGrid;
using correlation::core::kspace::HighSymmetryPoint;
using correlation::core::kspace::KPath;
using correlation::core::kspace::KPathGenerator;
using correlation::core::kspace::KPathSegment;
using correlation::core::symmetry::BravaisLattice;
using correlation::core::symmetry::CrystalSystem;
using correlation::core::symmetry::IrreducibleKMesh;
using correlation::core::symmetry::SymmetryDataset;
using correlation::core::symmetry::SymmetryOperation;
using correlation::core::symmetry::SymmetryService;

template <typename T> T unwrapOrThrow(std::expected<T, std::string> &&res) {
  if (!res) {
    throw std::runtime_error(res.error());
  }
  return std::move(*res);
}

void bindSymmetryTypes(py::module_ &mod) {
  py::enum_<CrystalSystem>(mod, "CrystalSystem")
      .value("Triclinic", CrystalSystem::Triclinic)
      .value("Monoclinic", CrystalSystem::Monoclinic)
      .value("Orthorhombic", CrystalSystem::Orthorhombic)
      .value("Tetragonal", CrystalSystem::Tetragonal)
      .value("Trigonal", CrystalSystem::Trigonal)
      .value("Hexagonal", CrystalSystem::Hexagonal)
      .value("Cubic", CrystalSystem::Cubic);

  py::enum_<BravaisLattice>(mod, "BravaisLattice")
      .value("TriclinicP", BravaisLattice::TriclinicP)
      .value("MonoclinicP", BravaisLattice::MonoclinicP)
      .value("MonoclinicC", BravaisLattice::MonoclinicC)
      .value("OrthorhombicP", BravaisLattice::OrthorhombicP)
      .value("OrthorhombicC", BravaisLattice::OrthorhombicC)
      .value("OrthorhombicI", BravaisLattice::OrthorhombicI)
      .value("OrthorhombicF", BravaisLattice::OrthorhombicF)
      .value("TetragonalP", BravaisLattice::TetragonalP)
      .value("TetragonalI", BravaisLattice::TetragonalI)
      .value("RhombohedralR", BravaisLattice::RhombohedralR)
      .value("HexagonalP", BravaisLattice::HexagonalP)
      .value("CubicP", BravaisLattice::CubicP)
      .value("CubicI", BravaisLattice::CubicI)
      .value("CubicF", BravaisLattice::CubicF);

  py::class_<SymmetryOperation>(mod, "SymmetryOperation")
      .def_readonly("rotation", &SymmetryOperation::rotation)
      .def_readonly("translation", &SymmetryOperation::translation);

  py::class_<SymmetryDataset>(mod, "SymmetryDataset")
      .def_readonly("spacegroup_number", &SymmetryDataset::spacegroup_number)
      .def_readonly("international_symbol", &SymmetryDataset::international_symbol)
      .def_readonly("hall_symbol", &SymmetryDataset::hall_symbol)
      .def_readonly("pointgroup_symbol", &SymmetryDataset::pointgroup_symbol)
      .def_readonly("hall_number", &SymmetryDataset::hall_number)
      .def_readonly("crystal_system", &SymmetryDataset::crystal_system)
      .def_readonly("bravais_lattice", &SymmetryDataset::bravais_lattice)
      .def_readonly("operations", &SymmetryDataset::operations)
      .def_readonly("wyckoffs", &SymmetryDataset::wyckoffs)
      .def_readonly("equivalent_atoms", &SymmetryDataset::equivalent_atoms)
      .def_readonly("transformation_matrix", &SymmetryDataset::transformation_matrix)
      .def_readonly("origin_shift", &SymmetryDataset::origin_shift);

  py::class_<IrreducibleKMesh>(mod, "IrreducibleKMesh")
      .def_readonly("mesh", &IrreducibleKMesh::mesh)
      .def_readonly("is_shift", &IrreducibleKMesh::is_shift)
      .def_readonly("kpoints", &IrreducibleKMesh::kpoints)
      .def_readonly("weights", &IrreducibleKMesh::weights)
      .def_readonly("multiplicities", &IrreducibleKMesh::multiplicities)
      .def_readonly("total_grid_points", &IrreducibleKMesh::total_grid_points);

  py::class_<SymmetryService>(mod, "SymmetryService")
      .def_static(
          "analyze",
          [](const Cell &cell, double symprec, double angle_tolerance) {
            py::gil_scoped_release release;
            return unwrapOrThrow(SymmetryService::analyze(cell, symprec, angle_tolerance));
          },
          py::arg("cell"), py::arg("symprec") = 1e-5, py::arg("angle_tolerance") = -1.0)
      .def_static(
          "find_primitive",
          [](const Cell &cell, double symprec, double angle_tolerance) {
            py::gil_scoped_release release;
            return unwrapOrThrow(SymmetryService::findPrimitive(cell, symprec, angle_tolerance));
          },
          py::arg("cell"), py::arg("symprec") = 1e-5, py::arg("angle_tolerance") = -1.0)
      .def_static(
          "standardize_cell",
          [](const Cell &cell, bool to_primitive, bool no_idealize, double symprec,
             double angle_tolerance) {
            py::gil_scoped_release release;
            return unwrapOrThrow(SymmetryService::standardizeCell(cell, to_primitive, no_idealize,
                                                                  symprec, angle_tolerance));
          },
          py::arg("cell"), py::arg("to_primitive") = false, py::arg("no_idealize") = false,
          py::arg("symprec") = 1e-5, py::arg("angle_tolerance") = -1.0)
      .def_static(
          "niggli_reduce",
          [](const Cell &cell, double eps) {
            py::gil_scoped_release release;
            return unwrapOrThrow(SymmetryService::niggliReduce(cell, eps));
          },
          py::arg("cell"), py::arg("eps") = 1e-5)
      .def_static(
          "get_irreducible_kmesh",
          [](const Cell &cell, const std::array<int, 3> &mesh, const std::array<int, 3> &is_shift,
             bool is_time_reversal, double symprec) {
            py::gil_scoped_release release;
            return unwrapOrThrow(SymmetryService::getIrreducibleKMesh(
                cell, mesh, is_shift, is_time_reversal, symprec));
          },
          py::arg("cell"), py::arg("mesh"), py::arg("is_shift") = std::array<int, 3>{0, 0, 0},
          py::arg("is_time_reversal") = true, py::arg("symprec") = 1e-5);
}

void bindKPathAndGrid(py::module_ &mod) {
  py::class_<HighSymmetryPoint>(mod, "HighSymmetryPoint")
      .def_readonly("label", &HighSymmetryPoint::label)
      .def_readonly("coords", &HighSymmetryPoint::coords);

  py::class_<KPathSegment>(mod, "KPathSegment")
      .def_readonly("start", &KPathSegment::start)
      .def_readonly("end", &KPathSegment::end);

  py::class_<KPath>(mod, "KPath")
      .def_readonly("bravais_lattice", &KPath::bravais_lattice)
      .def_readonly("extended_label", &KPath::extended_label)
      .def_readonly("special_points", &KPath::special_points)
      .def_readonly("segments", &KPath::segments)
      .def_readonly("sampled_kpoints", &KPath::sampled_kpoints)
      .def_readonly("cumulative_distances", &KPath::cumulative_distances)
      .def_readonly("tick_positions", &KPath::tick_positions);

  py::class_<KPathGenerator>(mod, "KPathGenerator")
      .def_static(
          "generate",
          [](const Cell &cell, int points_per_segment, double symprec) {
            py::gil_scoped_release release;
            return unwrapOrThrow(KPathGenerator::generate(cell, points_per_segment, symprec));
          },
          py::arg("cell"), py::arg("points_per_segment") = 20, py::arg("symprec") = 1e-5);

  py::class_<VolumetricGrid>(mod, "VolumetricGrid")
      .def(py::init([](const Cell &cell,
                       const py::array_t<double, py::array::c_style | py::array::forcecast> &arr,
                       std::string name, std::string units) {
             if (arr.ndim() != 3) {
               throw std::invalid_argument("VolumetricGrid expects a 3D NumPy array (nx, ny, nz).");
             }
             const std::array<size_t, 3> dims = {static_cast<size_t>(arr.shape(0)),
                                                 static_cast<size_t>(arr.shape(1)),
                                                 static_cast<size_t>(arr.shape(2))};
             std::vector<double> vals(arr.data(), arr.data() + arr.size());
             return VolumetricGrid(cell, dims, std::move(vals), std::move(name), std::move(units));
           }),
           py::arg("cell"), py::arg("values"), py::arg("name") = "", py::arg("units") = "")
      .def_property_readonly("dims", &VolumetricGrid::dims)
      .def_property_readonly("name", &VolumetricGrid::name)
      .def_property_readonly("units", &VolumetricGrid::units)
      .def_property_readonly("voxel_volume", &VolumetricGrid::voxelVolume)
      .def("sample_fractional", &VolumetricGrid::sampleFractional)
      .def("integrate", &VolumetricGrid::integrate)
      .def("min_value", &VolumetricGrid::minValue)
      .def("max_value", &VolumetricGrid::maxValue)
      .def("planar_average", &VolumetricGrid::planarAverage, py::arg("axis"))
      .def("to_numpy", [](const VolumetricGrid &grid) {
        const auto &d = grid.dims();
        return py::array_t<double>({d[0], d[1], d[2]}, grid.data().data());
      });
}

} // namespace

void init_symmetry(py::module_ &mod) {
  bindSymmetryTypes(mod);
  bindKPathAndGrid(mod);
}
