/**
 * @file mlip_phonon_bindings.cpp
 * @brief Pybind11 bindings for FrozenPhononCalculator and harmonic lattice dynamics types.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/ml/FrozenPhononCalculator.hpp"
#include "core/Cell.hpp"
#include "mlip_bindings_internal.hpp"

#include <complex>
#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <span>
#include <stdexcept>

namespace correlation::bindings::mlip_detail {

using namespace correlation::mlip;
using namespace correlation::calculators;

void bindFrozenPhonon(const py::module_ &mod) {
  py::enum_<FiniteDifferenceScheme>(mod, "FiniteDifferenceScheme",
                                    "Finite-difference scheme for force-constant evaluation.")
      .value("Central", FiniteDifferenceScheme::Central)
      .value("Forward", FiniteDifferenceScheme::Forward)
      .export_values();

  py::class_<QPointPathSegment>(mod, "QPointPathSegment",
                                "Linear reciprocal-space path segment for phonon band dispersion.")
      .def(py::init<>())
      .def(py::init([](std::array<double, 3> start, std::array<double, 3> end,
                       std::string start_label, std::string end_label, size_t num_points) {
             QPointPathSegment seg;
             seg.start = correlation::math::Vector3<double>(start);
             seg.end = correlation::math::Vector3<double>(end);
             seg.start_label = std::move(start_label);
             seg.end_label = std::move(end_label);
             seg.num_points = num_points;
             return seg;
           }),
           py::arg("start"), py::arg("end"), py::arg("start_label") = "G",
           py::arg("end_label") = "X", py::arg("num_points") = 21)
      .def_readwrite("start_label", &QPointPathSegment::start_label)
      .def_readwrite("end_label", &QPointPathSegment::end_label)
      .def_readwrite("num_points", &QPointPathSegment::num_points);

  py::class_<FrozenPhononParams>(mod, "FrozenPhononParams",
                                 "Configuration parameters for FrozenPhononCalculator.")
      .def(py::init<>())
      .def_readwrite("model", &FrozenPhononParams::model)
      .def_readwrite("displacement_step", &FrozenPhononParams::displacement_step)
      .def_readwrite("diff_scheme", &FrozenPhononParams::diff_scheme)
      .def_readwrite("supercell_dims", &FrozenPhononParams::supercell_dims)
      .def_readwrite("q_mesh", &FrozenPhononParams::q_mesh)
      .def_readwrite("band_path", &FrozenPhononParams::band_path)
      .def_readwrite("dos_sigma_mev", &FrozenPhononParams::dos_sigma_mev)
      .def_readwrite("dos_num_bins", &FrozenPhononParams::dos_num_bins)
      .def_readwrite("dos_e_min_mev", &FrozenPhononParams::dos_e_min_mev)
      .def_readwrite("dos_e_max_mev", &FrozenPhononParams::dos_e_max_mev)
      .def_readwrite("enforce_asr", &FrozenPhononParams::enforce_asr)
      .def_readwrite("symmetrize_fc", &FrozenPhononParams::symmetrize_fc)
      .def_readwrite("compute_eigenvectors", &FrozenPhononParams::compute_eigenvectors)
      .def_readwrite("temperatures_k", &FrozenPhononParams::temperatures_k)
      .def_readwrite("frequency_cutoff_thz", &FrozenPhononParams::frequency_cutoff_thz)
      .def_readwrite("compute_eliashberg", &FrozenPhononParams::compute_eliashberg)
      .def_readwrite("mu_star", &FrozenPhononParams::mu_star)
      .def_readwrite("electronic_temp_k", &FrozenPhononParams::electronic_temp_k)
      .def_readwrite("omega_min_mev", &FrozenPhononParams::omega_min_mev);

  py::class_<SupercellMapping>(mod, "SupercellMapping",
                               "Replicated supercell and primitive-to-supercell index mappings.")
      .def(py::init<>())
      .def_readonly("supercell", &SupercellMapping::supercell)
      .def_readonly("dims", &SupercellMapping::dims)
      .def_readonly("num_prim_atoms", &SupercellMapping::num_prim_atoms)
      .def_readonly("super_to_prim_atom", &SupercellMapping::super_to_prim_atom)
      .def_readonly("super_cell_idx", &SupercellMapping::super_cell_idx);

  py::class_<PhononModeSet>(mod, "PhononModeSet",
                            "Harmonic phonon eigenmodes at a single fractional wavevector q.")
      .def(py::init<>())
      .def_readonly("frequencies_thz", &PhononModeSet::frequencies_thz)
      .def_readonly("frequencies_mev", &PhononModeSet::frequencies_mev)
      .def_readonly("participation_ratios", &PhononModeSet::participation_ratios)
      .def_property_readonly(
          "eigenvectors",
          [](py::object &obj) -> py::array_t<std::complex<double>> {
            const auto &modes = obj.cast<const PhononModeSet &>();
            const size_t dim = modes.frequencies_thz.size();
            return makeEmptyOr2D<std::complex<double>>(modes.eigenvectors, dim, dim, obj);
          },
          "Zero-copy (3*N_prim, 3*N_prim) complex128 array where row m is mode m's eigenvector.");

  py::class_<PhononDispersion>(mod, "PhononDispersion",
                               "Phonon band dispersion sampled along a reciprocal-space path.")
      .def(py::init<>())
      .def_readonly("q_distances", &PhononDispersion::q_distances)
      .def_readonly("bands_thz", &PhononDispersion::bands_thz)
      .def_readonly("bands_mev", &PhononDispersion::bands_mev)
      .def_readonly("high_sym_ticks", &PhononDispersion::high_sym_ticks);

  py::class_<HarmonicThermodynamics>(mod, "HarmonicThermodynamics",
                                     "Harmonic vibrational thermodynamic properties at T (K).")
      .def(py::init<>())
      .def_readonly("temperature_k", &HarmonicThermodynamics::temperature_k)
      .def_readonly("zpe_ev_per_atom", &HarmonicThermodynamics::zpe_ev_per_atom)
      .def_readonly("free_energy_ev_per_atom", &HarmonicThermodynamics::free_energy_ev_per_atom)
      .def_readonly("internal_energy_ev_per_atom",
                    &HarmonicThermodynamics::internal_energy_ev_per_atom)
      .def_readonly("entropy_kb_per_atom", &HarmonicThermodynamics::entropy_kb_per_atom)
      .def_readonly("heat_capacity_kb_per_atom",
                    &HarmonicThermodynamics::heat_capacity_kb_per_atom);

  py::class_<FrozenPhononResult>(mod, "FrozenPhononResult",
                                 "Output bundle for FrozenPhononCalculator.")
      .def(py::init<>())
      .def_readonly("phonon_dos", &FrozenPhononResult::phonon_dos)
      .def_readonly("eliashberg_a2f", &FrozenPhononResult::eliashberg_a2f)
      .def_readonly("superconducting", &FrozenPhononResult::superconducting)
      .def_readonly("gamma_modes", &FrozenPhononResult::gamma_modes)
      .def_readonly("dispersion", &FrozenPhononResult::dispersion)
      .def_readonly("thermodynamics", &FrozenPhononResult::thermodynamics)
      .def_readonly("fermi_dos_gradients", &FrozenPhononResult::fermi_dos_gradients)
      .def_readonly("atom_fermi_dos", &FrozenPhononResult::atom_fermi_dos)
      .def_readonly("num_prim_atoms", &FrozenPhononResult::num_prim_atoms)
      .def_readonly("num_super_atoms", &FrozenPhononResult::num_super_atoms)
      .def_readonly("imaginary_mode_count", &FrozenPhononResult::imaginary_mode_count)
      .def_property_readonly(
          "force_constants",
          [](py::object &obj) -> py::array_t<double> {
            const auto &res = obj.cast<const FrozenPhononResult &>();
            return makeEmptyOr2D<double>(res.force_constants, 3 * res.num_prim_atoms,
                                         3 * res.num_super_atoms, obj);
          },
          "Zero-copy (3*N_prim, 3*N_super) float64 force-constant matrix in eV/A^2.");

  py::class_<FrozenPhononCalculator, BaseCalculator>(
      mod, "FrozenPhononCalculator",
      "Finite-displacement harmonic frozen-phonon calculator (DOS, dispersion, thermodynamics).")
      .def(py::init<>())
      .def(py::init<const MLIPInterface *>(), py::arg("model") = nullptr, py::keep_alive<1, 2>())
      .def("set_model", &FrozenPhononCalculator::setModel, py::arg("model"), py::keep_alive<1, 2>())
      .def("get_model", &FrozenPhononCalculator::getModel,
           py::return_value_policy::reference_internal)
      .def_static("build_supercell", &FrozenPhononCalculator::buildSupercell, py::arg("prim"),
                  py::arg("dims"))
      .def_static(
          "calculate",
          [](const correlation::core::Cell &cell, const FrozenPhononParams &params) {
            const py::gil_scoped_release release;
            return FrozenPhononCalculator::calculate(cell, params, nullptr);
          },
          py::arg("cell"), py::arg("params") = FrozenPhononParams{},
          "Run end-to-end frozen-phonon calculation using an MLIP force evaluator.")
      .def_static(
          "calculate_from_force_constants",
          [](const correlation::core::Cell &prim, const SupercellMapping &mapping,
             const py::array_t<double, py::array::c_style | py::array::forcecast> &fc_arr,
             const FrozenPhononParams &params) {
            if (fc_arr.ndim() != 2) {
              throw std::invalid_argument(
                  "force_constants must be a 2D array of shape (3*N_prim, 3*N_super).");
            }
            const std::span<const double> fc_span(fc_arr.data(),
                                                  static_cast<size_t>(fc_arr.size()));
            const py::gil_scoped_release release;
            return FrozenPhononCalculator::calculateFromForceConstants(prim, mapping, fc_span,
                                                                       params, nullptr);
          },
          py::arg("prim"), py::arg("mapping"), py::arg("force_constants"),
          py::arg("params") = FrozenPhononParams{},
          "Run phonon DOS, dispersion, and thermodynamic analysis from a pre-computed force "
          "constant matrix (3*N_prim, 3*N_super) in eV/A^2.");
}

} // namespace correlation::bindings::mlip_detail
