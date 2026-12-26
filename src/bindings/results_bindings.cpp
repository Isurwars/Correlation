/**
 * @file results_bindings.cpp
 * @brief Pybind11 bindings for CalculationResult, ElectronicBands, PdosWeights, PhononData,
 *        and ResultParserFactory (parse_calculation_file / parse_calculation_dir).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results_bindings.hpp"

#include "results/CalculationResult.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <pybind11/complex.h>
#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <stdexcept>
#include <string>

namespace py = pybind11;

namespace {

using namespace correlation::results;
using correlation::results::parsers::ResultParserFactory;

void bindElectronicAndPhononTypes(const py::module_ &mod) {
  py::enum_<CodeOrigin>(mod, "CodeOrigin")
      .value("Unknown", CodeOrigin::Unknown)
      .value("CASTEP", CodeOrigin::CASTEP)
      .value("VASP", CodeOrigin::VASP)
      .value("LAMMPS", CodeOrigin::LAMMPS)
      .value("QuantumEspresso", CodeOrigin::QuantumEspresso)
      .value("CP2K", CodeOrigin::CP2K)
      .value("MLIP", CodeOrigin::MLIP);

  py::class_<StressTensor>(mod, "StressTensor")
      .def_readonly("gpa", &StressTensor::gpa)
      .def("pressure_gpa", &StressTensor::pressureGPa);

  py::class_<ScfStep>(mod, "ScfStep")
      .def_readonly("iteration", &ScfStep::iteration)
      .def_readonly("energy_ev", &ScfStep::energy_ev)
      .def_readonly("delta_energy_ev", &ScfStep::delta_energy_ev)
      .def_readonly("fermi_energy_ev", &ScfStep::fermi_energy_ev);

  py::class_<IonicStep>(mod, "IonicStep")
      .def_readonly("step", &IonicStep::step)
      .def_readonly("total_energy_ev", &IonicStep::total_energy_ev)
      .def_readonly("free_energy_ev", &IonicStep::free_energy_ev)
      .def_readonly("max_force_ev_a", &IonicStep::max_force_ev_a)
      .def_readonly("pressure_gpa", &IonicStep::pressure_gpa)
      .def_readonly("scf_steps", &IonicStep::scf_steps);

  py::class_<ElectronicBands>(mod, "ElectronicBands")
      .def_readonly("num_spins", &ElectronicBands::num_spins)
      .def_readonly("is_spin_orbit", &ElectronicBands::is_spin_orbit)
      .def_readonly("num_kpoints", &ElectronicBands::num_kpoints)
      .def_readonly("num_bands", &ElectronicBands::num_bands)
      .def_readonly("fermi_energy_ev", &ElectronicBands::fermi_energy_ev)
      .def_readonly("num_electrons", &ElectronicBands::num_electrons)
      .def_readonly("kpoints", &ElectronicBands::kpoints)
      .def_readonly("kpoint_weights", &ElectronicBands::kpoint_weights)
      .def("eigenvalue", &ElectronicBands::eigenvalue)
      .def("eigenvalues_numpy", [](const ElectronicBands &bands) {
        return py::array_t<double>(
            {static_cast<py::ssize_t>(bands.num_spins),
             static_cast<py::ssize_t>(bands.num_kpoints),
             static_cast<py::ssize_t>(bands.num_bands)},
            bands.eigenvalues_ev.data());
      });

  py::class_<PdosWeights>(mod, "PdosWeights")
      .def_readonly("num_spins", &PdosWeights::num_spins)
      .def_readonly("num_kpoints", &PdosWeights::num_kpoints)
      .def_readonly("num_bands", &PdosWeights::num_bands)
      .def_readonly("num_orbitals", &PdosWeights::num_orbitals)
      .def_readonly("orbital_atom_index", &PdosWeights::orbital_atom_index)
      .def_readonly("orbital_angular_momentum", &PdosWeights::orbital_angular_momentum)
      .def("weight", &PdosWeights::weight)
      .def("weights_numpy", [](const PdosWeights &pdos) {
        return py::array_t<double>(
            {static_cast<py::ssize_t>(pdos.num_spins),
             static_cast<py::ssize_t>(pdos.num_kpoints),
             static_cast<py::ssize_t>(pdos.num_bands),
             static_cast<py::ssize_t>(pdos.num_orbitals)},
            pdos.weights.data());
      });

  py::class_<PhononMode>(mod, "PhononMode")
      .def_readonly("frequency_cm1", &PhononMode::frequency_cm1)
      .def_readonly("frequency_thz", &PhononMode::frequency_thz)
      .def_readonly("ir_intensity", &PhononMode::ir_intensity)
      .def_readonly("raman_activity", &PhononMode::raman_activity)
      .def_readonly("eigenvectors", &PhononMode::eigenvectors);

  py::class_<PhononData>(mod, "PhononData")
      .def_readonly("num_atoms", &PhononData::num_atoms)
      .def_readonly("qpoints", &PhononData::qpoints)
      .def_readonly("qpoint_weights", &PhononData::qpoint_weights)
      .def_readonly("modes_by_qpoint", &PhononData::modes_by_qpoint)
      .def_readonly("dos_frequencies_cm1", &PhononData::dos_frequencies_cm1)
      .def_readonly("dos_values", &PhononData::dos_values);

  py::class_<ThermoSeries>(mod, "ThermoSeries")
      .def_readonly("column_names", &ThermoSeries::column_names)
      .def_readonly("columns", &ThermoSeries::columns)
      .def("row_count", &ThermoSeries::rowCount)
      .def("has_column", &ThermoSeries::hasColumn);
}

void bindCalculationResult(py::module_ &mod) {
  py::class_<CalculationResult>(mod, "CalculationResult")
      .def_readonly("origin", &CalculationResult::origin)
      .def_readonly("source_path", &CalculationResult::source_path)
      .def_readonly("code_version", &CalculationResult::code_version)
      .def_readonly("converged", &CalculationResult::converged)
      .def_readonly("total_energy_ev", &CalculationResult::total_energy_ev)
      .def_readonly("free_energy_ev", &CalculationResult::free_energy_ev)
      .def_readonly("fermi_energy_ev", &CalculationResult::fermi_energy_ev)
      .def_readonly("stress", &CalculationResult::stress)
      .def_readonly("forces_ev_a", &CalculationResult::forces_ev_a)
      .def_readonly("mulliken_charges", &CalculationResult::mulliken_charges)
      .def_readonly("magnetic_moments", &CalculationResult::magnetic_moments)
      .def_readonly("ionic_history", &CalculationResult::ionic_history)
      .def_readonly("bands", &CalculationResult::bands)
      .def_readonly("pdos", &CalculationResult::pdos)
      .def_readonly("phonons", &CalculationResult::phonons)
      .def_readonly("grids", &CalculationResult::grids)
      .def_readonly("thermo_runs", &CalculationResult::thermo_runs)
      .def_readonly("trajectory", &CalculationResult::trajectory)
      .def_readonly("metadata", &CalculationResult::metadata)
      .def("max_force_magnitude", &CalculationResult::maxForceMagnitude);

  mod.def(
      "parse_calculation_file",
      [](const std::string &path) {
        const py::gil_scoped_release release;
        auto res = ResultParserFactory::instance().parseFile(path);
        if (!res) {
          throw std::runtime_error(res.error());
        }
        return std::move(*res);
      },
      py::arg("path"), "Parse a single DFT/MD calculation output file into a CalculationResult.");

  mod.def(
      "parse_calculation_dir",
      [](const std::string &dir, const std::string &seed) {
        const py::gil_scoped_release release;
        auto res = ResultParserFactory::instance().parseDirectory(dir, seed);
        if (!res) {
          throw std::runtime_error(res.error());
        }
        return std::move(*res);
      },
      py::arg("dir"), py::arg("seed") = "",
      "Scan a calculation directory and merge all companion outputs into a CalculationResult.");
}

} // namespace

void init_results(py::module_ &mod) {
  bindElectronicAndPhononTypes(mod);
  bindCalculationResult(mod);
}
