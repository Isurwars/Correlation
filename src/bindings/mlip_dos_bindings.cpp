/**
 * @file mlip_dos_bindings.cpp
 * @brief Pybind11 bindings for TDOSCalculator, LDOSPostProcessor, and EliashbergCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/ml/EliashbergCalculator.hpp"
#include "calculators/scattering/LDOSPostProcessor.hpp"
#include "calculators/scattering/TDOSCalculator.hpp"
#include "core/Cell.hpp"
#include "mlip_bindings_internal.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <span>

namespace correlation::bindings::mlip_detail {

using namespace correlation::mlip;
using namespace correlation::calculators;

void bindTdos(const py::module_ &mod) {
  py::class_<BandGapInfo>(mod, "BandGapInfo",
                          "Electronic band-edge and gap summary around E_F = 0 eV.")
      .def(py::init<>())
      .def_readwrite("band_gap", &BandGapInfo::band_gap)
      .def_readwrite("vbm_energy", &BandGapInfo::vbm_energy)
      .def_readwrite("cbm_energy", &BandGapInfo::cbm_energy)
      .def_readwrite("is_metallic", &BandGapInfo::is_metallic);

  py::class_<LDOSPostProcessor>(mod, "LDOSPostProcessor",
                                "Stateless electronic LDOS/TDOS post-processing utilities.")
      .def_static(
          "broaden_spectrum",
          [](const std::vector<real_t> &energies, const std::vector<real_t> &dos,
             correlation::analysis::LDOSBroadeningKernel kernel, real_t sigma) {
            return LDOSPostProcessor::broadenSpectrum(energies, dos, kernel, sigma);
          },
          py::arg("energies"), py::arg("dos"), py::arg("kernel"), py::arg("sigma"))
      .def_static(
          "rebin_spectrum",
          [](const std::vector<real_t> &src_e, const std::vector<real_t> &src_dos,
             const std::vector<real_t> &dst_e) {
            return LDOSPostProcessor::rebinSpectrum(src_e, src_dos, dst_e);
          },
          py::arg("src_energies"), py::arg("src_dos"), py::arg("dst_energies"))
      .def_static(
          "evaluate_fermi_dos",
          [](const std::vector<real_t> &energies, const std::vector<real_t> &dos,
             real_t electronic_temp_k) {
            return LDOSPostProcessor::evaluateFermiDos(energies, dos, electronic_temp_k);
          },
          py::arg("energies"), py::arg("dos"),
          py::arg("electronic_temp_k") = static_cast<real_t>(0.0))
      .def_static(
          "detect_band_gap",
          [](const std::vector<real_t> &energies, const std::vector<real_t> &dos,
             real_t threshold) {
            return LDOSPostProcessor::detectBandGap(energies, dos, threshold);
          },
          py::arg("energies"), py::arg("dos"), py::arg("threshold") = static_cast<real_t>(1e-3))
      .def_static(
          "compute_integrated_dos",
          [](const std::vector<real_t> &energies, const std::vector<real_t> &dos) {
            return LDOSPostProcessor::computeIntegratedDos(energies, dos);
          },
          py::arg("energies"), py::arg("dos"));

  // ------------------------------------------------------------------
  // TDOSParams & LDOSResult
  // ------------------------------------------------------------------
  py::class_<TDOSParams>(mod, "TDOSParams",
                         "Configuration parameters for Total Density of States (TDOS) calculation.")
      .def(py::init<>())
      .def(py::init([](real_t e_min, real_t e_max, const MLIPInterface *model) {
             TDOSParams params;
             params.e_min = e_min;
             params.e_max = e_max;
             params.model = model;
             return params;
           }),
           py::arg("e_min") = static_cast<real_t>(-30.0),
           py::arg("e_max") = static_cast<real_t>(15.0), py::arg("model") = nullptr)
      .def_readwrite("e_min", &TDOSParams::e_min, "Lower energy bound in eV (relative to E_F).")
      .def_readwrite("e_max", &TDOSParams::e_max, "Upper energy bound in eV (relative to E_F).")
      .def_readwrite("model", &TDOSParams::model, "MLIPInterface model pointer.")
      .def_readwrite("broadening_kernel", &TDOSParams::broadening_kernel)
      .def_readwrite("broadening_sigma", &TDOSParams::broadening_sigma)
      .def_readwrite("electronic_temp_k", &TDOSParams::electronic_temp_k)
      .def_readwrite("gap_threshold", &TDOSParams::gap_threshold)
      .def_readwrite("rebin_num_bins", &TDOSParams::rebin_num_bins)
      .def_readwrite("compute_idos", &TDOSParams::compute_idos)
      .def_readwrite("retain_per_atom_ldos", &TDOSParams::retain_per_atom_ldos);

  py::class_<LDOSResult>(mod, "LDOSResult",
                         "Comprehensive TDOS, IDOS, electronic diagnostics, and per-atom LDOS.")
      .def(py::init<>())
      .def_readonly("tdos", &LDOSResult::tdos)
      .def_readonly("idos", &LDOSResult::idos)
      .def_readonly("diagnostics", &LDOSResult::diagnostics)
      .def_readonly("ldos_bins", &LDOSResult::ldos_bins)
      .def_property_readonly(
          "per_atom_ldos",
          [](py::object &obj) -> py::array_t<real_t> {
            const auto &res = obj.cast<const LDOSResult &>();
            const size_t n_atoms =
                (res.ldos_bins > 0) ? (res.per_atom_ldos.size() / res.ldos_bins) : 0;
            return makeEmptyOr2D<real_t>(res.per_atom_ldos, n_atoms, res.ldos_bins, obj);
          },
          "Zero-copy (N_atoms, N_bins) per-atom LDOS NumPy array.");

  // ------------------------------------------------------------------
  // TDOSCalculator
  // ------------------------------------------------------------------
  py::class_<TDOSCalculator, BaseCalculator>(mod, "TDOSCalculator",
                                             "Calculator for MLIP Total Density of States (TDOS).")
      .def(py::init<>())
      .def(py::init<const MLIPInterface *>(), py::arg("model") = nullptr,
           "Construct TDOSCalculator with an optional MLIP model engine.")
      .def("set_model", &TDOSCalculator::setModel, py::arg("model"),
           "Set or update the MLIP model engine.")
      .def("get_model", &TDOSCalculator::getModel, "Get pointer to attached MLIP model engine.")
      .def_static(
          "calculate",
          [](const correlation::core::Cell &cell, const TDOSParams &params) {
            const py::gil_scoped_release release;
            return TDOSCalculator::calculate(cell, params);
          },
          py::arg("cell"), py::arg("params") = TDOSParams{},
          "Calculate Total Density of States for a single cell.")
      .def_static(
          "calculate_detailed",
          [](const correlation::core::Cell &cell, const TDOSParams &params) {
            const py::gil_scoped_release release;
            return TDOSCalculator::calculateDetailed(cell, params);
          },
          py::arg("cell"), py::arg("params") = TDOSParams{},
          "Calculate TDOS, IDOS, electronic diagnostics, and optional per-atom LDOS for a cell.")
      .def_static(
          "calculate_trajectory",
          [](const correlation::core::Trajectory &traj, const TDOSParams &params) {
            const py::gil_scoped_release release;
            return TDOSCalculator::calculateTrajectory(traj, params, nullptr);
          },
          py::arg("traj"), py::arg("params") = TDOSParams{},
          "Calculate frame-averaged Total Density of States for a trajectory.")
      .def_static(
          "calculate_trajectory_detailed",
          [](const correlation::core::Trajectory &traj, const TDOSParams &params) {
            const py::gil_scoped_release release;
            return TDOSCalculator::calculateTrajectoryDetailed(traj, params, nullptr);
          },
          py::arg("traj"), py::arg("params") = TDOSParams{},
          "Calculate trajectory-averaged TDOS, IDOS, and electronic diagnostics.");
}

void bindEliashberg(const py::module_ &mod) {
  py::class_<EliashbergParams>(mod, "EliashbergParams",
                               "Parameters for Hybrid MLIP-VDOS Eliashberg alpha^2F(omega).")
      .def(py::init<>())
      .def_readwrite("model", &EliashbergParams::model)
      .def_readwrite("mu_star", &EliashbergParams::mu_star)
      .def_readwrite("coupling_mode", &EliashbergParams::coupling_mode)
      .def_readwrite("displacement_step", &EliashbergParams::displacement_step)
      .def_readwrite("max_coupling_frames", &EliashbergParams::max_coupling_frames)
      .def_readwrite("samples_per_species", &EliashbergParams::samples_per_species)
      .def_readwrite("electronic_temp_k", &EliashbergParams::electronic_temp_k)
      .def_readwrite("omega_min_mev", &EliashbergParams::omega_min_mev);

  py::class_<SpeciesCouplingWeights>(mod, "SpeciesCouplingWeights",
                                     "Species-resolved MLIP deformation sensitivity proxy.")
      .def(py::init<>())
      .def_readonly("eta_by_species", &SpeciesCouplingWeights::eta_by_species)
      .def_readonly("fermi_dos_by_species", &SpeciesCouplingWeights::fermi_dos_by_species)
      .def_readonly("total_fermi_dos", &SpeciesCouplingWeights::total_fermi_dos);

  py::class_<EliashbergResult>(mod, "EliashbergResult",
                               "Output bundle for Eliashberg alpha^2F(omega) estimation.")
      .def(py::init<>())
      .def_readonly("spectral_function", &EliashbergResult::spectral_function)
      .def_readonly("diagnostics", &EliashbergResult::diagnostics)
      .def_readonly("coupling_weights", &EliashbergResult::coupling_weights);

  py::class_<EliashbergCalculator, BaseCalculator>(
      mod, "EliashbergCalculator",
      "Hybrid MLIP-VDOS Eliashberg spectral function alpha^2F(omega) and Allen-Dynes T_c "
      "estimator.")
      .def(py::init<>())
      .def(py::init<const MLIPInterface *>(), py::arg("model") = nullptr)
      .def("set_model", &EliashbergCalculator::setModel, py::arg("model"))
      .def("get_model", &EliashbergCalculator::getModel)
      .def_static(
          "compute_from_spectrum",
          [](const std::vector<real_t> &omega_mev, const std::vector<real_t> &a2f, real_t mu_star,
             real_t omega_min_mev) {
            return EliashbergCalculator::computeFromSpectrum(omega_mev, a2f, mu_star,
                                                             omega_min_mev);
          },
          py::arg("omega_mev"), py::arg("a2f"), py::arg("mu_star") = static_cast<real_t>(0.10),
          py::arg("omega_min_mev") = static_cast<real_t>(0.5),
          "Compute lambda, omega_log, omega_2, McMillan and Allen-Dynes T_c from alpha^2F(omega).")
      .def_static(
          "calculate",
          [](const correlation::core::Trajectory &traj,
             const correlation::analysis::Histogram &vdos_vib, const EliashbergParams &params) {
            const py::gil_scoped_release release;
            return EliashbergCalculator::calculate(traj, vdos_vib, params, nullptr, nullptr);
          },
          py::arg("traj"), py::arg("vdos_vib"), py::arg("params") = EliashbergParams{},
          "Estimate Eliashberg alpha^2F(omega) and superconducting diagnostics from trajectory and "
          "vibrational VDOS.");
}

} // namespace correlation::bindings::mlip_detail
