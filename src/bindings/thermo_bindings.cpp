/**
 * @file thermo_bindings.cpp
 * @brief pybind11 bindings for ThermoAnalyzer, TransportCalculator, SpatialBinner,
 *        and ElasticConstantsCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "thermo_bindings.hpp"
#include "analysis/thermo/ConvexHullAnalyzer.hpp"
#include "analysis/thermo/ElasticConstantsCalculator.hpp"
#include "analysis/thermo/EosWorkflow.hpp"
#include "analysis/thermo/EquationOfStateFitter.hpp"
#include "analysis/thermo/SpatialBinner.hpp"
#include "analysis/thermo/ThermoAnalyzer.hpp"
#include "analysis/thermo/TransportCalculator.hpp"

#include <pybind11/stl.h>
#include <stdexcept>

namespace py = pybind11;
namespace th = correlation::analysis::thermo;

namespace {

template <typename T> T unwrapOrThrow(std::expected<T, std::string> res) {
  if (!res) {
    throw std::runtime_error(res.error());
  }
  return std::move(res.value());
}

} // namespace

void init_thermo(const py::module_ &mod) {
  py::class_<th::ThermoColumnStats>(mod, "ThermoColumnStats")
      .def_readonly("name", &th::ThermoColumnStats::name)
      .def_readonly("total_samples", &th::ThermoColumnStats::total_samples)
      .def_readonly("equilibration_index", &th::ThermoColumnStats::equilibration_index)
      .def_readonly("production_samples", &th::ThermoColumnStats::production_samples)
      .def_readonly("mean", &th::ThermoColumnStats::mean)
      .def_readonly("std_dev", &th::ThermoColumnStats::std_dev)
      .def_readonly("sem_naive", &th::ThermoColumnStats::sem_naive)
      .def_readonly("sem_blocked", &th::ThermoColumnStats::sem_blocked)
      .def_readonly("statistical_inefficiency", &th::ThermoColumnStats::statistical_inefficiency)
      .def_readonly("min_value", &th::ThermoColumnStats::min_value)
      .def_readonly("max_value", &th::ThermoColumnStats::max_value)
      .def_readonly("block_sizes", &th::ThermoColumnStats::block_sizes)
      .def_readonly("block_errors", &th::ThermoColumnStats::block_errors);

  py::class_<th::ThermoAnalyzer>(mod, "ThermoAnalyzer")
      .def_static(
          "detect_equilibration",
          [](const std::vector<double> &series, double max_discard_fraction) {
            const py::gil_scoped_release release;
            return th::ThermoAnalyzer::detectEquilibration(series, max_discard_fraction);
          },
          py::arg("series"), py::arg("max_discard_fraction") = 0.75)
      .def_static(
          "analyze_column",
          [](const std::vector<double> &series, const std::string &name, bool auto_equilibrate) {
            std::expected<th::ThermoColumnStats, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::ThermoAnalyzer::analyzeColumn(series, name, auto_equilibrate);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("series"), py::arg("name") = "", py::arg("auto_equilibrate") = false)
      .def_static(
          "analyze_series",
          [](const correlation::results::ThermoSeries &thermo, bool auto_equilibrate) {
            std::expected<std::vector<th::ThermoColumnStats>, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::ThermoAnalyzer::analyzeSeries(thermo, auto_equilibrate);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("thermo"), py::arg("auto_equilibrate") = true);

  py::class_<th::GreenKuboResult>(mod, "GreenKuboResult")
      .def_readonly("lags", &th::GreenKuboResult::lags)
      .def_readonly("acf", &th::GreenKuboResult::acf)
      .def_readonly("cumulative_integral", &th::GreenKuboResult::cumulative_integral)
      .def_readonly("plateau_value", &th::GreenKuboResult::plateau_value);

  py::class_<th::IonicConductivityResult>(mod, "IonicConductivityResult")
      .def_readonly("nernst_einstein_s_m", &th::IonicConductivityResult::nernst_einstein_s_m)
      .def_readonly("collective_einstein_s_m",
                    &th::IonicConductivityResult::collective_einstein_s_m)
      .def_readonly("haven_ratio", &th::IonicConductivityResult::haven_ratio)
      .def_readonly("tracer_diffusivity_m2_s",
                    &th::IonicConductivityResult::tracer_diffusivity_m2_s);

  py::class_<th::TransportCalculator>(mod, "TransportCalculator")
      .def_static(
          "green_kubo",
          [](const std::vector<double> &flux, double step_dt, double prefactor, size_t max_lag) {
            std::expected<th::GreenKuboResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::TransportCalculator::greenKubo(flux, step_dt, prefactor, max_lag);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("flux"), py::arg("step_dt"), py::arg("prefactor") = 1.0, py::arg("max_lag") = 0)
      .def_static(
          "green_kubo_multi_component",
          [](const std::vector<std::vector<double>> &components, double step_dt, double prefactor,
             size_t max_lag) {
            std::expected<th::GreenKuboResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::TransportCalculator::greenKuboMultiComponent(components, step_dt, prefactor,
                                                                     max_lag);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("components"), py::arg("step_dt"), py::arg("prefactor") = 1.0,
          py::arg("max_lag") = 0)
      .def_static(
          "ionic_conductivity",
          [](double volume_a3, double temperature_k, const std::vector<double> &times_ps,
             const std::vector<double> &tracer_msd_a2,
             const std::vector<double> &collective_charge_msd_e2a2, double sum_q2_e2) {
            return unwrapOrThrow(th::TransportCalculator::ionicConductivity(
                volume_a3, temperature_k, times_ps, tracer_msd_a2, collective_charge_msd_e2a2,
                sum_q2_e2));
          },
          py::arg("volume_a3"), py::arg("temperature_k"), py::arg("times_ps"),
          py::arg("tracer_msd_a2"), py::arg("collective_charge_msd_e2a2"), py::arg("sum_q2_e2"));

  py::class_<th::SpatialBinProfile>(mod, "SpatialBinProfile")
      .def_readonly("axis", &th::SpatialBinProfile::axis)
      .def_readonly("num_bins", &th::SpatialBinProfile::num_bins)
      .def_readonly("axis_length_a", &th::SpatialBinProfile::axis_length_a)
      .def_readonly("bin_volume_a3", &th::SpatialBinProfile::bin_volume_a3)
      .def_readonly("bin_centers_a", &th::SpatialBinProfile::bin_centers_a)
      .def_readonly("counts", &th::SpatialBinProfile::counts)
      .def_readonly("number_density_a3", &th::SpatialBinProfile::number_density_a3)
      .def_readonly("mass_density_g_cm3", &th::SpatialBinProfile::mass_density_g_cm3)
      .def_readonly("property_mean", &th::SpatialBinProfile::property_mean);

  py::class_<th::SpatialBinner>(mod, "SpatialBinner")
      .def_static(
          "bin_1d",
          [](const correlation::core::Cell &cell, size_t axis, size_t num_bins,
             const std::vector<double> &per_atom_property) {
            std::expected<th::SpatialBinProfile, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::SpatialBinner::bin1D(cell, axis, num_bins, per_atom_property);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("cell"), py::arg("axis") = 2, py::arg("num_bins") = 20,
          py::arg("per_atom_property") = std::vector<double>{});

  py::class_<th::StressStrainSample>(mod, "StressStrainSample")
      .def(py::init<>())
      .def_readwrite("strain_voigt", &th::StressStrainSample::strain_voigt)
      .def_readwrite("stress_voigt_gpa", &th::StressStrainSample::stress_voigt_gpa);

  py::class_<th::ElasticConstantsResult>(mod, "ElasticConstantsResult")
      .def_readonly("stiffness_gpa", &th::ElasticConstantsResult::stiffness_gpa)
      .def_readonly("compliance_inv_gpa", &th::ElasticConstantsResult::compliance_inv_gpa)
      .def_readonly("bulk_voigt_gpa", &th::ElasticConstantsResult::bulk_voigt_gpa)
      .def_readonly("bulk_reuss_gpa", &th::ElasticConstantsResult::bulk_reuss_gpa)
      .def_readonly("bulk_hill_gpa", &th::ElasticConstantsResult::bulk_hill_gpa)
      .def_readonly("shear_voigt_gpa", &th::ElasticConstantsResult::shear_voigt_gpa)
      .def_readonly("shear_reuss_gpa", &th::ElasticConstantsResult::shear_reuss_gpa)
      .def_readonly("shear_hill_gpa", &th::ElasticConstantsResult::shear_hill_gpa)
      .def_readonly("young_hill_gpa", &th::ElasticConstantsResult::young_hill_gpa)
      .def_readonly("poisson_ratio", &th::ElasticConstantsResult::poisson_ratio)
      .def_readonly("born_stable", &th::ElasticConstantsResult::born_stable);

  py::class_<th::ElasticConstantsCalculator>(mod, "ElasticConstantsCalculator")
      .def_static(
          "fit_from_stress_strain",
          [](const std::vector<th::StressStrainSample> &samples) {
            return unwrapOrThrow(th::ElasticConstantsCalculator::fitFromStressStrain(samples));
          },
          py::arg("samples"))
      .def_static(
          "analyze_stiffness",
          [](const std::array<std::array<double, 6>, 6> &stiffness_gpa) {
            return unwrapOrThrow(th::ElasticConstantsCalculator::analyzeStiffness(stiffness_gpa));
          },
          py::arg("stiffness_gpa"));

  py::enum_<th::EosModel>(mod, "EosModel")
      .value("BirchMurnaghan3", th::EosModel::BirchMurnaghan3)
      .value("Vinet", th::EosModel::Vinet)
      .value("Murnaghan", th::EosModel::Murnaghan);

  py::class_<th::VolumeEnergyPoint>(mod, "VolumeEnergyPoint")
      .def(py::init<>())
      .def(py::init([](double volume_a3, double energy_ev) {
             return th::VolumeEnergyPoint{.volume_a3 = volume_a3, .energy_ev = energy_ev};
           }),
           py::arg("volume_a3"), py::arg("energy_ev"))
      .def_readwrite("volume_a3", &th::VolumeEnergyPoint::volume_a3)
      .def_readwrite("energy_ev", &th::VolumeEnergyPoint::energy_ev);

  py::class_<th::EosFitResult>(mod, "EosFitResult")
      .def_readonly("model", &th::EosFitResult::model)
      .def_readonly("e0_ev", &th::EosFitResult::e0_ev)
      .def_readonly("v0_a3", &th::EosFitResult::v0_a3)
      .def_readonly("b0_gpa", &th::EosFitResult::b0_gpa)
      .def_readonly("b0_prime", &th::EosFitResult::b0_prime)
      .def_readonly("e0_stderr_ev", &th::EosFitResult::e0_stderr_ev)
      .def_readonly("v0_stderr_a3", &th::EosFitResult::v0_stderr_a3)
      .def_readonly("b0_stderr_gpa", &th::EosFitResult::b0_stderr_gpa)
      .def_readonly("b0p_stderr", &th::EosFitResult::b0p_stderr)
      .def_readonly("residual_rms_ev", &th::EosFitResult::residual_rms_ev)
      .def_readonly("ill_conditioned", &th::EosFitResult::ill_conditioned)
      .def_readonly("iterations", &th::EosFitResult::iterations)
      .def("evaluate", &th::EosFitResult::evaluate, py::arg("volume_a3"));

  py::class_<th::EquationOfStateFitter>(mod, "EquationOfStateFitter")
      .def_static(
          "fit",
          [](const std::vector<th::VolumeEnergyPoint> &points, th::EosModel model) {
            std::expected<th::EosFitResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::EquationOfStateFitter::fit(points, model);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("points"), py::arg("model") = th::EosModel::BirchMurnaghan3)
      .def_static("evaluate_model", &th::EquationOfStateFitter::evaluateModel, py::arg("model"),
                  py::arg("volume_a3"), py::arg("e0_ev"), py::arg("v0_a3"), py::arg("b0_gpa"),
                  py::arg("b0_prime"));

  py::class_<th::EosWorkflowResult>(mod, "EosWorkflowResult")
      .def_readonly("points", &th::EosWorkflowResult::points)
      .def_readonly("source_directories", &th::EosWorkflowResult::source_directories)
      .def_readonly("fit", &th::EosWorkflowResult::fit);

  py::class_<th::EosWorkflow>(mod, "EosWorkflow")
      .def_static(
          "fit_directory",
          [](const std::string &root_dir, th::EosModel model, const std::string &seed) {
            std::expected<th::EosWorkflowResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::EosWorkflow::fitDirectory(root_dir, model, seed);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("root_dir"), py::arg("model") = th::EosModel::BirchMurnaghan3,
          py::arg("seed") = "");

  py::class_<th::PhaseEntry>(mod, "PhaseEntry")
      .def(py::init<>())
      .def(py::init([](std::string name, std::map<std::string, double> composition,
                       double total_energy_ev) {
             return th::PhaseEntry{.name = std::move(name),
                                   .composition = std::move(composition),
                                   .total_energy_ev = total_energy_ev};
           }),
           py::arg("name"), py::arg("composition"), py::arg("total_energy_ev"))
      .def_readwrite("name", &th::PhaseEntry::name)
      .def_readwrite("composition", &th::PhaseEntry::composition)
      .def_readwrite("total_energy_ev", &th::PhaseEntry::total_energy_ev);

  py::class_<th::HullPhaseResult>(mod, "HullPhaseResult")
      .def_readonly("name", &th::HullPhaseResult::name)
      .def_readonly("composition", &th::HullPhaseResult::composition)
      .def_readonly("energy_per_atom_ev", &th::HullPhaseResult::energy_per_atom_ev)
      .def_readonly("formation_energy_ev_per_atom",
                    &th::HullPhaseResult::formation_energy_ev_per_atom)
      .def_readonly("energy_above_hull_ev_per_atom",
                    &th::HullPhaseResult::energy_above_hull_ev_per_atom)
      .def_readonly("is_stable", &th::HullPhaseResult::is_stable)
      .def_readonly("decomposition", &th::HullPhaseResult::decomposition);

  py::class_<th::ConvexHullResult>(mod, "ConvexHullResult")
      .def_readonly("elements", &th::ConvexHullResult::elements)
      .def_readonly("reference_energies_ev_per_atom",
                    &th::ConvexHullResult::reference_energies_ev_per_atom)
      .def_readonly("entries", &th::ConvexHullResult::entries)
      .def_readonly("stable_indices", &th::ConvexHullResult::stable_indices);

  py::class_<th::ConvexHullAnalyzer>(mod, "ConvexHullAnalyzer")
      .def_static(
          "analyze",
          [](const std::vector<th::PhaseEntry> &entries, double stability_tol_ev) {
            std::expected<th::ConvexHullResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = th::ConvexHullAnalyzer::analyze(entries, stability_tol_ev);
            }
            return unwrapOrThrow(std::move(res));
          },
          py::arg("entries"), py::arg("stability_tol_ev") = 1e-6);
}
