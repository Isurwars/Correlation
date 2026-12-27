/**
 * @file thermo_bindings.cpp
 * @brief pybind11 bindings for ThermoAnalyzer, TransportCalculator, SpatialBinner,
 *        and ElasticConstantsCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "thermo_bindings.hpp"
#include "analysis/thermo/ElasticConstantsCalculator.hpp"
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
            return th::ThermoAnalyzer::detectEquilibration(series, max_discard_fraction);
          },
          py::arg("series"), py::arg("max_discard_fraction") = 0.75)
      .def_static(
          "analyze_column",
          [](const std::vector<double> &series, const std::string &name, bool auto_equilibrate) {
            return unwrapOrThrow(
                th::ThermoAnalyzer::analyzeColumn(series, name, auto_equilibrate));
          },
          py::arg("series"), py::arg("name") = "", py::arg("auto_equilibrate") = false)
      .def_static(
          "analyze_series",
          [](const correlation::results::ThermoSeries &thermo, bool auto_equilibrate) {
            return unwrapOrThrow(th::ThermoAnalyzer::analyzeSeries(thermo, auto_equilibrate));
          },
          py::arg("thermo"), py::arg("auto_equilibrate") = true);

  py::class_<th::GreenKuboResult>(mod, "GreenKuboResult")
      .def_readonly("lags", &th::GreenKuboResult::lags)
      .def_readonly("acf", &th::GreenKuboResult::acf)
      .def_readonly("cumulative_integral", &th::GreenKuboResult::cumulative_integral)
      .def_readonly("plateau_value", &th::GreenKuboResult::plateau_value);

  py::class_<th::IonicConductivityResult>(mod, "IonicConductivityResult")
      .def_readonly("nernst_einstein_s_m", &th::IonicConductivityResult::nernst_einstein_s_m)
      .def_readonly("collective_einstein_s_m", &th::IonicConductivityResult::collective_einstein_s_m)
      .def_readonly("haven_ratio", &th::IonicConductivityResult::haven_ratio)
      .def_readonly("tracer_diffusivity_m2_s", &th::IonicConductivityResult::tracer_diffusivity_m2_s);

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
            return unwrapOrThrow(th::SpatialBinner::bin1D(cell, axis, num_bins, per_atom_property));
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
}
