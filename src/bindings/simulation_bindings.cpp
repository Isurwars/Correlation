/**
 * @file simulation_bindings.cpp
 * @brief Pybind11 bindings for GeometryOptimizer, MDDriver, and NEBDriver.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "simulation_bindings.hpp"

#include "simulation/ActiveLearningSelector.hpp"
#include "simulation/GeometryOptimizer.hpp"
#include "simulation/MDDriver.hpp"
#include "simulation/NEBDriver.hpp"

#include <pybind11/stl.h>

#include <stdexcept>
#include <string>

namespace py = pybind11;

namespace {

using namespace correlation::simulation;

void bindGeometryOptimizer(const py::module_ &mod) {
  py::enum_<OptimizerMethod>(mod, "OptimizerMethod")
      .value("FIRE", OptimizerMethod::FIRE)
      .value("LBFGS", OptimizerMethod::LBFGS);

  py::class_<GeometryOptimizationOptions>(mod, "GeometryOptimizationOptions")
      .def(py::init<>())
      .def_readwrite("method", &GeometryOptimizationOptions::method)
      .def_readwrite("max_steps", &GeometryOptimizationOptions::max_steps)
      .def_readwrite("fmax_ev_a", &GeometryOptimizationOptions::fmax_ev_a)
      .def_readwrite("max_step_a", &GeometryOptimizationOptions::max_step_a)
      .def_readwrite("dt_fs", &GeometryOptimizationOptions::dt_fs)
      .def_readwrite("dt_max_fs", &GeometryOptimizationOptions::dt_max_fs)
      .def_readwrite("lbfgs_memory", &GeometryOptimizationOptions::lbfgs_memory)
      .def_readwrite("relax_cell", &GeometryOptimizationOptions::relax_cell)
      .def_readwrite("target_pressure_gpa", &GeometryOptimizationOptions::target_pressure_gpa)
      .def_readwrite("cell_step_scale", &GeometryOptimizationOptions::cell_step_scale)
      .def_readwrite("trajectory_stride", &GeometryOptimizationOptions::trajectory_stride);

  py::class_<GeometryOptimizationResult>(mod, "GeometryOptimizationResult")
      .def_readonly("final_cell", &GeometryOptimizationResult::final_cell)
      .def_readonly("trajectory", &GeometryOptimizationResult::trajectory)
      .def_readonly("log", &GeometryOptimizationResult::log)
      .def_readonly("converged", &GeometryOptimizationResult::converged)
      .def_readonly("steps_taken", &GeometryOptimizationResult::steps_taken)
      .def_readonly("final_energy_ev", &GeometryOptimizationResult::final_energy_ev)
      .def_readonly("final_fmax_ev_a", &GeometryOptimizationResult::final_fmax_ev_a);

  py::class_<GeometryOptimizer>(mod, "GeometryOptimizer")
      .def_static(
          "optimize",
          [](const correlation::core::Cell &initial_cell,
             const correlation::mlip::MLIPInterface &model,
             const GeometryOptimizationOptions &options) {
            std::expected<GeometryOptimizationResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = GeometryOptimizer::optimize(initial_cell, model, options);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("initial_cell"), py::arg("model"),
          py::arg("options") = GeometryOptimizationOptions{});
}

void bindMDDriver(const py::module_ &mod) {
  py::enum_<MDEnsemble>(mod, "MDEnsemble")
      .value("NVE", MDEnsemble::NVE)
      .value("NVTLangevin", MDEnsemble::NVTLangevin)
      .value("NVTNoseHoover", MDEnsemble::NVTNoseHoover)
      .value("NPTBerendsen", MDEnsemble::NPTBerendsen)
      .value("NPTMTK", MDEnsemble::NPTMTK);

  py::class_<MDOptions>(mod, "MDOptions")
      .def(py::init<>())
      .def_readwrite("ensemble", &MDOptions::ensemble)
      .def_readwrite("num_steps", &MDOptions::num_steps)
      .def_readwrite("timestep_fs", &MDOptions::timestep_fs)
      .def_readwrite("temperature_k", &MDOptions::temperature_k)
      .def_readwrite("pressure_gpa", &MDOptions::pressure_gpa)
      .def_readwrite("friction_inv_fs", &MDOptions::friction_inv_fs)
      .def_readwrite("thermostat_tau_fs", &MDOptions::thermostat_tau_fs)
      .def_readwrite("barostat_tau_fs", &MDOptions::barostat_tau_fs)
      .def_readwrite("compressibility_inv_gpa", &MDOptions::compressibility_inv_gpa)
      .def_readwrite("initialize_velocities", &MDOptions::initialize_velocities)
      .def_readwrite("random_seed", &MDOptions::random_seed)
      .def_readwrite("trajectory_stride", &MDOptions::trajectory_stride);

  py::class_<MDResult>(mod, "MDResult")
      .def_readonly("final_cell", &MDResult::final_cell)
      .def_readonly("trajectory", &MDResult::trajectory)
      .def_readonly("thermo", &MDResult::thermo)
      .def_readonly("mean_temperature_k", &MDResult::mean_temperature_k)
      .def_readonly("mean_total_energy_ev", &MDResult::mean_total_energy_ev)
      .def_readonly("energy_drift_ev", &MDResult::energy_drift_ev);

  py::class_<MDDriver>(mod, "MDDriver")
      .def_static(
          "run",
          [](const correlation::core::Cell &initial_cell,
             const correlation::mlip::MLIPInterface &model, const MDOptions &options) {
            std::expected<MDResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = MDDriver::run(initial_cell, model, options);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("initial_cell"), py::arg("model"), py::arg("options") = MDOptions{});
}

void bindNEBDriver(const py::module_ &mod) {
  py::class_<NEBOptions>(mod, "NEBOptions")
      .def(py::init<>())
      .def_readwrite("num_images", &NEBOptions::num_images)
      .def_readwrite("spring_constant", &NEBOptions::spring_constant)
      .def_readwrite("climbing_image", &NEBOptions::climbing_image)
      .def_readwrite("max_steps", &NEBOptions::max_steps)
      .def_readwrite("fmax_ev_a", &NEBOptions::fmax_ev_a)
      .def_readwrite("max_step_a", &NEBOptions::max_step_a)
      .def_readwrite("dt_fs", &NEBOptions::dt_fs);

  py::class_<NEBResult>(mod, "NEBResult")
      .def_readonly("images", &NEBResult::images)
      .def_readonly("reaction_coord_a", &NEBResult::reaction_coord_a)
      .def_readonly("energies_ev", &NEBResult::energies_ev)
      .def_readonly("saddle_index", &NEBResult::saddle_index)
      .def_readonly("forward_barrier_ev", &NEBResult::forward_barrier_ev)
      .def_readonly("reverse_barrier_ev", &NEBResult::reverse_barrier_ev)
      .def_readonly("converged", &NEBResult::converged)
      .def_readonly("steps_taken", &NEBResult::steps_taken)
      .def_readonly("final_fmax_ev_a", &NEBResult::final_fmax_ev_a);

  py::class_<NEBDriver>(mod, "NEBDriver")
      .def_static(
          "run",
          [](const correlation::core::Cell &initial_cell, const correlation::core::Cell &final_cell,
             const correlation::mlip::MLIPInterface &model, const NEBOptions &options) {
            std::expected<NEBResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = NEBDriver::run(initial_cell, final_cell, model, options);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("initial_cell"), py::arg("final_cell"), py::arg("model"),
          py::arg("options") = NEBOptions{});
}

void bindActiveLearning(const py::module_ &mod) {
  py::enum_<SelectionStrategy>(mod, "SelectionStrategy")
      .value("CommitteeUncertainty", SelectionStrategy::CommitteeUncertainty)
      .value("StructuralDiversityFPS", SelectionStrategy::StructuralDiversityFPS);

  py::enum_<ActiveLearningDeckCode>(mod, "ActiveLearningDeckCode")
      .value("VASP", ActiveLearningDeckCode::VASP)
      .value("CASTEP", ActiveLearningDeckCode::CASTEP);

  py::class_<ActiveLearningOptions>(mod, "ActiveLearningOptions")
      .def(py::init<>())
      .def_readwrite("strategy", &ActiveLearningOptions::strategy)
      .def_readwrite("num_select", &ActiveLearningOptions::num_select)
      .def_readwrite("min_score_threshold", &ActiveLearningOptions::min_score_threshold)
      .def_readwrite("descriptor_r_max", &ActiveLearningOptions::descriptor_r_max)
      .def_readwrite("descriptor_bins", &ActiveLearningOptions::descriptor_bins)
      .def_readwrite("deck_code", &ActiveLearningOptions::deck_code)
      .def_readwrite("vasp_spec", &ActiveLearningOptions::vasp_spec)
      .def_readwrite("castep_spec", &ActiveLearningOptions::castep_spec);

  py::class_<SelectedFrame>(mod, "SelectedFrame")
      .def(py::init<>())
      .def_readwrite("frame_index", &SelectedFrame::frame_index)
      .def_readwrite("score", &SelectedFrame::score)
      .def_readwrite("energy_variance", &SelectedFrame::energy_variance)
      .def_readwrite("max_force_variance", &SelectedFrame::max_force_variance);

  py::class_<ActiveLearningResult>(mod, "ActiveLearningResult")
      .def_readonly("selected", &ActiveLearningResult::selected)
      .def_readonly("all_scores", &ActiveLearningResult::all_scores)
      .def_readonly("selected_trajectory", &ActiveLearningResult::selected_trajectory);

  py::class_<ActiveLearningSelector>(mod, "ActiveLearningSelector")
      .def_static(
          "select",
          [](const correlation::core::Trajectory &trajectory,
             const correlation::mlip::MLIPInterface *model, const ActiveLearningOptions &options) {
            std::expected<ActiveLearningResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = ActiveLearningSelector::select(trajectory, model, options);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("trajectory"), py::arg("model") = nullptr,
          py::arg("options") = ActiveLearningOptions{})
      .def_static(
          "export_decks",
          [](const correlation::core::Trajectory &trajectory,
             const std::vector<SelectedFrame> &selected, const std::string &output_dir,
             const ActiveLearningOptions &options) {
            std::expected<std::vector<std::string>, std::string> res;
            {
              const py::gil_scoped_release release;
              res = ActiveLearningSelector::exportDecks(trajectory, selected, output_dir, options);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("trajectory"), py::arg("selected"), py::arg("output_dir"),
          py::arg("options") = ActiveLearningOptions{});
}

} // namespace

void init_simulation(const pybind11::module_ &mod) {
  bindGeometryOptimizer(mod);
  bindMDDriver(mod);
  bindNEBDriver(mod);
  bindActiveLearning(mod);
}
