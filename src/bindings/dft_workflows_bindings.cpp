/**
 * @file dft_workflows_bindings.cpp
 * @brief Implementation of pybind11 bindings for 4-code DFT pre/post-processing and workflows.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "dft_workflows_bindings.hpp"

#include "analysis/thermo/NebProfileAnalyzer.hpp"
#include "analysis/thermo/ThermochemistryCalculator.hpp"
#include "builders/AdvancedBuilders.hpp"
#include "decks/DftDeckDispatcher.hpp"
#include "decks/DftTaskSpec.hpp"
#include "workflows/WorkflowDag.hpp"
#include "workflows/WorkflowGenerator.hpp"
#include "workspace/WorkspaceManager.hpp"

#include <pybind11/stl.h>
#include <stdexcept>
#include <string>
#include <vector>

namespace py = pybind11;

namespace {

template <typename ExpectedT> auto unwrapOrThrow(ExpectedT res) {
  if (!res) {
    throw std::runtime_error(res.error());
  }
  return std::move(*res);
}

void bindDftSpecEnumsAndTypes(py::module_ &mod) {
  py::enum_<correlation::decks::DftCode>(mod, "DftCode")
      .value("CASTEP", correlation::decks::DftCode::CASTEP)
      .value("VASP", correlation::decks::DftCode::VASP)
      .value("QuantumEspresso", correlation::decks::DftCode::QuantumEspresso)
      .value("DMol3", correlation::decks::DftCode::DMol3);

  py::enum_<correlation::decks::DftTaskType>(mod, "DftTaskType")
      .value("SinglePoint", correlation::decks::DftTaskType::SinglePoint)
      .value("Relax", correlation::decks::DftTaskType::Relax)
      .value("CellRelax", correlation::decks::DftTaskType::CellRelax)
      .value("BandStructure", correlation::decks::DftTaskType::BandStructure)
      .value("Dos", correlation::decks::DftTaskType::Dos)
      .value("Phonon", correlation::decks::DftTaskType::Phonon)
      .value("AIMD", correlation::decks::DftTaskType::AIMD)
      .value("Elastic", correlation::decks::DftTaskType::Elastic)
      .value("TransitionState", correlation::decks::DftTaskType::TransitionState);

  py::enum_<correlation::decks::XcFunctional>(mod, "XcFunctional")
      .value("LDA", correlation::decks::XcFunctional::LDA)
      .value("PBE", correlation::decks::XcFunctional::PBE)
      .value("PBEsol", correlation::decks::XcFunctional::PBEsol)
      .value("RPBE", correlation::decks::XcFunctional::RPBE)
      .value("BLYP", correlation::decks::XcFunctional::BLYP)
      .value("SCAN", correlation::decks::XcFunctional::SCAN)
      .value("R2SCAN", correlation::decks::XcFunctional::R2SCAN)
      .value("HSE06", correlation::decks::XcFunctional::HSE06)
      .value("PBE0", correlation::decks::XcFunctional::PBE0)
      .value("B3LYP", correlation::decks::XcFunctional::B3LYP);

  py::enum_<correlation::decks::DispersionCorrection>(mod, "DispersionCorrection")
      .value("None_", correlation::decks::DispersionCorrection::None)
      .value("D2", correlation::decks::DispersionCorrection::D2)
      .value("D3Zero", correlation::decks::DispersionCorrection::D3Zero)
      .value("D3BJ", correlation::decks::DispersionCorrection::D3BJ)
      .value("D4", correlation::decks::DispersionCorrection::D4)
      .value("TS", correlation::decks::DispersionCorrection::TS)
      .value("MBD", correlation::decks::DispersionCorrection::MBD);

  py::enum_<correlation::decks::SpinMode>(mod, "SpinMode")
      .value("NonPolarized", correlation::decks::SpinMode::NonPolarized)
      .value("Collinear", correlation::decks::SpinMode::Collinear)
      .value("NonCollinear", correlation::decks::SpinMode::NonCollinear)
      .value("SpinOrbit", correlation::decks::SpinMode::SpinOrbit);

  py::class_<correlation::decks::HubbardUSpec>(mod, "HubbardUSpec")
      .def(py::init<>())
      .def_readwrite("species", &correlation::decks::HubbardUSpec::species)
      .def_readwrite("angular_momentum_l", &correlation::decks::HubbardUSpec::angular_momentum_l)
      .def_readwrite("u_ev", &correlation::decks::HubbardUSpec::u_ev)
      .def_readwrite("j_ev", &correlation::decks::HubbardUSpec::j_ev);

  py::class_<correlation::decks::DftTaskSpec>(mod, "DftTaskSpec")
      .def(py::init<>())
      .def_readwrite("code", &correlation::decks::DftTaskSpec::code)
      .def_readwrite("task", &correlation::decks::DftTaskSpec::task)
      .def_readwrite("seed_name", &correlation::decks::DftTaskSpec::seed_name)
      .def_readwrite("xc", &correlation::decks::DftTaskSpec::xc)
      .def_readwrite("dispersion", &correlation::decks::DftTaskSpec::dispersion)
      .def_readwrite("spin", &correlation::decks::DftTaskSpec::spin)
      .def_readwrite("hubbard_u", &correlation::decks::DftTaskSpec::hubbard_u)
      .def_readwrite("cutoff_energy_ev", &correlation::decks::DftTaskSpec::cutoff_energy_ev)
      .def_readwrite("kpoint_spacing_inv_a", &correlation::decks::DftTaskSpec::kpoint_spacing_inv_a)
      .def_readwrite("gamma_only", &correlation::decks::DftTaskSpec::gamma_only);

  mod.def(
      "generate_dft_deck",
      [](const correlation::core::Cell &cell, const correlation::decks::DftTaskSpec &spec) {
        return unwrapOrThrow(correlation::decks::DftDeckDispatcher::generate(cell, spec)).files;
      },
      py::arg("cell"), py::arg("spec"), py::call_guard<py::gil_scoped_release>(),
      "Generates a 4-code DFT input deck (CASTEP/VASP/QE/DMol3) as a dict of filename -> text.");
}

void bindWorkspaceAndWorkflows(py::module_ &mod) {
  py::class_<correlation::workspace::WorkspaceManifest>(mod, "WorkspaceManifest")
      .def(py::init<>())
      .def_readwrite("project_name", &correlation::workspace::WorkspaceManifest::project_name)
      .def_readwrite("default_code", &correlation::workspace::WorkspaceManifest::default_code)
      .def_readwrite("pp_paths", &correlation::workspace::WorkspaceManifest::pp_paths)
      .def_readwrite("workflows", &correlation::workspace::WorkspaceManifest::workflows)
      .def_readwrite("pipelines", &correlation::workspace::WorkspaceManifest::pipelines);

  mod.def(
      "create_workspace",
      [](const std::string &root_dir, const std::string &name) {
        return unwrapOrThrow(correlation::workspace::WorkspaceManager::create(root_dir, name));
      },
      py::arg("root_dir"), py::arg("project_name"), py::call_guard<py::gil_scoped_release>());

  mod.def(
      "open_workspace",
      [](const std::string &root_dir) {
        return unwrapOrThrow(correlation::workspace::WorkspaceManager::open(root_dir));
      },
      py::arg("root_dir"), py::call_guard<py::gil_scoped_release>());

  py::class_<correlation::workflows::WorkflowDag>(mod, "WorkflowDag")
      .def(py::init<>())
      .def_readwrite("name", &correlation::workflows::WorkflowDag::name)
      .def("topological_order",
           [](const correlation::workflows::WorkflowDag &dag) {
             return unwrapOrThrow(dag.topologicalOrder());
           })
      .def("to_json", &correlation::workflows::WorkflowDag::toJson)
      .def_static("from_json",
                  [](const std::string &json_text) {
                    return unwrapOrThrow(correlation::workflows::WorkflowDag::fromJson(json_text));
                  })
      .def_static("make_relax_bands_dos_template",
                  &correlation::workflows::WorkflowDag::makeRelaxBandsDosTemplate);

  py::class_<correlation::workflows::StageSummary>(mod, "WorkflowStageSummary")
      .def_readonly("node_id", &correlation::workflows::StageSummary::node_id)
      .def_readonly("stage_dir", &correlation::workflows::StageSummary::stage_dir)
      .def_readonly("completed", &correlation::workflows::StageSummary::completed)
      .def_readonly("converged", &correlation::workflows::StageSummary::converged)
      .def_readonly("total_energy_ev", &correlation::workflows::StageSummary::total_energy_ev);

  mod.def(
      "generate_workflow",
      [](const correlation::core::Cell &cell, const correlation::workflows::WorkflowDag &dag,
         const std::string &root_dir) {
        return unwrapOrThrow(correlation::workflows::WorkflowGenerator::generateToDirectory(
                                 cell, dag, root_dir))
            .stage_dirs;
      },
      py::arg("cell"), py::arg("dag"), py::arg("root_dir"),
      py::call_guard<py::gil_scoped_release>());

  mod.def(
      "aggregate_workflow",
      [](const std::string &root_dir) {
        return unwrapOrThrow(
            correlation::workflows::WorkflowGenerator::aggregateDirectory(root_dir));
      },
      py::arg("root_dir"), py::call_guard<py::gil_scoped_release>());
}

void bindAdvancedBuildersAndThermo(py::module_ &mod) {
  mod.def(
      "interpolate_neb_path",
      [](const correlation::core::Cell &reactant, const correlation::core::Cell &product,
         int num_intermediate) {
        return unwrapOrThrow(correlation::builders::NebPathBuilder::interpolate(reactant, product,
                                                                                num_intermediate));
      },
      py::arg("reactant"), py::arg("product"), py::arg("num_intermediate") = 5,
      py::call_guard<py::gil_scoped_release>());

  py::class_<correlation::analysis::thermo::ThermochemistryResult>(mod, "ThermochemistryResult")
      .def_readonly("zpe_ev", &correlation::analysis::thermo::ThermochemistryResult::zpe_ev)
      .def_readonly("enthalpy_ev",
                    &correlation::analysis::thermo::ThermochemistryResult::enthalpy_ev)
      .def_readonly("gibbs_free_energy_ev",
                    &correlation::analysis::thermo::ThermochemistryResult::gibbs_free_energy_ev)
      .def_readonly("entropy_ev_per_k",
                    &correlation::analysis::thermo::ThermochemistryResult::entropy_ev_per_k);

  mod.def(
      "compute_thermochemistry",
      [](double electronic_energy_ev, const std::vector<double> &freqs_cm1, double temperature_k) {
        correlation::analysis::thermo::ThermochemistryOptions opts{};
        opts.temperature_k = temperature_k;
        return unwrapOrThrow(correlation::analysis::thermo::ThermochemistryCalculator::compute(
            electronic_energy_ev, freqs_cm1, opts));
      },
      py::arg("electronic_energy_ev"), py::arg("freqs_cm1"), py::arg("temperature_k") = 298.15,
      py::call_guard<py::gil_scoped_release>());

  py::class_<correlation::analysis::thermo::NebProfileResult>(mod, "NebProfileResult")
      .def_readonly("forward_barrier_ev",
                    &correlation::analysis::thermo::NebProfileResult::forward_barrier_ev)
      .def_readonly("reverse_barrier_ev",
                    &correlation::analysis::thermo::NebProfileResult::reverse_barrier_ev)
      .def_readonly("reaction_energy_ev",
                    &correlation::analysis::thermo::NebProfileResult::reaction_energy_ev)
      .def_readonly("ts_energy_ev", &correlation::analysis::thermo::NebProfileResult::ts_energy_ev);

  mod.def(
      "analyze_neb_profile",
      [](const std::vector<double> &energies_ev, int samples_per_segment) {
        return unwrapOrThrow(correlation::analysis::thermo::NebProfileAnalyzer::analyze(
            energies_ev, samples_per_segment));
      },
      py::arg("energies_ev"), py::arg("samples_per_segment") = 20,
      py::call_guard<py::gil_scoped_release>());
}

} // namespace

void init_dft_workflows(py::module_ &mod) {
  bindDftSpecEnumsAndTypes(mod);
  bindWorkspaceAndWorkflows(mod);
  bindAdvancedBuildersAndThermo(mod);
}
