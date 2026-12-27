/**
 * @file builders_decks_bindings.cpp
 * @brief Pybind11 bindings for SupercellBuilder, SlabBuilder, DefectBuilder, AmorphousBuilder,
 *        StrainSeriesBuilder, CastepDeckGenerator, LammpsDeckGenerator, and WorkflowDeckGenerator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders_decks_bindings.hpp"

#include "builders/StructureBuilders.hpp"
#include "decks/InputDeckGenerators.hpp"

#include <pybind11/stl.h>

#include <stdexcept>
#include <string>

namespace py = pybind11;

namespace {

using namespace correlation::builders;
using namespace correlation::decks;

void bindStructureBuilders(const py::module_ &mod) {
  py::class_<SupercellBuilder>(mod, "SupercellBuilder")
      .def_static(
          "build",
          [](const correlation::core::Cell &cell,
             const std::array<std::array<int, 3>, 3> &matrix) {
            const py::gil_scoped_release release;
            auto res = SupercellBuilder::build(cell, matrix);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("matrix"));

  py::class_<SlabSpec>(mod, "SlabSpec")
      .def(py::init<>())
      .def_readwrite("miller", &SlabSpec::miller)
      .def_readwrite("layers", &SlabSpec::layers)
      .def_readwrite("vacuum_a", &SlabSpec::vacuum_a)
      .def_readwrite("center_slab", &SlabSpec::center_slab);

  py::class_<SlabBuilder>(mod, "SlabBuilder")
      .def_static(
          "build",
          [](const correlation::core::Cell &bulk_cell, const SlabSpec &spec) {
            const py::gil_scoped_release release;
            auto res = SlabBuilder::build(bulk_cell, spec);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("bulk_cell"), py::arg("spec") = SlabSpec{});

  py::class_<DefectBuilder>(mod, "DefectBuilder")
      .def_static(
          "create_vacancy",
          [](const correlation::core::Cell &cell, size_t atom_index) {
            auto res = DefectBuilder::createVacancy(cell, atom_index);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("atom_index"))
      .def_static(
          "substitute_atom",
          [](const correlation::core::Cell &cell, size_t atom_index, const std::string &symbol) {
            auto res = DefectBuilder::substituteAtom(cell, atom_index, symbol);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("atom_index"), py::arg("new_symbol"))
      .def_static(
          "insert_interstitial",
          [](const correlation::core::Cell &cell, const std::string &symbol,
             const std::array<double, 3> &frac_coords) {
            auto res = DefectBuilder::insertInterstitial(cell, symbol, frac_coords);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("symbol"), py::arg("frac_coords"))
      .def_static(
          "insert_optimal_interstitial",
          [](const correlation::core::Cell &cell, const std::string &symbol, int grid_div) {
            const py::gil_scoped_release release;
            auto res = DefectBuilder::insertOptimalInterstitial(cell, symbol, grid_div);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("symbol"), py::arg("grid_div") = 16);

  py::class_<AmorphousSpec>(mod, "AmorphousSpec")
      .def(py::init<>())
      .def_readwrite("composition", &AmorphousSpec::composition)
      .def_readwrite("target_density_g_cm3", &AmorphousSpec::target_density_g_cm3)
      .def_readwrite("min_distance_a", &AmorphousSpec::min_distance_a)
      .def_readwrite("seed", &AmorphousSpec::seed)
      .def_readwrite("max_attempts_per_atom", &AmorphousSpec::max_attempts_per_atom);

  py::class_<AmorphousBuilder>(mod, "AmorphousBuilder")
      .def_static(
          "build",
          [](const AmorphousSpec &spec) {
            const py::gil_scoped_release release;
            auto res = AmorphousBuilder::build(spec);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("spec"));

  py::class_<StrainSeriesBuilder>(mod, "StrainSeriesBuilder")
      .def_static(
          "build_eos_series",
          [](const correlation::core::Cell &cell, double max_strain, int num_points) {
            auto res = StrainSeriesBuilder::buildEosSeries(cell, max_strain, num_points);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("max_strain") = 0.04, py::arg("num_points") = 7);
}

void bindDeckGenerators(const py::module_ &mod) {
  py::class_<InputDeck>(mod, "InputDeck")
      .def_readonly("files", &InputDeck::files)
      .def(
          "write_to_directory",
          [](const InputDeck &deck, const std::string &root_dir) {
            auto res = deck.writeToDirectory(root_dir);
            if (!res) {
              throw std::runtime_error(res.error());
            }
          },
          py::arg("root_dir"));

  py::enum_<CastepPreset>(mod, "CastepPreset")
      .value("SinglePoint", CastepPreset::SinglePoint)
      .value("GeometryOptimization", CastepPreset::GeometryOptimization)
      .value("BandStructure", CastepPreset::BandStructure)
      .value("Dos", CastepPreset::Dos)
      .value("Phonon", CastepPreset::Phonon)
      .value("AIMD", CastepPreset::AIMD);

  py::class_<CastepDeckSpec>(mod, "CastepDeckSpec")
      .def(py::init<>())
      .def_readwrite("seed_name", &CastepDeckSpec::seed_name)
      .def_readwrite("preset", &CastepDeckSpec::preset)
      .def_readwrite("xc_functional", &CastepDeckSpec::xc_functional)
      .def_readwrite("cutoff_energy_ev", &CastepDeckSpec::cutoff_energy_ev)
      .def_readwrite("kpoint_mp_spacing", &CastepDeckSpec::kpoint_mp_spacing)
      .def_readwrite("spin_polarized", &CastepDeckSpec::spin_polarized)
      .def_readwrite("spin_orbit_coupling", &CastepDeckSpec::spin_orbit_coupling)
      .def_readwrite("calculate_stress", &CastepDeckSpec::calculate_stress)
      .def_readwrite("write_formatted_density", &CastepDeckSpec::write_formatted_density)
      .def_readwrite("md_temperature_k", &CastepDeckSpec::md_temperature_k)
      .def_readwrite("md_timestep_fs", &CastepDeckSpec::md_timestep_fs)
      .def_readwrite("md_num_steps", &CastepDeckSpec::md_num_steps);

  py::class_<CastepDeckGenerator>(mod, "CastepDeckGenerator")
      .def_static(
          "generate",
          [](const correlation::core::Cell &cell, const CastepDeckSpec &spec) {
            const py::gil_scoped_release release;
            auto res = CastepDeckGenerator::generate(cell, spec);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("spec") = CastepDeckSpec{});

  py::enum_<LammpsPreset>(mod, "LammpsPreset")
      .value("Minimize", LammpsPreset::Minimize)
      .value("NVT", LammpsPreset::NVT)
      .value("NPT", LammpsPreset::NPT)
      .value("MeltQuench", LammpsPreset::MeltQuench);

  py::class_<LammpsDeckSpec>(mod, "LammpsDeckSpec")
      .def(py::init<>())
      .def_readwrite("seed_name", &LammpsDeckSpec::seed_name)
      .def_readwrite("preset", &LammpsDeckSpec::preset)
      .def_readwrite("units", &LammpsDeckSpec::units)
      .def_readwrite("atom_style", &LammpsDeckSpec::atom_style)
      .def_readwrite("pair_style", &LammpsDeckSpec::pair_style)
      .def_readwrite("pair_coeffs", &LammpsDeckSpec::pair_coeffs)
      .def_readwrite("timestep", &LammpsDeckSpec::timestep)
      .def_readwrite("temperature_k", &LammpsDeckSpec::temperature_k)
      .def_readwrite("melt_temperature_k", &LammpsDeckSpec::melt_temperature_k)
      .def_readwrite("pressure_bar", &LammpsDeckSpec::pressure_bar)
      .def_readwrite("run_steps", &LammpsDeckSpec::run_steps);

  py::class_<LammpsDeckGenerator>(mod, "LammpsDeckGenerator")
      .def_static(
          "generate",
          [](const correlation::core::Cell &cell, const LammpsDeckSpec &spec) {
            auto res = LammpsDeckGenerator::generate(cell, spec);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("spec") = LammpsDeckSpec{});

  py::enum_<VaspPreset>(mod, "VaspPreset")
      .value("Static", VaspPreset::Static)
      .value("Relax", VaspPreset::Relax)
      .value("BandStructure", VaspPreset::BandStructure)
      .value("Dos", VaspPreset::Dos)
      .value("Phonon", VaspPreset::Phonon)
      .value("AIMD", VaspPreset::AIMD);

  py::class_<VaspDeckSpec>(mod, "VaspDeckSpec")
      .def(py::init<>())
      .def_readwrite("preset", &VaspDeckSpec::preset)
      .def_readwrite("xc_functional", &VaspDeckSpec::xc_functional)
      .def_readwrite("encut_ev", &VaspDeckSpec::encut_ev)
      .def_readwrite("kpoint_spacing", &VaspDeckSpec::kpoint_spacing)
      .def_readwrite("ediff", &VaspDeckSpec::ediff)
      .def_readwrite("ediffg", &VaspDeckSpec::ediffg)
      .def_readwrite("ismear", &VaspDeckSpec::ismear)
      .def_readwrite("sigma_ev", &VaspDeckSpec::sigma_ev)
      .def_readwrite("spin_polarized", &VaspDeckSpec::spin_polarized)
      .def_readwrite("spin_orbit_coupling", &VaspDeckSpec::spin_orbit_coupling)
      .def_readwrite("write_chgcar", &VaspDeckSpec::write_chgcar)
      .def_readwrite("write_locpot", &VaspDeckSpec::write_locpot)
      .def_readwrite("md_temperature_k", &VaspDeckSpec::md_temperature_k)
      .def_readwrite("md_timestep_fs", &VaspDeckSpec::md_timestep_fs)
      .def_readwrite("md_num_steps", &VaspDeckSpec::md_num_steps);

  py::class_<VaspDeckGenerator>(mod, "VaspDeckGenerator")
      .def_static(
          "generate",
          [](const correlation::core::Cell &cell, const VaspDeckSpec &spec) {
            auto res = VaspDeckGenerator::generate(cell, spec);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("spec") = VaspDeckSpec{});

  py::class_<WorkflowDeckGenerator>(mod, "WorkflowDeckGenerator")
      .def_static(
          "build_castep_eos_tree",
          [](const correlation::core::Cell &cell, const CastepDeckSpec &base_spec,
             double max_strain, int num_points) {
            const py::gil_scoped_release release;
            auto res = WorkflowDeckGenerator::buildCastepEosTree(cell, base_spec, max_strain,
                                                                 num_points);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("base_spec") = CastepDeckSpec{}, py::arg("max_strain") = 0.04,
          py::arg("num_points") = 5)
      .def_static(
          "build_castep_cutoff_tree",
          [](const correlation::core::Cell &cell, const CastepDeckSpec &base_spec,
             const std::vector<double> &cutoffs_ev) {
            const py::gil_scoped_release release;
            auto res = WorkflowDeckGenerator::buildCastepCutoffTree(cell, base_spec, cutoffs_ev);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("base_spec") = CastepDeckSpec{}, py::arg("cutoffs_ev"));
}

} // namespace

void init_builders_decks(const pybind11::module_ &mod) {
  bindStructureBuilders(mod);
  bindDeckGenerators(mod);
}
