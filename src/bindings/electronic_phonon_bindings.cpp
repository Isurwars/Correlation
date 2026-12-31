/**
 * @file electronic_phonon_bindings.cpp
 * @brief Pybind11 bindings for BandGapCalculator, DosAnalyzer, BandStructureAnalyzer,
 *        PhononThermodynamics, PhononSpectrumAnalyzer, and PhononModeAnimator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "electronic_phonon_bindings.hpp"

#include "calculators/electronic/BandGapCalculator.hpp"
#include "calculators/electronic/BandStructureAnalyzer.hpp"
#include "calculators/electronic/DosAnalyzer.hpp"
#include "calculators/electronic/FatBandAnalyzer.hpp"
#include "calculators/electronic/OpticalPropertiesCalculator.hpp"
#include "calculators/phonon/InfraredRamanCalculator.hpp"
#include "calculators/phonon/PhononModeAnimator.hpp"
#include "calculators/phonon/PhononSpectrumAnalyzer.hpp"
#include "calculators/phonon/PhononThermodynamics.hpp"
#include "writers/PhonopyExporter.hpp"

#include <pybind11/numpy.h>
#include <pybind11/stl.h>

#include <stdexcept>
#include <string>

namespace py = pybind11;

namespace {

using namespace correlation::calculators::electronic;
using namespace correlation::calculators::phonon;

void bindElectronicAnalyzers(const py::module_ &mod) {
  py::enum_<BroadeningKind>(mod, "BroadeningKind")
      .value("Gaussian", BroadeningKind::Gaussian)
      .value("Lorentzian", BroadeningKind::Lorentzian);

  py::class_<BandExtremum>(mod, "BandExtremum")
      .def_readonly("energy_ev", &BandExtremum::energy_ev)
      .def_readonly("spin", &BandExtremum::spin)
      .def_readonly("kpoint_index", &BandExtremum::kpoint_index)
      .def_readonly("band_index", &BandExtremum::band_index)
      .def_readonly("kpoint_coords", &BandExtremum::kpoint_coords);

  py::class_<BandGapResult>(mod, "BandGapResult")
      .def_readonly("is_metal", &BandGapResult::is_metal)
      .def_readonly("is_direct", &BandGapResult::is_direct)
      .def_readonly("band_gap_ev", &BandGapResult::band_gap_ev)
      .def_readonly("direct_gap_ev", &BandGapResult::direct_gap_ev)
      .def_readonly("fermi_energy_ev", &BandGapResult::fermi_energy_ev)
      .def_readonly("vbm", &BandGapResult::vbm)
      .def_readonly("cbm", &BandGapResult::cbm)
      .def_readonly("direct_gap_kpoint_index", &BandGapResult::direct_gap_kpoint_index);

  py::class_<BandGapCalculator>(mod, "BandGapCalculator")
      .def_static(
          "calculate",
          [](const correlation::results::ElectronicBands &bands, double tol) {
            const py::gil_scoped_release release;
            auto res = BandGapCalculator::calculate(bands, tol);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return *res;
          },
          py::arg("bands"), py::arg("fermi_tol_ev") = 1e-4);

  py::class_<DosSettings>(mod, "DosSettings")
      .def(py::init<>())
      .def_readwrite("energy_min_ev", &DosSettings::energy_min_ev)
      .def_readwrite("energy_max_ev", &DosSettings::energy_max_ev)
      .def_readwrite("energy_step_ev", &DosSettings::energy_step_ev)
      .def_readwrite("sigma_ev", &DosSettings::sigma_ev)
      .def_readwrite("kernel", &DosSettings::kernel)
      .def_readwrite("align_fermi", &DosSettings::align_fermi);

  py::class_<DosResult>(mod, "DosResult")
      .def_readonly("energies_ev", &DosResult::energies_ev)
      .def_readonly("total_dos", &DosResult::total_dos)
      .def_readonly("spin_up_dos", &DosResult::spin_up_dos)
      .def_readonly("spin_down_dos", &DosResult::spin_down_dos)
      .def_readonly("integrated_dos", &DosResult::integrated_dos)
      .def_readonly("element_pdos", &DosResult::element_pdos)
      .def_readonly("orbital_pdos", &DosResult::orbital_pdos)
      .def_readonly("element_orbital_pdos", &DosResult::element_orbital_pdos)
      .def_readonly("fermi_energy_ev", &DosResult::fermi_energy_ev);

  py::class_<DosAnalyzer>(mod, "DosAnalyzer")
      .def_static(
          "calculate",
          [](const correlation::results::ElectronicBands &bands, const DosSettings &settings,
             const correlation::results::PdosWeights *pdos, const correlation::core::Cell *cell) {
            const py::gil_scoped_release release;
            auto res = DosAnalyzer::calculate(bands, settings, pdos, cell);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return *res;
          },
          py::arg("bands"), py::arg("settings") = DosSettings{}, py::arg("pdos") = nullptr,
          py::arg("cell") = nullptr)
      .def_static("band_center", &DosAnalyzer::bandCenter, py::arg("energies_ev"),
                  py::arg("dos_values"), py::arg("e_min") = -1e9, py::arg("e_max") = 1e9);

  py::class_<EffectiveMassResult>(mod, "EffectiveMassResult")
      .def_readonly("effective_mass_me", &EffectiveMassResult::effective_mass_me)
      .def_readonly("curvature_ev_a2", &EffectiveMassResult::curvature_ev_a2)
      .def_readonly("spin", &EffectiveMassResult::spin)
      .def_readonly("band_index", &EffectiveMassResult::band_index)
      .def_readonly("kpoint_index", &EffectiveMassResult::kpoint_index);

  py::class_<BandStructureData>(mod, "BandStructureData")
      .def_readonly("k_distances", &BandStructureData::k_distances)
      .def_readonly("tick_positions", &BandStructureData::tick_positions)
      .def_readonly("num_spins", &BandStructureData::num_spins)
      .def_readonly("num_kpoints", &BandStructureData::num_kpoints)
      .def_readonly("num_bands", &BandStructureData::num_bands)
      .def_readonly("fermi_energy_ev", &BandStructureData::fermi_energy_ev)
      .def_readonly("fat_band_weights", &BandStructureData::fat_band_weights)
      .def_readonly("gap", &BandStructureData::gap)
      .def("energy", &BandStructureData::energy);

  py::class_<BandStructureAnalyzer>(mod, "BandStructureAnalyzer")
      .def_static(
          "analyze",
          [](const correlation::results::ElectronicBands &bands,
             const correlation::core::Cell &cell, bool align_fermi,
             const correlation::core::kspace::KPath *kpath,
             const correlation::results::PdosWeights *pdos) {
            const py::gil_scoped_release release;
            auto res = BandStructureAnalyzer::analyze(bands, cell, align_fermi, kpath, pdos);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return *res;
          },
          py::arg("bands"), py::arg("cell"), py::arg("align_fermi") = true,
          py::arg("kpath") = nullptr, py::arg("pdos") = nullptr)
      .def_static(
          "effective_mass",
          [](const BandStructureData &band_structure, int spin, int band_idx, int kpt_idx) {
            auto res =
                BandStructureAnalyzer::effectiveMass(band_structure, spin, band_idx, kpt_idx);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return *res;
          },
          py::arg("band_structure"), py::arg("spin"), py::arg("band_index"),
          py::arg("kpoint_index"));
}

void bindPhononAnalyzers(const py::module_ &mod) {
  py::class_<ThermoPoint>(mod, "ThermoPoint")
      .def_readonly("temperature_k", &ThermoPoint::temperature_k)
      .def_readonly("free_energy_ev", &ThermoPoint::free_energy_ev)
      .def_readonly("entropy_ev_per_k", &ThermoPoint::entropy_ev_per_k)
      .def_readonly("heat_capacity_ev_per_k", &ThermoPoint::heat_capacity_ev_per_k)
      .def_readonly("heat_capacity_j_per_mol_k", &ThermoPoint::heat_capacity_j_per_mol_k);

  py::class_<PhononThermoResult>(mod, "PhononThermoResult")
      .def_readonly("zero_point_energy_ev", &PhononThermoResult::zero_point_energy_ev)
      .def_readonly("skipped_modes", &PhononThermoResult::skipped_modes)
      .def_readonly("points", &PhononThermoResult::points);

  py::class_<PhononThermodynamics>(mod, "PhononThermodynamics")
      .def_static(
          "calculate",
          [](const correlation::results::PhononData &phonons, const std::vector<double> &temps,
             double cutoff) {
            const py::gil_scoped_release release;
            auto res = PhononThermodynamics::calculate(phonons, temps, cutoff);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return *res;
          },
          py::arg("phonons"), py::arg("temperatures_k"), py::arg("freq_cutoff_cm1") = 1.0);

  py::class_<PhononSpectrumSettings>(mod, "PhononSpectrumSettings")
      .def(py::init<>())
      .def_readwrite("freq_min_cm1", &PhononSpectrumSettings::freq_min_cm1)
      .def_readwrite("freq_max_cm1", &PhononSpectrumSettings::freq_max_cm1)
      .def_readwrite("freq_step_cm1", &PhononSpectrumSettings::freq_step_cm1)
      .def_readwrite("sigma_cm1", &PhononSpectrumSettings::sigma_cm1)
      .def_readwrite("kernel", &PhononSpectrumSettings::kernel);

  py::class_<PhononSpectrumResult>(mod, "PhononSpectrumResult")
      .def_readonly("frequencies_cm1", &PhononSpectrumResult::frequencies_cm1)
      .def_readonly("phonon_dos", &PhononSpectrumResult::phonon_dos)
      .def_readonly("ir_spectrum", &PhononSpectrumResult::ir_spectrum)
      .def_readonly("raman_spectrum", &PhononSpectrumResult::raman_spectrum);

  py::class_<PhononSpectrumAnalyzer>(mod, "PhononSpectrumAnalyzer")
      .def_static(
          "calculate",
          [](const correlation::results::PhononData &phonons,
             const PhononSpectrumSettings &settings) {
            const py::gil_scoped_release release;
            auto res = PhononSpectrumAnalyzer::calculate(phonons, settings);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return *res;
          },
          py::arg("phonons"), py::arg("settings") = PhononSpectrumSettings{});

  py::class_<ModeAnimationSettings>(mod, "ModeAnimationSettings")
      .def(py::init<>())
      .def_readwrite("qpoint_index", &ModeAnimationSettings::qpoint_index)
      .def_readwrite("mode_index", &ModeAnimationSettings::mode_index)
      .def_readwrite("amplitude_a", &ModeAnimationSettings::amplitude_a)
      .def_readwrite("num_frames", &ModeAnimationSettings::num_frames)
      .def_readwrite("supercell", &ModeAnimationSettings::supercell);

  py::class_<PhononModeAnimator>(mod, "PhononModeAnimator")
      .def_static(
          "animate",
          [](const correlation::core::Cell &cell, const correlation::results::PhononData &phonons,
             const ModeAnimationSettings &settings) {
            const py::gil_scoped_release release;
            auto res = PhononModeAnimator::animate(cell, phonons, settings);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("cell"), py::arg("phonons"), py::arg("settings") = ModeAnimationSettings{});

  py::class_<VibrationalSpectrumOptions>(mod, "VibrationalSpectrumOptions")
      .def(py::init<>())
      .def_readwrite("fwhm_cm1", &VibrationalSpectrumOptions::fwhm_cm1)
      .def_readwrite("freq_min_cm1", &VibrationalSpectrumOptions::freq_min_cm1)
      .def_readwrite("freq_max_cm1", &VibrationalSpectrumOptions::freq_max_cm1)
      .def_readwrite("num_points", &VibrationalSpectrumOptions::num_points)
      .def_readwrite("enforce_acoustic_sum_rule",
                     &VibrationalSpectrumOptions::enforce_acoustic_sum_rule);

  py::class_<VibrationalSpectrumResult>(mod, "VibrationalSpectrumResult")
      .def_readonly("mode_frequencies_cm1", &VibrationalSpectrumResult::mode_frequencies_cm1)
      .def_readonly("ir_intensities", &VibrationalSpectrumResult::ir_intensities)
      .def_readonly("raman_activities", &VibrationalSpectrumResult::raman_activities)
      .def_readonly("frequencies_cm1", &VibrationalSpectrumResult::frequencies_cm1)
      .def_readonly("ir_spectrum", &VibrationalSpectrumResult::ir_spectrum)
      .def_readonly("raman_spectrum", &VibrationalSpectrumResult::raman_spectrum);

  py::class_<InfraredRamanCalculator>(mod, "InfraredRamanCalculator")
      .def_static(
          "calculate",
          [](const correlation::results::PhononData &phonons,
             const correlation::results::DielectricData &dielectric,
             const std::vector<double> &atomic_masses_da,
             const VibrationalSpectrumOptions &options) {
            std::expected<VibrationalSpectrumResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = InfraredRamanCalculator::calculate(phonons, dielectric, atomic_masses_da,
                                                       options);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("phonons"), py::arg("dielectric"), py::arg("atomic_masses_da"),
          py::arg("options") = VibrationalSpectrumOptions{});
}

} // namespace

void init_electronic_phonon(const pybind11::module_ &mod) {
  bindElectronicAnalyzers(mod);
  bindPhononAnalyzers(mod);

  namespace py = pybind11;
  using namespace correlation::calculators::electronic;

  py::class_<FatBandGroup>(mod, "FatBandGroup")
      .def(py::init<>())
      .def(py::init([](std::string name, std::vector<int> ions, std::vector<std::string> orbitals) {
             return FatBandGroup{
                 .name = std::move(name), .ions = std::move(ions), .orbitals = std::move(orbitals)};
           }),
           py::arg("name"), py::arg("ions") = std::vector<int>{},
           py::arg("orbitals") = std::vector<std::string>{})
      .def_readwrite("name", &FatBandGroup::name)
      .def_readwrite("ions", &FatBandGroup::ions)
      .def_readwrite("orbitals", &FatBandGroup::orbitals);

  py::class_<FatBandResult>(mod, "FatBandResult")
      .def_readonly("num_spins", &FatBandResult::num_spins)
      .def_readonly("num_kpoints", &FatBandResult::num_kpoints)
      .def_readonly("num_bands", &FatBandResult::num_bands)
      .def_readonly("fermi_energy_ev", &FatBandResult::fermi_energy_ev)
      .def_readonly("k_distances", &FatBandResult::k_distances)
      .def_readonly("energies_ev", &FatBandResult::energies_ev)
      .def_readonly("group_names", &FatBandResult::group_names)
      .def_readonly("weights", &FatBandResult::weights)
      .def("weight", &FatBandResult::weight, py::arg("group"), py::arg("spin"), py::arg("kpt"),
           py::arg("band"));

  py::class_<ProjectedDosResult>(mod, "ProjectedDosResult")
      .def_readonly("energies_ev", &ProjectedDosResult::energies_ev)
      .def_readonly("group_names", &ProjectedDosResult::group_names)
      .def_readonly("dos", &ProjectedDosResult::dos);

  py::class_<FatBandAnalyzer>(mod, "FatBandAnalyzer")
      .def_static(
          "compute_fat_bands",
          [](const correlation::results::ElectronicBands &bands,
             const correlation::results::ProjectionStore &projections,
             const std::vector<FatBandGroup> &groups) {
            std::expected<FatBandResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = FatBandAnalyzer::computeFatBands(bands, projections, groups);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("bands"), py::arg("projections"), py::arg("groups"))
      .def_static(
          "compute_projected_dos",
          [](const correlation::results::ElectronicBands &bands,
             const correlation::results::ProjectionStore &projections,
             const std::vector<FatBandGroup> &groups, double sigma_ev, double emin_ev,
             double emax_ev, size_t num_points) {
            std::expected<ProjectedDosResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = FatBandAnalyzer::computeProjectedDos(bands, projections, groups, sigma_ev,
                                                         emin_ev, emax_ev, num_points);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("bands"), py::arg("projections"), py::arg("groups"), py::arg("sigma_ev") = 0.1,
          py::arg("emin_ev") = -10.0, py::arg("emax_ev") = 10.0, py::arg("num_points") = 501U);

  py::class_<OpticalPropertiesResult>(mod, "OpticalPropertiesResult")
      .def_readonly("energies_ev", &OpticalPropertiesResult::energies_ev)
      .def_readonly("epsilon1", &OpticalPropertiesResult::epsilon1)
      .def_readonly("epsilon2", &OpticalPropertiesResult::epsilon2)
      .def_readonly("refractive_index", &OpticalPropertiesResult::refractive_index)
      .def_readonly("extinction_k", &OpticalPropertiesResult::extinction_k)
      .def_readonly("absorption_cm1", &OpticalPropertiesResult::absorption_cm1)
      .def_readonly("reflectivity", &OpticalPropertiesResult::reflectivity)
      .def_readonly("eels_loss", &OpticalPropertiesResult::eels_loss)
      .def_readonly("static_dielectric_eps0", &OpticalPropertiesResult::static_dielectric_eps0)
      .def_readonly("f_sum_integral_ev2", &OpticalPropertiesResult::f_sum_integral_ev2);

  py::class_<OpticalPropertiesCalculator>(mod, "OpticalPropertiesCalculator")
      .def_static(
          "from_dielectric",
          [](const py::array_t<double, py::array::c_style | py::array::forcecast> &energies_arr,
             const py::array_t<double, py::array::c_style | py::array::forcecast> &eps1_arr,
             const py::array_t<double, py::array::c_style | py::array::forcecast> &eps2_arr) {
            const std::span<const double> e_span(energies_arr.data(),
                                                 static_cast<size_t>(energies_arr.size()));
            const std::span<const double> e1_span(eps1_arr.data(),
                                                  static_cast<size_t>(eps1_arr.size()));
            const std::span<const double> e2_span(eps2_arr.data(),
                                                  static_cast<size_t>(eps2_arr.size()));
            std::expected<OpticalPropertiesResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = OpticalPropertiesCalculator::fromDielectric(e_span, e1_span, e2_span);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("energies_ev"), py::arg("epsilon1"), py::arg("epsilon2"))
      .def_static(
          "from_imaginary_dielectric",
          [](const py::array_t<double, py::array::c_style | py::array::forcecast> &energies_arr,
             const py::array_t<double, py::array::c_style | py::array::forcecast> &eps2_arr,
             double broadening_ev) {
            const std::span<const double> e_span(energies_arr.data(),
                                                 static_cast<size_t>(energies_arr.size()));
            const std::span<const double> e2_span(eps2_arr.data(),
                                                  static_cast<size_t>(eps2_arr.size()));
            std::expected<OpticalPropertiesResult, std::string> res;
            {
              const py::gil_scoped_release release;
              res = OpticalPropertiesCalculator::fromImaginaryDielectric(e_span, e2_span,
                                                                         broadening_ev);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("energies_ev"), py::arg("epsilon2"), py::arg("broadening_ev") = 0.01);

  py::class_<correlation::writers::PhonopyExporter>(mod, "PhonopyExporter")
      .def_static(
          "write_force_constants",
          [](const std::string &path,
             const py::array_t<double, py::array::c_style | py::array::forcecast> &fc_arr,
             size_t num_atoms) {
            const std::span<const double> fc_span(fc_arr.data(),
                                                  static_cast<size_t>(fc_arr.size()));
            std::expected<void, std::string> res;
            {
              const py::gil_scoped_release release;
              res = correlation::writers::PhonopyExporter::writeForceConstants(path, fc_span,
                                                                               num_atoms);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
          },
          py::arg("path"), py::arg("force_constants"), py::arg("num_atoms"))
      .def_static(
          "write_band_yaml",
          [](const std::string &path, const correlation::results::PhononData &phonons,
             const correlation::core::Cell *cell) {
            std::expected<void, std::string> res;
            {
              const py::gil_scoped_release release;
              res = correlation::writers::PhonopyExporter::writeBandYaml(path, phonons, cell);
            }
            if (!res) {
              throw std::runtime_error(res.error());
            }
          },
          py::arg("path"), py::arg("phonons"), py::arg("cell") = nullptr);
}
