/**
 * @file calculator_bindings.cpp
 * @brief Pybind11 bindings for correlation::calculators types.
 *
 * Exposes:
 *   - BaseCalculator   (abstract base with Python trampoline)
 *   - list_calculators()     (module-level free function)
 *   - get_calculator()       (module-level free function)
 *
 * Note: CalculatorFactory is a move-only singleton holding unique_ptrs.
 * It is not exposed as a Python class; module-level free functions provide
 * access to its registered calculators.
 */

#include "calculator_bindings.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "calculators/BaseCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/AcklandJonesCalculator.hpp"
#include "calculators/order/AtomicStrainCalculator.hpp"
#include "calculators/order/CSPCalculator.hpp"
#include "calculators/order/DXACalculator.hpp"
#include "calculators/order/DiamondIDCalculator.hpp"
#include "calculators/order/GrainSegmentationCalculator.hpp"
#include "calculators/order/LocalEntropyCalculator.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "calculators/order/TenWoldeFrenkelCalculator.hpp"
#include "calculators/order/TetrahedralCalculator.hpp"
#include "calculators/order/WignerSeitzCalculator.hpp"
#include "calculators/spatial/G6Calculator.hpp"
#include "calculators/spatial/PorousAnalyzer.hpp"
#include "calculators/spatial/SurfaceMeshCalculator.hpp"
#include "core/Cell.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <span>
#include <stdexcept>

namespace py = pybind11;
using correlation::real_t;
using namespace correlation::calculators;
using namespace correlation::analysis;
using namespace correlation::core;

// ------------------------------------------------------------------
// Trampoline — lets users subclass BaseCalculator in Python
// ------------------------------------------------------------------
namespace {
class PyBaseCalculator : public BaseCalculator {
  mutable std::string cached_name_;
  mutable std::string cached_short_name_;
  mutable std::string cached_group_;
  mutable std::string cached_description_;

public:
  using BaseCalculator::BaseCalculator;

  std::string_view getName() const override {
    const py::gil_scoped_acquire gil;
    const py::function overload = py::get_overload(this, "get_name");
    if (overload) {
      cached_name_ = overload().cast<std::string>();
      return cached_name_;
    }
    py::pybind11_fail("Tried to call pure virtual function \"BaseCalculator::getName\"");
  }

  std::string_view getShortName() const override {
    const py::gil_scoped_acquire gil;
    const py::function overload = py::get_overload(this, "get_short_name");
    if (overload) {
      cached_short_name_ = overload().cast<std::string>();
      return cached_short_name_;
    }
    py::pybind11_fail("Tried to call pure virtual function \"BaseCalculator::getShortName\"");
  }

  std::string_view getGroup() const override {
    const py::gil_scoped_acquire gil;
    const py::function overload = py::get_overload(this, "get_group");
    if (overload) {
      cached_group_ = overload().cast<std::string>();
      return cached_group_;
    }
    py::pybind11_fail("Tried to call pure virtual function \"BaseCalculator::getGroup\"");
  }

  std::string_view getDescription() const override {
    const py::gil_scoped_acquire gil;
    const py::function overload = py::get_overload(this, "get_description");
    if (overload) {
      cached_description_ = overload().cast<std::string>();
      return cached_description_;
    }
    py::pybind11_fail("Tried to call pure virtual function \"BaseCalculator::getDescription\"");
  }

  bool isFrameCalculator() const override {
    PYBIND11_OVERRIDE_PURE(bool, BaseCalculator, isFrameCalculator);
  }
  bool isTrajectoryCalculator() const override {
    PYBIND11_OVERRIDE_PURE(bool, BaseCalculator, isTrajectoryCalculator);
  }
  bool isConfigured() const override { PYBIND11_OVERRIDE(bool, BaseCalculator, isConfigured); }
  void calculateFrame(DistributionFunctions &dists,
                      const AnalysisSettings &settings) const override {
    PYBIND11_OVERRIDE(void, BaseCalculator, calculateFrame, dists, settings);
  }
  void calculateTrajectory(DistributionFunctions &dists, const correlation::core::Trajectory &traj,
                           const AnalysisSettings &settings) const override {
    PYBIND11_OVERRIDE(void, BaseCalculator, calculateTrajectory, dists, traj, settings);
  }
};

template <typename T> py::array_t<T> toNumpyVector(const std::vector<T> &vec) {
  py::array_t<T> arr(static_cast<py::ssize_t>(vec.size()));
  if (!vec.empty()) {
    std::copy(vec.begin(), vec.end(), arr.mutable_data());
  }
  return arr;
}

} // namespace

void init_calculators(py::module_ &mod) {
  // ------------------------------------------------------------------
  // BaseCalculator
  // ------------------------------------------------------------------
  py::class_<BaseCalculator, PyBaseCalculator>(
      mod, "BaseCalculator",
      "Abstract base class for all analysis calculators.\n\n"
      "Subclass this in Python to create custom calculators.")
      .def(py::init<>())
      .def("get_name", &BaseCalculator::getName,
           "Full display name of the calculator (e.g. 'g(r), J(r), G(r)').")
      .def("get_short_name", &BaseCalculator::getShortName,
           "Short identifier used as a key (e.g. 'RDF').")
      .def("get_group", &BaseCalculator::getGroup,
           "UI group this calculator belongs to (e.g. 'Radial', 'Angular').")
      .def("get_description", &BaseCalculator::getDescription,
           "Human-readable description of the calculator.")
      .def("is_frame_calculator", &BaseCalculator::isFrameCalculator,
           "True if this calculator operates per-frame.")
      .def("is_trajectory_calculator", &BaseCalculator::isTrajectoryCalculator,
           "True if this calculator operates over the full trajectory.")
      .def(
          "is_configured", &BaseCalculator::isConfigured,
          "True if the calculator has all required dependencies and models configured to execute.");

  // ------------------------------------------------------------------
  // CalculatorFactory access — module-level free functions
  // (CalculatorFactory holds unique_ptrs and cannot be copy-constructed)
  // ------------------------------------------------------------------
  mod.def(
      "list_calculators",
      [] {
        std::vector<std::string> names;
        for (const auto &calculator : CalculatorFactory::instance().getCalculators()) {
          names.emplace_back(calculator->getShortName());
        }
        return names;
      },
      "Return a list of short names for all registered calculators\n"
      "(e.g. ['RDF', 'SQ', 'PAD', ...]).");

  mod.def(
      "get_calculator",
      [](const std::string &name) -> const BaseCalculator * {
        const auto *calculator = CalculatorFactory::instance().getCalculator(name);
        if (!calculator) {
          throw std::runtime_error("No calculator registered with name: " + name);
        }
        return calculator;
      },
      py::arg("name"), py::return_value_policy::reference,
      "Look up a registered calculator by its short name (e.g. 'RDF').\n\n"
      "Returns a reference into the factory's singleton registry.\n\n"
      "Parameters\n----------\n"
      "name : str\n"
      "    Short name of the desired calculator.\n\n"
      "Raises\n------\n"
      "RuntimeError\n"
      "    If no calculator with that name is registered.");

  mod.def(
      "get_all_calculators",
      [] {
        std::vector<const BaseCalculator *> out;
        for (const auto &calculator : CalculatorFactory::instance().getCalculators()) {
          out.push_back(calculator.get());
        }
        return out;
      },
      py::return_value_policy::reference, "Return a list of all registered calculator objects.");

  // ------------------------------------------------------------------
  // Parameter types for Order & Disorder Calculators
  // ------------------------------------------------------------------
  py::class_<TenWoldeFrenkelParams>(mod, "TenWoldeFrenkelParams",
                                    "Parameters for Ten Wolde-Frenkel bond coherence analysis.")
      .def(py::init<real_t, size_t>(), py::arg("chi_cut") = static_cast<real_t>(0.7),
           py::arg("nconn_min") = 7)
      .def_readwrite("chi_cut", &TenWoldeFrenkelParams::chi_cut,
                     "Coherence dot-product threshold (default 0.7).")
      .def_readwrite("nconn_min", &TenWoldeFrenkelParams::nconn_min,
                     "Minimum coherent neighbors to classify as solid-like (default 7).");

  py::class_<TetrahedralParams>(mod, "TetrahedralParams",
                                "Parameters for tetrahedral order parameter q_tet calculation.")
      .def(py::init<size_t, real_t, real_t>(), py::arg("num_bins") = 50,
           py::arg("min_domain") = static_cast<real_t>(0.0),
           py::arg("max_domain") = static_cast<real_t>(1.0))
      .def_readwrite("num_bins", &TetrahedralParams::num_bins, "Number of histogram bins.")
      .def_readwrite("min_domain", &TetrahedralParams::min_domain, "Lower domain bound.")
      .def_readwrite("max_domain", &TetrahedralParams::max_domain, "Upper domain bound.");

  py::class_<LocalEntropyParams>(mod, "LocalEntropyParams",
                                 "Parameters for Local Entropic Fingerprint (s2) calculation.")
      .def(py::init<real_t, real_t>(), py::arg("cutoff") = static_cast<real_t>(5.0),
           py::arg("sigma") = static_cast<real_t>(0.2))
      .def_readwrite("cutoff", &LocalEntropyParams::cutoff,
                     "Radial cutoff radius for entropy integration (default 5.0 A).")
      .def_readwrite("sigma", &LocalEntropyParams::sigma,
                     "Gaussian smoothing standard deviation (default 0.2 A).");

  py::class_<CorrelationLengthFit>(mod, "CorrelationLengthFit",
                                   "Fitted correlation length results from g6(r) profile.")
      .def(py::init<>())
      .def_readwrite("xi_6", &CorrelationLengthFit::xi_6,
                     "Correlation length in Angstroms (inf if crystalline plateau).")
      .def_readwrite("r_squared", &CorrelationLengthFit::r_squared,
                     "Coefficient of determination R^2 of log-linear regression fit.")
      .def_readwrite("is_plateau", &CorrelationLengthFit::is_plateau,
                     "True if flat crystalline plateau without exponential decay.");

  // ------------------------------------------------------------------
  // Free functions for Per-Atom & Structural Calculators
  // ------------------------------------------------------------------
  mod.def(
      "compute_ten_wolde_frenkel",
      [](const Cell &cell, const StructureAnalyzer *neighbors,
         const TenWoldeFrenkelParams &params) {
        const py::gil_scoped_release release;
        const auto res = TenWoldeFrenkelCalculator::calculatePerAtom(cell, neighbors, params);
        const py::gil_scoped_acquire acquire;
        return toNumpyVector(res);
      },
      py::arg("cell"), py::arg("neighbors") = nullptr, py::arg("params") = TenWoldeFrenkelParams(),
      "Computes per-atom Ten Wolde-Frenkel coherent neighbor count (N_conn).\n\n"
      "Parameters\n----------\n"
      "cell : Cell\n"
      "neighbors : StructureAnalyzer, optional\n"
      "params : TenWoldeFrenkelParams, optional\n\n"
      "Returns\n-------\n"
      "numpy.ndarray : 1D array of shape (N,) containing N_conn per atom.");

  mod.def(
      "compute_tetrahedral_order",
      [](const Cell &cell, const StructureAnalyzer *neighbors, const TetrahedralParams &params) {
        const py::gil_scoped_release release;
        const auto res = TetrahedralCalculator::calculatePerAtom(cell, neighbors, params);
        const py::gil_scoped_acquire acquire;
        return toNumpyVector(res);
      },
      py::arg("cell"), py::arg("neighbors") = nullptr, py::arg("params") = TetrahedralParams(),
      "Computes per-atom Chau-Hardwick tetrahedral order parameter (q_tet).\n\n"
      "Parameters\n----------\n"
      "cell : Cell\n"
      "neighbors : StructureAnalyzer, optional\n"
      "params : TetrahedralParams, optional\n\n"
      "Returns\n-------\n"
      "numpy.ndarray : 1D array of shape (N,) containing q_tet per atom.");

  mod.def(
      "compute_local_entropy",
      [](const Cell &cell, const StructureAnalyzer *neighbors, const LocalEntropyParams &params) {
        const py::gil_scoped_release release;
        const auto res = LocalEntropyCalculator::calculatePerAtom(cell, neighbors, params);
        const py::gil_scoped_acquire acquire;
        return toNumpyVector(res);
      },
      py::arg("cell"), py::arg("neighbors") = nullptr, py::arg("params") = LocalEntropyParams(),
      "Computes per-atom Local Entropic Fingerprint (s2).\n\n"
      "Parameters\n----------\n"
      "cell : Cell\n"
      "neighbors : StructureAnalyzer, optional\n"
      "params : LocalEntropyParams, optional\n\n"
      "Returns\n-------\n"
      "numpy.ndarray : 1D array of shape (N,) containing s2 per atom.");

  mod.def(
      "compute_g6",
      [](const Cell &cell, const StructureAnalyzer *neighbors, real_t r_max, real_t r_bin_width) {
        const py::gil_scoped_release release;
        auto hist = G6Calculator::calculate(cell, neighbors, r_max, r_bin_width);
        const py::gil_scoped_acquire acquire;
        return hist;
      },
      py::arg("cell"), py::arg("neighbors"), py::arg("r_max") = static_cast<real_t>(10.0),
      py::arg("r_bin_width") = static_cast<real_t>(0.05),
      "Computes radial bond-orientational correlation function g6(r).\n\n"
      "Parameters\n----------\n"
      "cell : Cell\n"
      "neighbors : StructureAnalyzer\n"
      "r_max : float, optional (default 10.0)\n"
      "r_bin_width : float, optional (default 0.05)\n\n"
      "Returns\n-------\n"
      "Histogram : 1D Histogram containing radial g6(r) profile.");

  mod.def(
      "fit_correlation_length",
      [](const py::array_t<real_t, py::array::c_style | py::array::forcecast> &r_bins,
         const py::array_t<real_t, py::array::c_style | py::array::forcecast> &g6_values) {
        if (r_bins.ndim() != 1 || g6_values.ndim() != 1) {
          throw std::invalid_argument("r_bins and g6_values must be 1D arrays.");
        }
        const std::span<const real_t> r_span(r_bins.data(), static_cast<size_t>(r_bins.size()));
        const std::span<const real_t> g6_span(g6_values.data(),
                                              static_cast<size_t>(g6_values.size()));
        return G6Calculator::fitCorrelationLength(r_span, g6_span);
      },
      py::arg("r_bins"), py::arg("g6_values"),
      "Fits the correlation length xi_6 from radial profile g6(r).\n\n"
      "Parameters\n----------\n"
      "r_bins : numpy.ndarray\n"
      "g6_values : numpy.ndarray\n\n"
      "Returns\n-------\n"
      "CorrelationLengthFit : Fitted correlation length xi_6, R^2, and plateau status.");

  py::class_<CSPParams>(mod, "CSPParams", "Configuration for Centrosymmetry Parameter (CSP).")
      .def(py::init<>())
      .def_readwrite("num_neighbors", &CSPParams::num_neighbors)
      .def_readwrite("num_bins", &CSPParams::num_bins)
      .def_readwrite("max_domain", &CSPParams::max_domain);

  py::enum_<AcklandJonesType>(mod, "AcklandJonesType",
                              "Ackland-Jones local crystal structure classes.")
      .value("Other", AcklandJonesType::Other)
      .value("FCC", AcklandJonesType::FCC)
      .value("HCP", AcklandJonesType::HCP)
      .value("BCC", AcklandJonesType::BCC)
      .value("ICO", AcklandJonesType::ICO);

  py::enum_<DiamondStructureType>(mod, "DiamondStructureType",
                                  "Maras et al. diamond structure classes.")
      .value("Other", DiamondStructureType::Other)
      .value("CubicDiamond", DiamondStructureType::CubicDiamond)
      .value("CubicDiamondFirstNeighbor", DiamondStructureType::CubicDiamondFirstNeighbor)
      .value("CubicDiamondSecondNeighbor", DiamondStructureType::CubicDiamondSecondNeighbor)
      .value("HexDiamond", DiamondStructureType::HexDiamond)
      .value("HexDiamondFirstNeighbor", DiamondStructureType::HexDiamondFirstNeighbor)
      .value("HexDiamondSecondNeighbor", DiamondStructureType::HexDiamondSecondNeighbor);

  py::class_<AtomicStrainParams>(mod, "AtomicStrainParams",
                                 "Configuration for local Green-Lagrangian atomic strain.")
      .def(py::init<>())
      .def_readwrite("cutoff", &AtomicStrainParams::cutoff)
      .def_readwrite("use_affine_mapping", &AtomicStrainParams::use_affine_mapping)
      .def_readwrite("num_bins", &AtomicStrainParams::num_bins)
      .def_readwrite("max_von_mises", &AtomicStrainParams::max_von_mises);

  mod.def(
      "compute_csp",
      [](Cell &cell, const CSPParams &params, bool write_property) {
        std::vector<real_t> res;
        {
          const py::gil_scoped_release release;
          if (write_property) {
            CSPCalculator::writeToPropertyTable(cell, params);
            const auto span = cell.properties().at("csp").asFloat32();
            res.assign(span.begin(), span.end());
          } else {
            res = CSPCalculator::calculatePerAtom(cell, params);
          }
        }
        return toNumpyVector(res);
      },
      py::arg("cell"), py::arg("params") = CSPParams(), py::arg("write_property") = true,
      "Computes Kelchner-Plimpton-Hamilton centrosymmetry parameter (CSP) per atom.");

  mod.def(
      "compute_ackland_jones",
      [](Cell &cell, bool write_property) {
        std::vector<AcklandJonesType> labels;
        {
          const py::gil_scoped_release release;
          if (write_property) {
            AcklandJonesCalculator::writeToPropertyTable(cell);
          }
          labels = AcklandJonesCalculator::calculatePerAtom(cell);
        }
        py::array_t<std::uint8_t> arr(static_cast<py::ssize_t>(labels.size()));
        auto buf = arr.mutable_unchecked<1>();
        for (std::size_t idx = 0U; idx < labels.size(); ++idx) {
          buf(idx) = static_cast<std::uint8_t>(labels[idx]);
        }
        return arr;
      },
      py::arg("cell"), py::arg("write_property") = true,
      "Classifies local crystal structure (Other/FCC/HCP/BCC/ICO) via Ackland-Jones analysis.");

  mod.def(
      "compute_diamond_id",
      [](Cell &cell, bool write_property) {
        std::vector<DiamondStructureType> labels;
        {
          const py::gil_scoped_release release;
          if (write_property) {
            DiamondIDCalculator::writeToPropertyTable(cell);
          }
          labels = DiamondIDCalculator::calculatePerAtom(cell);
        }
        py::array_t<std::uint8_t> arr(static_cast<py::ssize_t>(labels.size()));
        auto buf = arr.mutable_unchecked<1>();
        for (std::size_t idx = 0U; idx < labels.size(); ++idx) {
          buf(idx) = static_cast<std::uint8_t>(labels[idx]);
        }
        return arr;
      },
      py::arg("cell"), py::arg("write_property") = true,
      "Classifies cubic and hexagonal diamond (lonsdaleite/ice Ih) via 2nd-neighbor CNA.");

  mod.def(
      "compute_atomic_strain",
      [](const Cell &reference_cell, Cell &current_cell, const AtomicStrainParams &params) {
        {
          const py::gil_scoped_release release;
          (void)AtomicStrainCalculator::writeToPropertyTable(reference_cell, current_cell, params);
        }
        return current_cell.properties().columnNames();
      },
      py::arg("reference_cell"), py::arg("current_cell"), py::arg("params") = AtomicStrainParams(),
      "Computes local Green-Lagrangian strain, von Mises shear strain, D^2_min, and displacements "
      "into current_cell.properties.");

  py::class_<WignerSeitzParams>(mod, "WignerSeitzParams",
                                "Configuration for Wigner-Seitz point-defect analysis.")
      .def(py::init<>())
      .def_readwrite("use_affine_mapping", &WignerSeitzParams::use_affine_mapping);

  py::class_<WignerSeitzResult>(mod, "WignerSeitzResult",
                                "Per-site occupancy, antisite flags, and defect totals.")
      .def_readonly("vacancy_count", &WignerSeitzResult::vacancy_count)
      .def_readonly("interstitial_count", &WignerSeitzResult::interstitial_count)
      .def_readonly("antisite_count", &WignerSeitzResult::antisite_count)
      .def_readonly("site_occupancy", &WignerSeitzResult::site_occupancy)
      .def_readonly("site_antisite", &WignerSeitzResult::site_antisite)
      .def_readonly("atom_assigned_site", &WignerSeitzResult::atom_assigned_site);

  mod.def(
      "compute_wigner_seitz",
      [](const Cell &reference_cell, Cell &current_cell, const WignerSeitzParams &params,
         bool write_property) {
        const py::gil_scoped_release release;
        if (write_property) {
          return WignerSeitzCalculator::writeToPropertyTable(reference_cell, current_cell, params);
        }
        return WignerSeitzCalculator::calculatePerSite(reference_cell, current_cell, params);
      },
      py::arg("reference_cell"), py::arg("current_cell"), py::arg("params") = WignerSeitzParams(),
      py::arg("write_property") = true,
      "Runs Wigner-Seitz point-defect analysis comparing current_cell against reference_cell.");

  mod.def("build_wigner_seitz_defect_cell", &WignerSeitzCalculator::buildDefectCell,
          py::arg("reference_cell"), py::arg("result"),
          "Builds a defect-only Cell containing vacancies and interstitial sites with "
          "ws.occupancy.");

  py::enum_<PTMStructureType>(mod, "PTMStructureType", "PTM crystal structure classes.")
      .value("Other", PTMStructureType::Other)
      .value("FCC", PTMStructureType::FCC)
      .value("HCP", PTMStructureType::HCP)
      .value("BCC", PTMStructureType::BCC)
      .value("ICO", PTMStructureType::ICO)
      .value("SC", PTMStructureType::SC)
      .value("CubicDiamond", PTMStructureType::CubicDiamond)
      .value("HexDiamond", PTMStructureType::HexDiamond);

  py::class_<PTMParams>(mod, "PTMParams", "Configuration for Polyhedral Template Matching.")
      .def(py::init<>())
      .def_readwrite("rmsd_cutoff", &PTMParams::rmsd_cutoff)
      .def_readwrite("enable_fcc", &PTMParams::enable_fcc)
      .def_readwrite("enable_hcp", &PTMParams::enable_hcp)
      .def_readwrite("enable_bcc", &PTMParams::enable_bcc)
      .def_readwrite("enable_ico", &PTMParams::enable_ico)
      .def_readwrite("enable_sc", &PTMParams::enable_sc)
      .def_readwrite("enable_cubic_diamond", &PTMParams::enable_cubic_diamond)
      .def_readwrite("enable_hex_diamond", &PTMParams::enable_hex_diamond)
      .def_readwrite("ipf_axis", &PTMParams::ipf_axis);

  py::class_<GrainSegmentationParams>(mod, "GrainSegmentationParams",
                                      "Configuration for PTM-based grain segmentation.")
      .def(py::init<>())
      .def_readwrite("neighbor_cutoff", &GrainSegmentationParams::neighbor_cutoff)
      .def_readwrite("misorientation_deg", &GrainSegmentationParams::misorientation_deg)
      .def_readwrite("min_grain_size", &GrainSegmentationParams::min_grain_size)
      .def_readwrite("ptm_params", &GrainSegmentationParams::ptm_params);

  py::class_<GrainInfo>(mod, "GrainInfo", "Metadata for a single segmented crystalline grain.")
      .def_readonly("grain_id", &GrainInfo::grain_id)
      .def_readonly("atom_count", &GrainInfo::atom_count)
      .def_readonly("structure_type", &GrainInfo::structure_type)
      .def_readonly("mean_orientation", &GrainInfo::mean_orientation);

  py::class_<GrainSegmentationResult>(mod, "GrainSegmentationResult",
                                      "Per-atom grain IDs, sizes, and grain summary table.")
      .def_readonly("grain_ids", &GrainSegmentationResult::grain_ids)
      .def_readonly("grain_sizes", &GrainSegmentationResult::grain_sizes)
      .def_readonly("grains", &GrainSegmentationResult::grains);

  mod.def(
      "compute_ptm",
      [](Cell &cell, const PTMParams &params) {
        {
          const py::gil_scoped_release release;
          (void)PTMCalculator::writeToPropertyTable(cell, params);
        }
        return cell.properties().columnNames();
      },
      py::arg("cell"), py::arg("params") = PTMParams(),
      "Runs Polyhedral Template Matching and writes ptm.* columns into cell.properties.");

  mod.def(
      "compute_grain_segmentation",
      [](Cell &cell, const GrainSegmentationParams &params) {
        const py::gil_scoped_release release;
        return GrainSegmentationCalculator::writeToPropertyTable(cell, params);
      },
      py::arg("cell"), py::arg("params") = GrainSegmentationParams(),
      "Segments polycrystalline grains using PTM orientations and writes grain.id/grain.size.");

  mod.def("compute_misorientation_deg", &GrainSegmentationCalculator::computeMisorientationDeg,
          py::arg("quat_a"), py::arg("quat_b"), py::arg("structure_type"),
          "Computes symmetry-reduced misorientation angle in degrees between two unit "
          "quaternions.");

  py::enum_<SurfaceMeshMode>(mod, "SurfaceMeshMode", "Surface mesh extraction mode.")
      .value("ConnollySES", SurfaceMeshMode::ConnollySES)
      .value("SolventAccessibleSAS", SurfaceMeshMode::SolventAccessibleSAS)
      .value("GaussianDensity", SurfaceMeshMode::GaussianDensity);

  py::enum_<ProbeGas>(mod, "ProbeGas", "Standard physisorption probe gas presets.")
      .value("Custom", ProbeGas::Custom)
      .value("Helium", ProbeGas::Helium)
      .value("Hydrogen", ProbeGas::Hydrogen)
      .value("CO2", ProbeGas::CO2)
      .value("Argon", ProbeGas::Argon)
      .value("Nitrogen", ProbeGas::Nitrogen);

  py::class_<SurfaceMeshParams>(mod, "SurfaceMeshParams",
                                "Configuration for Connolly SES/SAS and Gaussian surface analysis.")
      .def(py::init<>())
      .def_readwrite("mode", &SurfaceMeshParams::mode)
      .def_readwrite("probe_gas", &SurfaceMeshParams::probe_gas)
      .def_readwrite("probe_radius", &SurfaceMeshParams::probe_radius)
      .def_readwrite("grid_spacing", &SurfaceMeshParams::grid_spacing)
      .def_readwrite("max_grid_dim", &SurfaceMeshParams::max_grid_dim)
      .def_readwrite("radius_scale", &SurfaceMeshParams::radius_scale)
      .def_readwrite("gaussian_isolevel", &SurfaceMeshParams::gaussian_isolevel)
      .def_readwrite("mesh_opacity", &SurfaceMeshParams::mesh_opacity)
      .def_readwrite("extract_mesh", &SurfaceMeshParams::extract_mesh)
      .def_readwrite("custom_radii", &SurfaceMeshParams::custom_radii);

  py::class_<SurfaceMeshResult>(mod, "SurfaceMeshResult",
                                "Porous surface area, volume, porosity, density, and mesh stats.")
      .def_readonly("surface_area_ang2", &SurfaceMeshResult::surface_area_ang2)
      .def_readonly("gravimetric_surface_area_m2g",
                    &SurfaceMeshResult::gravimetric_surface_area_m2g)
      .def_readonly("volumetric_surface_area_m2cm3",
                    &SurfaceMeshResult::volumetric_surface_area_m2cm3)
      .def_readonly("cell_volume_ang3", &SurfaceMeshResult::cell_volume_ang3)
      .def_readonly("solid_volume_ang3", &SurfaceMeshResult::solid_volume_ang3)
      .def_readonly("void_volume_ang3", &SurfaceMeshResult::void_volume_ang3)
      .def_readonly("accessible_volume_ang3", &SurfaceMeshResult::accessible_volume_ang3)
      .def_readonly("inaccessible_volume_ang3", &SurfaceMeshResult::inaccessible_volume_ang3)
      .def_readonly("connolly_open_volume_ang3", &SurfaceMeshResult::connolly_open_volume_ang3)
      .def_readonly("connolly_closed_volume_ang3", &SurfaceMeshResult::connolly_closed_volume_ang3)
      .def_readonly("total_porosity", &SurfaceMeshResult::total_porosity)
      .def_readonly("open_porosity", &SurfaceMeshResult::open_porosity)
      .def_readonly("closed_porosity", &SurfaceMeshResult::closed_porosity)
      .def_readonly("bulk_density_gcm3", &SurfaceMeshResult::bulk_density_gcm3)
      .def_readonly("skeletal_density_gcm3", &SurfaceMeshResult::skeletal_density_gcm3)
      .def_readonly("open_pore_channels", &SurfaceMeshResult::open_pore_channels)
      .def_readonly("closed_pore_cavities", &SurfaceMeshResult::closed_pore_cavities)
      .def_property_readonly("vertex_count",
                             [](const SurfaceMeshResult &res) { return res.mesh.vertices.size(); })
      .def_property_readonly("triangle_count", [](const SurfaceMeshResult &res) {
        return res.mesh.indices.size() / 3U;
      });

  mod.def(
      "compute_surface_mesh",
      [](const Cell &cell, const SurfaceMeshParams &params) {
        const py::gil_scoped_release release;
        return SurfaceMeshCalculator::analyze(cell, params);
      },
      py::arg("cell"), py::arg("params") = SurfaceMeshParams(),
      "Computes Connolly SES/SAS or Gaussian surface mesh and porous volume/area metrics.");

  py::class_<PorousAnalysisParams>(
      mod, "PorousAnalysisParams",
      "Configuration for porous network analysis (LCD/PLD, PSD, dimensionality, tortuosity).")
      .def(py::init<>())
      .def_readwrite("probe_gas", &PorousAnalysisParams::probe_gas)
      .def_readwrite("probe_radius", &PorousAnalysisParams::probe_radius)
      .def_readwrite("grid_spacing", &PorousAnalysisParams::grid_spacing)
      .def_readwrite("max_grid_dim", &PorousAnalysisParams::max_grid_dim)
      .def_readwrite("radius_scale", &PorousAnalysisParams::radius_scale)
      .def_readwrite("psd_bins", &PorousAnalysisParams::psd_bins)
      .def_readwrite("compute_psd", &PorousAnalysisParams::compute_psd)
      .def_readwrite("compute_tortuosity", &PorousAnalysisParams::compute_tortuosity)
      .def_readwrite("custom_radii", &PorousAnalysisParams::custom_radii);

  py::class_<PorousAnalysisResult>(mod, "PorousAnalysisResult",
                                   "LCD/PLD/D_if diameters, dimensionality, tortuosity, and PSD.")
      .def_readonly("lcd_ang", &PorousAnalysisResult::lcd_ang)
      .def_readonly("pld_ang", &PorousAnalysisResult::pld_ang)
      .def_readonly("dif_ang", &PorousAnalysisResult::dif_ang)
      .def_readonly("lcd_center", &PorousAnalysisResult::lcd_center)
      .def_readonly("channel_dimensionality", &PorousAnalysisResult::channel_dimensionality)
      .def_readonly("percolates_axis", &PorousAnalysisResult::percolates_axis)
      .def_readonly("tortuosity", &PorousAnalysisResult::tortuosity)
      .def_readonly("psd_histogram", &PorousAnalysisResult::psd_histogram)
      .def_readonly("cumulative_psd_histogram", &PorousAnalysisResult::cumulative_psd_histogram)
      .def_property_readonly("skeleton_segment_count", [](const PorousAnalysisResult &res) {
        return res.channel_skeleton.size();
      });

  mod.def(
      "analyze_porous_network",
      [](const Cell &cell, const PorousAnalysisParams &params) {
        const py::gil_scoped_release release;
        return PorousAnalyzer::analyze(cell, params);
      },
      py::arg("cell"), py::arg("params") = PorousAnalysisParams(),
      "Computes LCD/PLD/D_if, Gelb-Gubbins PSD, percolation dimensionality (0D-3D), and "
      "tortuosity.");

  py::enum_<DXACrystalStructure>(mod, "DXACrystalStructure",
                                 "Target crystal structure for Dislocation Extraction Analysis.")
      .value("Auto", DXACrystalStructure::Auto)
      .value("FCC", DXACrystalStructure::FCC)
      .value("BCC", DXACrystalStructure::BCC)
      .value("HCP", DXACrystalStructure::HCP);

  py::enum_<DislocationType>(mod, "DislocationType",
                             "Crystallographic Burgers-vector dislocation family.")
      .value("Other", DislocationType::Other)
      .value("FCC_Perfect_110", DislocationType::FCC_Perfect_110)
      .value("FCC_Shockley_112", DislocationType::FCC_Shockley_112)
      .value("FCC_StairRod_110", DislocationType::FCC_StairRod_110)
      .value("FCC_Hirth_100", DislocationType::FCC_Hirth_100)
      .value("FCC_Frank_111", DislocationType::FCC_Frank_111)
      .value("BCC_Half111", DislocationType::BCC_Half111)
      .value("BCC_100", DislocationType::BCC_100)
      .value("BCC_110", DislocationType::BCC_110)
      .value("HCP_Basal_a", DislocationType::HCP_Basal_a)
      .value("HCP_Pyramidal_ca", DislocationType::HCP_Pyramidal_ca)
      .value("HCP_Prismatic_c", DislocationType::HCP_Prismatic_c);

  py::class_<DXAParams>(mod, "DXAParams", "Configuration for Dislocation Extraction Analysis.")
      .def(py::init<>())
      .def_readwrite("crystal_structure", &DXAParams::crystal_structure)
      .def_readwrite("ptm_rmsd_cutoff", &DXAParams::ptm_rmsd_cutoff)
      .def_readwrite("max_trial_circuit_size", &DXAParams::max_trial_circuit_size)
      .def_readwrite("line_smoothing_factor", &DXAParams::line_smoothing_factor)
      .def_readwrite("smoothing_iterations", &DXAParams::smoothing_iterations)
      .def_readwrite("tube_radius", &DXAParams::tube_radius);

  py::class_<DislocationSegment>(mod, "DislocationSegment",
                                 "Extracted dislocation line segment and Burgers vector.")
      .def_readonly("id", &DislocationSegment::id)
      .def_readonly("type", &DislocationSegment::type)
      .def_readonly("burgers_vector_crystal", &DislocationSegment::burgers_vector_crystal)
      .def_readonly("burgers_vector_spatial", &DislocationSegment::burgers_vector_spatial)
      .def_readonly("length_ang", &DislocationSegment::length_ang)
      .def_readonly("is_closed_loop", &DislocationSegment::is_closed_loop)
      .def_readonly("points", &DislocationSegment::points)
      .def_readonly("color", &DislocationSegment::color);

  py::class_<DislocationJunction>(mod, "DislocationJunction",
                                  "Dislocation network junction with Frank's rule net Burgers.")
      .def_readonly("position", &DislocationJunction::position)
      .def_readonly("incident_segment_ids", &DislocationJunction::incident_segment_ids)
      .def_readonly("net_burgers_crystal", &DislocationJunction::net_burgers_crystal);

  py::class_<DXAResult>(mod, "DXAResult",
                        "Dislocation Extraction Analysis (DXA) network and density summary.")
      .def_readonly("detected_structure", &DXAResult::detected_structure)
      .def_readonly("lattice_constant_ang", &DXAResult::lattice_constant_ang)
      .def_readonly("total_line_length_ang", &DXAResult::total_line_length_ang)
      .def_readonly("dislocation_density_m2", &DXAResult::dislocation_density_m2)
      .def_readonly("segments", &DXAResult::segments)
      .def_readonly("junctions", &DXAResult::junctions)
      .def_readonly("length_by_type_ang", &DXAResult::length_by_type_ang)
      .def_readonly("atom_defect_mask", &DXAResult::atom_defect_mask)
      .def_readonly("defect_atom_count", &DXAResult::defect_atom_count)
      .def_property_readonly("tube_count",
                             [](const DXAResult &res) { return res.dislocation_tubes.size(); });

  mod.def(
      "compute_dxa",
      [](Cell &cell, const DXAParams &params, bool write_property) {
        const py::gil_scoped_release release;
        if (write_property) {
          return DXACalculator::analyzeAndWriteProperties(cell, params);
        }
        return DXACalculator::analyze(cell, params);
      },
      py::arg("cell"), py::arg("params") = DXAParams(), py::arg("write_property") = true,
      "Runs Dislocation Extraction Analysis (DXA) and optionally writes dxa.defect_mask.");
}
