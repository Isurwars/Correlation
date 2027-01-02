/**
 * @file analysis_bindings.cpp
 * @brief Pybind11 bindings for correlation::analysis types.
 *
 * Exposes (in dependency order):
 *   - AnalysisSettings
 *   - Histogram
 *   - StructureAnalyzer
 *   - TrajectoryAnalyzer
 *   - DistributionFunctions  (including static compute_mean)
 */

#include "analysis_bindings.hpp"

#include "analysis/DistributionFunctions.hpp"
#include "analysis/StructuralElectronicCorrelation.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "analysis/TrajectoryAnalyzer.hpp"
#include "calculators/order/LocalEntropyCalculator.hpp"
#include "calculators/order/TenWoldeFrenkelCalculator.hpp"
#include "calculators/order/TetrahedralCalculator.hpp"
#include "calculators/scattering/TDOSCalculator.hpp"
#include "calculators/spatial/G6Calculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Smoothing.hpp"

#include <algorithm>
#include <cmath>
#include <pybind11/functional.h>
#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <stdexcept>
#include <utility>

namespace py = pybind11;
using correlation::real_t;
using namespace correlation::analysis;
using namespace correlation::core;
using namespace correlation::math;

namespace {
[[nodiscard]] BondCutoffRange parseCutoffRange(const py::handle &cell) {
  if (py::isinstance<BondCutoffRange>(cell)) {
    return cell.cast<BondCutoffRange>();
  }
  if (py::isinstance<py::tuple>(cell) || py::isinstance<py::list>(cell)) {
    const auto pair = cell.cast<std::pair<real_t, real_t>>();
    return BondCutoffRange{.min_sq = pair.first, .max_sq = pair.second};
  }
  const auto max_val = cell.cast<real_t>();
  return BondCutoffRange{.min_sq = static_cast<real_t>(0.0), .max_sq = max_val};
}

BondCutoffMatrix parseBondCutoffMatrix(const py::object &bond_cutoffs_obj) {
  if (bond_cutoffs_obj.is_none()) {
    return BondCutoffMatrix{};
  }
  if (!py::isinstance<py::sequence>(bond_cutoffs_obj)) {
    throw py::type_error("Bond cutoff matrix must be a 2D sequence of cutoff ranges or numbers.");
  }

  const auto list_2d = bond_cutoffs_obj.cast<py::sequence>();
  const size_t num_rows = list_2d.size();
  if (num_rows == 0) {
    return BondCutoffMatrix{};
  }

  if (!py::isinstance<py::sequence>(list_2d[0])) {
    throw py::type_error("Bond cutoff matrix must be a 2D sequence of cutoff ranges or numbers.");
  }
  const auto first_row = list_2d[0].cast<py::sequence>();
  const size_t num_cols = first_row.size();

  BondCutoffMatrix cutoffs(num_rows, num_cols);

  for (size_t i = 0; i < num_rows; ++i) {
    const auto &row_obj = list_2d[i];
    if (!py::isinstance<py::sequence>(row_obj)) {
      throw py::type_error("Bond cutoff matrix must be a 2D sequence of cutoff ranges or numbers.");
    }
    const auto row_seq = row_obj.cast<py::sequence>();
    if (row_seq.size() != num_cols) {
      throw py::value_error("All rows in bond cutoff matrix must have identical length.");
    }

    for (size_t j = 0; j < num_cols; ++j) {
      const auto range = parseCutoffRange(row_seq[j]);
      if (range.min_sq < 0.0 || range.max_sq < 0.0) {
        throw py::value_error("Bond cutoff bounds cannot be negative.");
      }
      if (range.min_sq > range.max_sq) {
        throw py::value_error("Minimum bond cutoff cannot be greater than maximum bond cutoff.");
      }
      cutoffs[i][j] = range;
    }
  }
  return cutoffs;
}
} // namespace

void init_analysis(py::module_ &mod) {

  // ------------------------------------------------------------------
  // VDOSWindowType
  // ------------------------------------------------------------------
  py::enum_<VDOSWindowType>(mod, "VDOSWindowType",
                            "Time-domain tapering half-window for VDOS cosine transform.")
      .value("Hann", VDOSWindowType::Hann, "Half-Hann window (default).")
      .value("Blackman", VDOSWindowType::Blackman, "Half-Blackman window.")
      .value("Gaussian", VDOSWindowType::Gaussian, "Half-Gaussian window (3-sigma).")
      .value("None", VDOSWindowType::None, "Unwindowed rectangular cutoff.");

  py::enum_<LDOSBroadeningKernel>(mod, "LDOSBroadeningKernel",
                                  "Spectral convolution kernel for electronic LDOS/TDOS.")
      .value("None", LDOSBroadeningKernel::None, "No additional broadening.")
      .value("Gaussian", LDOSBroadeningKernel::Gaussian, "Normalized Gaussian broadening.")
      .value("Lorentzian", LDOSBroadeningKernel::Lorentzian, "Normalized Lorentzian broadening.");

  py::enum_<CouplingEstimationMode>(mod, "CouplingEstimationMode",
                                    "Strategy for MLIP electron-phonon coupling estimation.")
      .value("TrajectoryFluctuation", CouplingEstimationMode::TrajectoryFluctuation,
             "Fast trajectory-fluctuation regression of dN_i(E_F) vs displacements.")
      .value("FiniteDisplacement", CouplingEstimationMode::FiniteDisplacement,
             "Deterministic central-difference +/- delta perturbations per species.");

  py::class_<ElectronicDiagnostics>(mod, "ElectronicDiagnostics",
                                    "Electronic structure diagnostics from LDOS/TDOS.")
      .def(py::init<>())
      .def_readwrite("fermi_dos_total", &ElectronicDiagnostics::fermi_dos_total)
      .def_readwrite("band_gap", &ElectronicDiagnostics::band_gap)
      .def_readwrite("vbm_energy", &ElectronicDiagnostics::vbm_energy)
      .def_readwrite("cbm_energy", &ElectronicDiagnostics::cbm_energy)
      .def_readwrite("fermi_dos_species", &ElectronicDiagnostics::fermi_dos_species)
      .def_property_readonly(
          "per_atom_fermi_dos",
          [](const ElectronicDiagnostics &diag) -> py::array_t<real_t> {
            return py::array_t<real_t>(static_cast<py::ssize_t>(diag.per_atom_fermi_dos.size()),
                                       diag.per_atom_fermi_dos.data());
          },
          "Per-atom Fermi-level LDOS N_i(E_F) as a 1D NumPy array.")
      .def_readwrite("is_metallic", &ElectronicDiagnostics::is_metallic)
      .def_readwrite("has_electronic_dos", &ElectronicDiagnostics::has_electronic_dos);

  py::class_<SuperconductingDiagnostics>(
      mod, "SuperconductingDiagnostics",
      "Superconducting screening diagnostics from Eliashberg alpha^2F(omega).")
      .def(py::init<>())
      .def_readwrite("lambda_ep", &SuperconductingDiagnostics::lambda)
      .def_readwrite("omega_log_mev", &SuperconductingDiagnostics::omega_log_mev)
      .def_readwrite("omega_log_k", &SuperconductingDiagnostics::omega_log_k)
      .def_readwrite("omega_2_mev", &SuperconductingDiagnostics::omega_2_mev)
      .def_readwrite("tc_mcmillan_k", &SuperconductingDiagnostics::tc_mcmillan_k)
      .def_readwrite("tc_allen_dynes_k", &SuperconductingDiagnostics::tc_allen_dynes_k)
      .def_readwrite("mu_star", &SuperconductingDiagnostics::mu_star)
      .def_readwrite("has_eliashberg", &SuperconductingDiagnostics::has_eliashberg);

  // ------------------------------------------------------------------
  // BondCutoffRange
  // ------------------------------------------------------------------
  py::class_<BondCutoffRange>(mod, "BondCutoffRange",
                              "Squared minimum and maximum bond distance cutoff bounds.")
      .def(py::init<>())
      .def(py::init([](real_t min_sq, real_t max_sq) {
             if (min_sq < 0.0 || max_sq < 0.0) {
               throw py::value_error("Bond cutoff bounds cannot be negative.");
             }
             if (min_sq > max_sq) {
               throw py::value_error(
                   "Minimum bond cutoff cannot be greater than maximum bond cutoff.");
             }
             return BondCutoffRange{.min_sq = min_sq, .max_sq = max_sq};
           }),
           py::arg("min_sq"), py::arg("max_sq"))
      .def_readwrite("min_sq", &BondCutoffRange::min_sq)
      .def_readwrite("max_sq", &BondCutoffRange::max_sq)
      .def("__repr__", [](const BondCutoffRange &range) {
        return "<BondCutoffRange min_sq=" + std::to_string(range.min_sq) +
               " max_sq=" + std::to_string(range.max_sq) + ">";
      });

  py::enum_<correlation::mlip::MLIPBackend>(
      mod, "MLIPBackend", "Supported Machine Learning Interatomic Potential inference backends.")
      .value("Auto", correlation::mlip::MLIPBackend::Auto,
             "Auto-detect backend from file magic bytes or extension.")
      .value("OrbV3", correlation::mlip::MLIPBackend::OrbV3,
             "Native C++23 ORB-v3 + LDOSHead engine (.bin).")
      .value("Mace", correlation::mlip::MLIPBackend::Mace,
             "LibTorch MACE TorchScript engine (.model / .pt).")
      .value("TorchGNN", correlation::mlip::MLIPBackend::TorchGNN,
             "LibTorch generic TorchScript GNN engine (.pt).");

  // ------------------------------------------------------------------
  // AnalysisSettings
  // ------------------------------------------------------------------
  py::class_<AnalysisSettings>(mod, "AnalysisSettings",
                               "Configuration bag for all distribution-function calculations.\n\n"
                               "All parameters have sensible defaults so only the fields you want\n"
                               "to override need to be set.")
      .def(py::init<>())
      // Radial
      .def_readwrite("r_max", &AnalysisSettings::r_max,
                     "Maximum radius for RDF calculations (Å). Default 20.0.")
      .def_readwrite("r_bin_width", &AnalysisSettings::r_bin_width,
                     "Bin width for radial distributions (Å). Default 0.02.")
      .def_readwrite("r_int_max", &AnalysisSettings::r_int_max,
                     "Cutoff for integration-based properties (Å). Default 10.0.")
      // Reciprocal space
      .def_readwrite("q_max", &AnalysisSettings::q_max,
                     "Maximum momentum transfer for S(Q) (Å⁻¹). Default 20.0.")
      .def_readwrite("q_bin_width", &AnalysisSettings::q_bin_width,
                     "Bin width for S(Q) (Å⁻¹). Default 0.02.")
      .def_readwrite("sq_exact_direct", &AnalysisSettings::sq_exact_direct,
                     "Force exact full reciprocal-space S(Q) for large cells (>= 1000 atoms).")
      // Angular
      .def_readwrite("angle_bin_width", &AnalysisSettings::angle_bin_width,
                     "Bin width for bond angle distributions (°). Default 1.0.")
      .def_readwrite("dihedral_bin_width", &AnalysisSettings::dihedral_bin_width,
                     "Bin width for dihedral distributions (°). Default 1.0.")
      // Rings
      .def_readwrite("max_ring_size", &AnalysisSettings::max_ring_size,
                     "Maximum ring size to search for. Default 8.")
      // Calculator selection
      .def_readwrite("active_calculators", &AnalysisSettings::active_calculators,
                     "Dict mapping calculator IDs to enabled state.\n"
                     "Empty dict means all calculators are enabled.")
      // Smoothing
      .def_readwrite("smoothing", &AnalysisSettings::smoothing,
                     "Whether to apply post-processing smoothing. Default True.")
      .def_readwrite("smoothing_sigma", &AnalysisSettings::smoothing_sigma,
                     "Gaussian smoothing standard deviation. Default 0.1.")
      .def_readwrite("smoothing_kernel", &AnalysisSettings::smoothing_kernel,
                     "Kernel used for smoothing (KernelType enum). Default KernelType.Gaussian.")
      // Local Entropy
      .def_readwrite("lef_cutoff", &AnalysisSettings::lef_cutoff,
                     "Cutoff radius for local entropy integration (Å). Default 5.0.")
      .def_readwrite("lef_sigma", &AnalysisSettings::lef_sigma,
                     "Gaussian sigma for local entropy smoothing (Å). Default 0.2.")
      // Hyperuniformity & Dynamics
      .def_readwrite("hyperuniformity_samples", &AnalysisSettings::hyperuniformity_samples,
                     "Number of random sampling points for hyperuniformity. Default 10000.")
      .def_readwrite("vacf_max_lag", &AnalysisSettings::vacf_max_lag,
                     "Maximum VACF lag frames (-1 = half trajectory). Default -1.")
      .def_readwrite("vdos_window", &AnalysisSettings::vdos_window,
                     "Time-domain window for VDOS (VDOSWindowType). Default VDOSWindowType.Hann.")
      .def_readwrite("vdos_zero_pad", &AnalysisSettings::vdos_zero_pad,
                     "Zero-padding multiplier for VDOS FFT (>= 1). Default 4.")
      // MLIP Engine Options
      .def_readwrite("mlip_backend", &AnalysisSettings::mlip_backend,
                     "MLIP inference backend (MLIPBackend). Default MLIPBackend.Auto.")
      .def_readwrite("mlip_model_path", &AnalysisSettings::mlip_model_path,
                     "Optional path to MLIP/LDOS model weight file.")
      .def_readwrite("mlip_device", &AnalysisSettings::mlip_device,
                     "Target compute device for MLIP inference ('cpu', 'cuda', 'cuda:0').")
      .def_readwrite("mlip_cutoff", &AnalysisSettings::mlip_cutoff,
                     "Neighbor cutoff override in Å (<= 0 uses model default). Default 0.0.")
      .def(
          "is_active",
          [](const AnalysisSettings &settings, const std::string &idx) {
            return settings.isActive(idx);
          },
          py::arg("idx"), "Return True if the given calculator index is enabled.");

  // ------------------------------------------------------------------
  // Histogram
  // ------------------------------------------------------------------
  py::class_<Histogram>(mod, "Histogram",
                        "Container for a single calculated distribution function.")
      .def_readonly("title", &Histogram::title, "Descriptive title.")
      .def_readonly("x_label", &Histogram::x_label, "X-axis label.")
      .def_readonly("y_label", &Histogram::y_label, "Y-axis label.")
      .def_readonly("x_unit", &Histogram::x_unit, "X-axis physical unit (e.g. 'Å').")
      .def_readwrite("bins", &Histogram::bins, "List of bin center coordinates.")
      .def_readwrite("partials", &Histogram::partials,
                     "Dict mapping partial key (e.g. 'Si-O') to y-values.")
      .def_readwrite("smoothed_partials", &Histogram::smoothed_partials,
                     "Dict mapping partial key to smoothed y-values.")
      .def_readwrite("variances", &Histogram::variances,
                     "Dict mapping partial key to unbiased sample variance across frames.")
      .def_readwrite("smoothed_variances", &Histogram::smoothed_variances,
                     "Dict mapping partial key to smoothed variance (smoothed_sigma^2).")
      .def_readwrite("compute_count", &Histogram::compute_count,
                     "Number of frames/contributions accumulated in this histogram.")
      .def(
          "get_bins_numpy",
          [](const Histogram &hist) -> py::array_t<real_t> {
            return py::array_t<real_t>(static_cast<py::ssize_t>(hist.bins.size()),
                                       hist.bins.data());
          },
          "Return x-axis bins as a NumPy array (copy).")
      .def(
          "get_partial_numpy",
          [](const Histogram &hist, const std::string &key) -> py::array_t<real_t> {
            const auto iter = hist.partials.find(key);
            if (iter == hist.partials.end()) {
              throw std::runtime_error("Partial key not found: " + key);
            }
            return py::array_t<real_t>(static_cast<py::ssize_t>(iter->second.size()),
                                       iter->second.data());
          },
          py::arg("key"), "Return a specific partial distribution as a NumPy array.")
      .def(
          "get_smoothed_partial_numpy",
          [](const Histogram &hist, const std::string &key) -> py::array_t<real_t> {
            const auto iter = hist.smoothed_partials.find(key);
            if (iter == hist.smoothed_partials.end()) {
              throw std::runtime_error("Smoothed partial key not found: " + key);
            }
            return py::array_t<real_t>(static_cast<py::ssize_t>(iter->second.size()),
                                       iter->second.data());
          },
          py::arg("key"), "Return a specific smoothed partial distribution as a NumPy array.")
      .def(
          "get_variance_numpy",
          [](const Histogram &hist, const std::string &key) -> py::array_t<real_t> {
            const auto iter = hist.variances.find(key);
            if (iter == hist.variances.end()) {
              throw std::runtime_error("Variance key not found: " + key);
            }
            return py::array_t<real_t>(static_cast<py::ssize_t>(iter->second.size()),
                                       iter->second.data());
          },
          py::arg("key"), "Return a specific partial variance as a NumPy array.")
      .def(
          "get_smoothed_variance_numpy",
          [](const Histogram &hist, const std::string &key) -> py::array_t<real_t> {
            const auto iter = hist.smoothed_variances.find(key);
            if (iter == hist.smoothed_variances.end()) {
              throw std::runtime_error("Smoothed variance key not found: " + key);
            }
            return py::array_t<real_t>(static_cast<py::ssize_t>(iter->second.size()),
                                       iter->second.data());
          },
          py::arg("key"), "Return a specific smoothed partial variance as a NumPy array.")
      .def(
          "get_std_numpy",
          [](const Histogram &hist, const std::string &key) -> py::array_t<real_t> {
            const auto iter = hist.variances.find(key);
            if (iter == hist.variances.end()) {
              throw std::runtime_error("Variance key not found: " + key);
            }
            py::array_t<real_t> out(static_cast<py::ssize_t>(iter->second.size()));
            auto *ptr = out.mutable_data();
            for (size_t i = 0; i < iter->second.size(); ++i) {
              ptr[i] = std::sqrt(std::max(static_cast<real_t>(0.0), iter->second[i]));
            }
            return out;
          },
          py::arg("key"),
          "Return a specific partial standard deviation (sqrt(var)) as a NumPy array.");

  // ------------------------------------------------------------------
  // StructureAnalyzer
  // ------------------------------------------------------------------
  py::class_<StructureAnalyzer>(
      mod, "StructureAnalyzer",
      "Computes pairwise distances, bond angles, and dihedral angles\n"
      "for a single simulation cell (frame).\n\n"
      "The tensors are indexed by element type: distances[e1][e2][pair_idx],\n"
      "angles[center][e1][e2][angle_idx], dihedrals[e1][e2][e3][e4][idx].")
      .def(py::init([](Cell &cell, real_t cutoff, const py::object &bond_cutoffs_obj,
                       bool ignore_periodic_self_interactions) {
             const BondCutoffMatrix cutoffs = parseBondCutoffMatrix(bond_cutoffs_obj);
             return std::make_unique<StructureAnalyzer>(cell, cutoff, cutoffs,
                                                        ignore_periodic_self_interactions);
           }),
           py::arg("cell"), py::arg("cutoff"), py::arg("bond_cutoffs_sq"),
           py::arg("ignore_periodic_self_interactions") = true,
           "Construct and immediately compute all pair data.\n\n"
           "Parameters\n----------\n"
           "cell : Cell\n"
           "    The periodic simulation cell.\n"
           "cutoff : float\n"
           "    Neighbor search cutoff radius (Å).\n"
           "bond_cutoffs_sq : list[list[BondCutoffRange]] | list[list[tuple]] | list[list[float]]\n"
           "    Per-element-pair bond cutoffs.\n"
           "ignore_periodic_self_interactions : bool\n"
           "    If True, atoms do not interact with their own periodic images.")
      .def("raw_histograms", &StructureAnalyzer::rawHistograms,
           py::return_value_policy::reference_internal,
           "3D tensor of raw distance histogram bins [e1][e2][bin_idx].");

  // ------------------------------------------------------------------
  // TrajectoryAnalyzer
  // ------------------------------------------------------------------
  py::class_<TrajectoryAnalyzer>(
      mod, "TrajectoryAnalyzer",
      "Orchestrates structural analysis across multiple frames of a trajectory.\n\n"
      "Provides per-frame StructureAnalyzer factories and trajectory metadata.")
      .def(py::init([](Trajectory &trajectory, real_t neighbor_cutoff,
                       const py::object &bond_cutoffs_obj, size_t start_frame, long long end_frame,
                       bool ignore_periodic_self_interactions,
                       const std::function<void(float, const std::string &)> &progress_callback) {
             const BondCutoffMatrix cutoffs = parseBondCutoffMatrix(bond_cutoffs_obj);
             return std::make_unique<TrajectoryAnalyzer>(
                 trajectory, neighbor_cutoff, cutoffs, StartFrame{start_frame},
                 EndFrame{static_cast<size_t>(end_frame)}, ignore_periodic_self_interactions,
                 progress_callback);
           }),
           py::arg("trajectory"), py::arg("neighbor_cutoff"), py::arg("bond_cutoffs"),
           py::arg("start_frame") = 0, py::arg("end_frame") = -1LL,
           py::arg("ignore_periodic_self_interactions") = true,
           py::arg("progress_callback") = nullptr,
           "Construct a TrajectoryAnalyzer.\n\n"
           "Parameters\n----------\n"
           "trajectory : Trajectory\n"
           "    The trajectory to analyze.\n"
           "neighbor_cutoff : float\n"
           "    Global neighbor search cutoff radius (Å).\n"
           "bond_cutoffs : list[list[BondCutoffRange]] | list[list[tuple]] | list[list[float]]\n"
           "    Per-element-pair bond cutoffs (Å).\n"
           "start_frame : int, optional\n"
           "    Index of the first frame to analyze. Default 0.\n"
           "end_frame : int, optional\n"
           "    Index of the last frame (-1 for all). Default -1.\n"
           "ignore_periodic_self_interactions : bool, optional\n"
           "    Skip atom–own-image interactions. Default True.\n"
           "progress_callback : callable, optional\n"
           "    Called with (fraction: float, message: str) during computation.")
      .def("get_num_frames", &TrajectoryAnalyzer::getNumFrames,
           "Total number of frames in the analysis window.")
      .def("get_start_frame", &TrajectoryAnalyzer::getStartFrame,
           "Index of the first frame being analyzed.")
      .def("get_time_step", &TrajectoryAnalyzer::getTimeStep,
           "Time step between frames (from trajectory metadata).")
      .def("get_neighbor_cutoff", &TrajectoryAnalyzer::getNeighborCutoff,
           "Global neighbor search cutoff radius (Å).")
      .def(
          "create_analyzer",
          [](const TrajectoryAnalyzer &trajectory_analyser, size_t frame_idx) {
            return trajectory_analyser.createAnalyzer(frame_idx);
          },
          py::arg("frame_idx"), "Create a StructureAnalyzer for the given frame index.");

  // ------------------------------------------------------------------
  // DistributionFunctions
  // ------------------------------------------------------------------
  py::class_<DistributionFunctions>(
      mod, "DistributionFunctions",
      "Manager for distribution function calculations (RDF, PAD, S(Q), …).\n\n"
      "This is the primary analysis object. Construct it with a Cell (or obtain\n"
      "a trajectory-averaged instance via compute_mean), then call the desired\n"
      "calculate_* methods, and retrieve results via get_histogram().\n\n"
      ".. note::\n"
      "   The DistributionFunctions holds an internal reference to the Cell\n"
      "   passed at construction. The Cell (and owning Trajectory) must remain\n"
      "   alive for the lifetime of this object.")
      .def(
          py::init([](Cell &cell, real_t cutoff, const py::object &bond_cutoffs_obj) {
            const BondCutoffMatrix cutoffs = parseBondCutoffMatrix(bond_cutoffs_obj);
            return std::make_unique<DistributionFunctions>(cell, cutoff, cutoffs);
          }),
          py::arg("cell"), py::arg("cutoff") = 0.0, py::arg("bond_cutoffs") = py::none(),
          "Construct a DistributionFunctions for a single Cell.\n\n"
          "Parameters\n----------\n"
          "cell : Cell\n"
          "    The simulation cell to analyze.\n"
          "cutoff : float, optional\n"
          "    Neighbor search cutoff (Å). 0 uses a heuristic. Default 0.0.\n"
          "bond_cutoffs : list[list[BondCutoffRange]] | list[list[tuple]] | list[list[float]], optional\n"
          "    Per-element-pair bond cutoffs. Default is None (auto).")

      // Accessors
      .def(
          "get_histogram",
          [](const DistributionFunctions &dists, const std::string &name) -> const Histogram & {
            return dists.getHistogram(name);
          },
          py::arg("name"), py::return_value_policy::reference_internal,
          "Return the Histogram for the given key (e.g. 'g(r)', 'S(Q)').\n"
          "Raises KeyError if the histogram has not been calculated.")
      .def(
          "get_all_histograms",
          [](const DistributionFunctions &dists) -> const std::map<std::string, Histogram> & {
            return dists.getAllHistograms();
          },
          py::return_value_policy::reference_internal,
          "Return a dict of all calculated histograms.")
      .def("get_available_histograms", &DistributionFunctions::getAvailableHistograms,
           "Return a list of names for all currently available histograms.")
      .def(
          "get_ashcroft_weights",
          [](const DistributionFunctions &dists) -> const std::map<std::string, real_t> & {
            return dists.getAshcroftWeights();
          },
          py::return_value_policy::reference_internal,
          "Return the Ashcroft-Langreth weights used for S(Q) partials.")
      .def("get_diffusion_coefficient_msd", &DistributionFunctions::getDiffusionCoefficientMSD,
           "Get the self-diffusion coefficient computed from MSD (Å²/fs).")
      .def("get_diffusion_coefficient_vacf", &DistributionFunctions::getDiffusionCoefficientVACF,
           "Get the self-diffusion coefficient computed from VACF (Å²/fs).")
      .def("get_relaxation_time", &DistributionFunctions::getRelaxationTime,
           "Get the relaxation time computed from normalized VACF (fs).")
      .def("get_deborah_number", &DistributionFunctions::getDeborahNumber,
           "Get the Deborah number.")
      .def("get_hyperuniformity_beta", &DistributionFunctions::getHyperuniformityBeta,
           "Get the real-space number variance scaling exponent β (σ²_N(R) ∝ R^β).")
      .def("get_hyperuniformity_chi_h", &DistributionFunctions::getHyperuniformityChiH,
           "Get the large-R asymptotic hyperuniformity index χ_H(R_max).")
      .def("get_hyperuniformity_h_index", &DistributionFunctions::getHyperuniformityHIndex,
           "Get the Torquato-Stillinger index H = S(0⁺) / S(q_peak).")
      .def("get_hyperuniformity_alpha", &DistributionFunctions::getHyperuniformityAlpha,
           "Get the low-q structure factor scaling exponent α (S(q) ∝ q^α).")

      // Calculations
      .def(
          "calculate_rdf",
          [](DistributionFunctions &dists, real_t r_max, real_t bin_width) {
            dists.calculateRDF({.r_max = r_max, .r_bin_width = bin_width});
          },
          py::arg("r_max") = static_cast<real_t>(20.0),
          py::arg("bin_width") = static_cast<real_t>(0.05),
          "Calculate g(r), J(r), and G(r).\n\n"
          "Parameters\n----------\n"
          "r_max : float\n    Maximum radius (Å). Default 20.0.\n"
          "bin_width : float\n    Histogram bin width (Å). Default 0.05.")
      .def("calculate_pad", &DistributionFunctions::calculatePAD,
           py::arg("bin_width") = static_cast<real_t>(0.25),
           "Calculate the Plane Angle Distribution (PAD).\n\n"
           "bin_width : float\n    Angular bin width (°). Default 0.25.")
      .def("calculate_dad", &DistributionFunctions::calculateDAD,
           py::arg("bin_width") = static_cast<real_t>(0.25),
           "Calculate the Dihedral Angle Distribution (DAD).\n\n"
           "bin_width : float\n    Angular bin width (°). Default 0.25.")
      .def(
          "calculate_vacf",
          [](DistributionFunctions &dists, const Trajectory &traj, int max_correlation_frames,
             size_t start_frame, size_t end_frame) {
            dists.calculateVACF(traj, MaxFrames{max_correlation_frames}, StartFrame{start_frame},
                                EndFrame{end_frame});
          },
          py::arg("traj"), py::arg("max_correlation_frames") = -1, py::arg("start_frame") = 0,
          py::arg("end_frame") = static_cast<size_t>(-1),
          "Calculate the Velocity Autocorrelation Function (VACF).\n\n"
          "Parameters\n----------\n"
          "traj : Trajectory\n    Trajectory with pre-calculated velocities.\n"
          "max_correlation_frames : int\n    Max lag frames (-1 = half trajectory).\n"
          "start_frame : int\n    First frame to include. Default 0.\n"
          "end_frame : int\n    Last frame (exclusive). Default all.")
      .def(
          "calculate_vdos",
          [](DistributionFunctions &dists, VDOSWindowType window_type, size_t zero_pad_factor,
             real_t max_freq) { dists.calculateVDOS(window_type, zero_pad_factor, max_freq); },
          py::arg("window_type") = VDOSWindowType::Hann, py::arg("zero_pad_factor") = 4,
          py::arg("max_freq") = static_cast<real_t>(-1.0),
          "Calculate the real-frequency Vibrational Density of States (VDOS, ν >= 0) from VACF.\n"
          "Requires calculate_vacf() to have been called first.")
      .def(
          "calculate_xrd",
          [](DistributionFunctions &dists, real_t wave_length, real_t theta_min, real_t theta_max,
             real_t bin_width) {
            dists.calculateXRD(XRDParams{
                .lambda = wave_length,
                .theta_min = theta_min,
                .theta_max = theta_max,
                .bin_width = bin_width,
            });
          },
          py::arg("lambda") = static_cast<real_t>(1.5406),
          py::arg("theta_min") = static_cast<real_t>(5.0),
          py::arg("theta_max") = static_cast<real_t>(90.0),
          py::arg("bin_width") = static_cast<real_t>(1.0),
          "Calculate the X-Ray Diffraction (XRD) pattern.\n\n"
          "Parameters\n----------\n"
          "lambda : float\n    X-ray wavelength (Å). Default 1.5406 (Cu Kα).\n"
          "theta_min : float\n    Minimum 2θ angle (°). Default 5.0.\n"
          "theta_max : float\n    Maximum 2θ angle (°). Default 90.0.\n"
          "bin_width : float\n    2θ bin width (°). Default 1.0.")
      .def("calculate_cn", &DistributionFunctions::calculateCoordinationNumber,
           "Calculate the Coordination Number (CN) distribution.\n"
           "Requires neighbors to have been computed (non-zero cutoff).")
      .def(
          "calculate_twf",
          [](DistributionFunctions &dists, real_t chi_cut, size_t nconn_min) {
            const auto params = correlation::calculators::TenWoldeFrenkelParams{
                .chi_cut = chi_cut,
                .nconn_min = nconn_min,
            };
            auto hist = correlation::calculators::TenWoldeFrenkelCalculator::calculate(
                dists.cell(), dists.neighbors(), params);
            dists.addHistogram("TWF_Nconn", std::move(hist));
          },
          py::arg("chi_cut") = static_cast<real_t>(0.7), py::arg("nconn_min") = 7,
          "Calculate Ten Wolde-Frenkel bond coherence distribution (TWF_Nconn).")
      .def(
          "calculate_tetrahedral_order",
          [](DistributionFunctions &dists, size_t num_bins, real_t min_domain, real_t max_domain) {
            const auto params = correlation::calculators::TetrahedralParams{
                .num_bins = num_bins,
                .min_domain = min_domain,
                .max_domain = max_domain,
            };
            auto hist = correlation::calculators::TetrahedralCalculator::calculate(
                dists.cell(), dists.neighbors(), params);
            dists.addHistogram("Q_tet", std::move(hist));
          },
          py::arg("num_bins") = 50, py::arg("min_domain") = static_cast<real_t>(0.0),
          py::arg("max_domain") = static_cast<real_t>(1.0),
          "Calculate Chau-Hardwick tetrahedral order parameter distribution (Q_tet).")
      .def(
          "calculate_local_entropy",
          [](DistributionFunctions &dists, real_t cutoff, real_t sigma) {
            const auto params = correlation::calculators::LocalEntropyParams{
                .cutoff = cutoff,
                .sigma = sigma,
            };
            auto hist = correlation::calculators::LocalEntropyCalculator::calculate(
                dists.cell(), dists.neighbors(), params);
            dists.addHistogram("s2", std::move(hist));
          },
          py::arg("cutoff") = static_cast<real_t>(5.0), py::arg("sigma") = static_cast<real_t>(0.2),
          "Calculate Local Entropic Fingerprint distribution (s2).")
      .def(
          "calculate_g6",
          [](DistributionFunctions &dists, real_t r_max, real_t r_bin_width) {
            auto hist = correlation::calculators::G6Calculator::calculate(
                dists.cell(), dists.neighbors(), r_max, r_bin_width);
            dists.addHistogram("G6_r", std::move(hist));
          },
          py::arg("r_max") = static_cast<real_t>(10.0),
          py::arg("r_bin_width") = static_cast<real_t>(0.05),
          "Calculate radial bond-orientational correlation function (G6_r).")

      // Smoothing
      .def(
          "smooth",
          [](DistributionFunctions &dists, const std::string &name, real_t sigma,
             KernelType kernel) { dists.smooth(name, sigma, kernel); },
          py::arg("name"), py::arg("sigma"), py::arg("kernel") = KernelType::Gaussian,
          "Smooth a specific histogram.\n\n"
          "Parameters\n----------\n"
          "name : str\n    Histogram name (e.g. 'g(r)').\n"
          "sigma : float\n    Kernel bandwidth.\n"
          "kernel : KernelType\n    Smoothing kernel. Default Gaussian.")
      .def(
          "smooth_all",
          [](DistributionFunctions &dists, real_t sigma, KernelType kernel) {
            dists.smoothAll(sigma, kernel);
          },
          py::arg("sigma"), py::arg("kernel") = KernelType::Gaussian,
          "Smooth all available histograms.\n\n"
          "sigma : float\n    Kernel bandwidth.\n"
          "kernel : KernelType\n    Smoothing kernel. Default Gaussian.")

      // Accumulation helpers
      .def("get_electronic_diagnostics", &DistributionFunctions::getElectronicDiagnostics,
           py::return_value_policy::reference_internal,
           "Get electronic structure diagnostics (N(E_F), band gap, per-atom N_i(E_F)).")
      .def("get_superconducting_diagnostics", &DistributionFunctions::getSuperconductingDiagnostics,
           py::return_value_policy::reference_internal,
           "Get superconducting screening diagnostics (lambda, omega_log, Allen-Dynes T_c).")
      .def("add", &DistributionFunctions::add, py::arg("other"),
           "Accumulate histograms from another DistributionFunctions object\n"
           "(used for trajectory averaging).")
      .def("scale", &DistributionFunctions::scale, py::arg("factor"),
           "Scale all histogram values by *factor* (used for normalization).")

      // Static trajectory-mean method
      .def_static(
          "compute_mean",
          [](Trajectory &trajectory, const TrajectoryAnalyzer &analyzer, size_t start_frame,
             const AnalysisSettings &settings,
             std::function<void(float, const std::string &)> progress_callback) {
            const py::gil_scoped_release release;
            return DistributionFunctions::computeMean(trajectory, analyzer, start_frame, settings,
                                                      std::move(progress_callback));
          },
          py::arg("trajectory"), py::arg("analyzer"), py::arg("start_frame") = 0,
          py::arg("settings") = AnalysisSettings(), py::arg("progress_callback") = nullptr,
          "Compute trajectory-averaged distribution functions in parallel.\n\n"
          "Parameters\n----------\n"
          "trajectory : Trajectory\n"
          "    The trajectory to analyze.\n"
          "analyzer : TrajectoryAnalyzer\n"
          "    Pre-configured analyzer providing frame-level neighbor info.\n"
          "start_frame : int, optional\n"
          "    Frame to start from. Default 0.\n"
          "settings : AnalysisSettings, optional\n"
          "    Analysis configuration (bin widths, cutoffs, enabled calcs).\n"
          "progress_callback : callable, optional\n"
          "    Called with (fraction: float, message: str) during computation.\n\n"
          "Returns\n-------\n"
          "DistributionFunctions\n"
          "    A new object containing the averaged results.");

  // ------------------------------------------------------------------
  // MotifProjectedTDOS
  // ------------------------------------------------------------------
  py::class_<MotifProjectedTDOS>(mod, "MotifProjectedTDOS",
                                 "Container for motif-partitioned Total Density of States spectra.")
      .def(py::init<>())
      .def_readwrite("energies", &MotifProjectedTDOS::energies, "Energy grid values [eV].")
      .def_readwrite("motif_tdos", &MotifProjectedTDOS::motif_tdos,
                     "Partial TDOS spectra mapped by motif name.")
      .def_readwrite("total_tdos", &MotifProjectedTDOS::total_tdos,
                     "Total aggregated TDOS spectrum.")
      .def_readwrite("frame_count", &MotifProjectedTDOS::frame_count,
                     "Evaluated trajectory frame count.")
      .def("to_histogram", &MotifProjectedTDOS::toHistogram,
           py::arg("title") = "Motif-Projected TDOS",
           "Convert motif-projected TDOS into a standard Histogram.");

  // ------------------------------------------------------------------
  // StructuralElectronicCorrelation
  // ------------------------------------------------------------------
  py::class_<StructuralElectronicCorrelation>(
      mod, "StructuralElectronicCorrelation",
      "Trajectory-level structural-electronic correlation pipeline.")
      .def_static(
          "correlate_cna",
          [](DistributionFunctions &dists, const Trajectory &traj,
             const correlation::calculators::TDOSParams &params) {
            return StructuralElectronicCorrelation::correlateCNA(dists, traj, params, nullptr);
          },
          py::arg("dists"), py::arg("traj"), py::arg("params"),
          "Correlate trajectory LDoS with Common Neighbor Analysis (CNA) classifications.")
      .def_static(
          "correlate_steinhardt",
          [](DistributionFunctions &dists, const Trajectory &traj,
             const correlation::calculators::TDOSParams &params) {
            return StructuralElectronicCorrelation::correlateSteinhardt(dists, traj, params,
                                                                        nullptr);
          },
          py::arg("dists"), py::arg("traj"), py::arg("params"),
          "Correlate trajectory LDoS with Steinhardt bond-order parameters.");

  mod.def(
      "correlate_cna",
      [](DistributionFunctions &dists, const Trajectory &traj,
         const correlation::calculators::TDOSParams &params) {
        return StructuralElectronicCorrelation::correlateCNA(dists, traj, params, nullptr);
      },
      py::arg("dists"), py::arg("traj"), py::arg("params"),
      "Correlate trajectory LDoS with Common Neighbor Analysis (CNA) classifications.");
  mod.def(
      "correlate_steinhardt",
      [](DistributionFunctions &dists, const Trajectory &traj,
         const correlation::calculators::TDOSParams &params) {
        return StructuralElectronicCorrelation::correlateSteinhardt(dists, traj, params, nullptr);
      },
      py::arg("dists"), py::arg("traj"), py::arg("params"),
      "Correlate trajectory LDoS with Steinhardt bond-order parameters.");
}
