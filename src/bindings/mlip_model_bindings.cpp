/**
 * @file mlip_model_bindings.cpp
 * @brief Pybind11 bindings for MLIPInterface, MLIPOutput, Mace/OrbV3 GNN models, and spin/charge
 * calculators.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/ml/ChargeCorrelationCalculator.hpp"
#include "calculators/ml/MLIPCalculator.hpp"
#include "calculators/ml/SpinCorrelationCalculator.hpp"
#include "core/Cell.hpp"
#include "mlip/MLIPInterface.hpp"
#include "mlip/MLIPModelFactory.hpp"
#include "mlip/MaceGNNModel.hpp"
#include "mlip/OrbV3GNNModel.hpp"
#include "mlip/TorchGNNModel.hpp"
#include "mlip_bindings_internal.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>
#include <span>

namespace correlation::bindings::mlip_detail {

using namespace correlation::mlip;
using namespace correlation::calculators;

namespace {

class PyMLIPInterface : public MLIPInterface {
public:
  using MLIPInterface::MLIPInterface;

  [[nodiscard]] std::string getModelName() const override {
    PYBIND11_OVERRIDE_PURE_NAME(std::string, MLIPInterface, "get_model_name", getModelName);
  }

  [[nodiscard]] MLIPOutput evaluate(const correlation::core::Cell &cell) const override {
    PYBIND11_OVERRIDE_PURE(MLIPOutput, MLIPInterface, evaluate, cell);
  }
};

[[nodiscard]] py::array_t<real_t>
vector3ListToNumpy(std::span<const correlation::math::Vector3<real_t>> vecs) {
  const size_t count = vecs.size();
  py::array_t<real_t> arr({static_cast<py::ssize_t>(count), static_cast<py::ssize_t>(3)});
  auto buf = arr.mutable_unchecked<2>();
  for (size_t idx = 0; idx < count; ++idx) {
    const auto row = static_cast<py::ssize_t>(idx);
    buf(row, 0) = vecs[idx].x();
    buf(row, 1) = vecs[idx].y();
    buf(row, 2) = vecs[idx].z();
  }
  return arr;
}

void numpyToVector3List(const py::array_t<real_t> &arr,
                        std::vector<correlation::math::Vector3<real_t>> &out) {
  if (arr.ndim() != 2 || arr.shape(1) != 3) {
    throw std::invalid_argument("Expected a 2D NumPy array of shape (N, 3).");
  }
  const auto buf = arr.unchecked<2>();
  const auto count = static_cast<size_t>(buf.shape(0));
  out.resize(count);
  for (size_t idx = 0; idx < count; ++idx) {
    const auto row = static_cast<py::ssize_t>(idx);
    out[idx] = correlation::math::Vector3<real_t>{buf(row, 0), buf(row, 1), buf(row, 2)};
  }
}

[[nodiscard]] py::array_t<real_t> getLdosNumpy(const MLIPOutput &out) {
  if (out.ldos_bins == 0 || out.ldos.empty()) {
    return {};
  }
  const size_t n_atoms = out.ldos.size() / out.ldos_bins;
  py::array_t<real_t> arr(
      {static_cast<py::ssize_t>(n_atoms), static_cast<py::ssize_t>(out.ldos_bins)});
  auto buf = arr.mutable_unchecked<2>();
  for (size_t i = 0; i < n_atoms; ++i) {
    for (size_t bin_idx = 0; bin_idx < out.ldos_bins; ++bin_idx) {
      buf(static_cast<py::ssize_t>(i), static_cast<py::ssize_t>(bin_idx)) =
          out.ldos[i * out.ldos_bins + bin_idx];
    }
  }
  return arr;
}

void setLdosNumpy(MLIPOutput &out, const py::array_t<real_t> &arr) {
  const auto buf = arr.unchecked<2>();
  const auto n_atoms = static_cast<size_t>(buf.shape(0));
  const auto n_bins = static_cast<size_t>(buf.shape(1));
  out.ldos_bins = n_bins;
  out.ldos.resize(n_atoms * n_bins);
  for (size_t i = 0; i < n_atoms; ++i) {
    for (size_t bin_idx = 0; bin_idx < n_bins; ++bin_idx) {
      out.ldos[i * n_bins + bin_idx] =
          buf(static_cast<py::ssize_t>(i), static_cast<py::ssize_t>(bin_idx));
    }
  }
}

[[nodiscard]] py::array_t<real_t> getStressNumpy(const MLIPOutput &out) {
  py::array_t<real_t> arr({3, 3});
  auto buf = arr.mutable_unchecked<2>();
  for (size_t row = 0; row < 3; ++row) {
    for (size_t col = 0; col < 3; ++col) {
      buf(static_cast<py::ssize_t>(row), static_cast<py::ssize_t>(col)) = out.stress(row, col);
    }
  }
  return arr;
}

void setStressNumpy(MLIPOutput &out, const py::array_t<real_t> &arr) {
  if (arr.ndim() != 2 || arr.shape(0) != 3 || arr.shape(1) != 3) {
    throw std::invalid_argument("Expected a 2D NumPy stress tensor of shape (3, 3).");
  }
  const auto buf = arr.unchecked<2>();
  for (size_t row = 0; row < 3; ++row) {
    for (size_t col = 0; col < 3; ++col) {
      out.stress(row, col) = buf(static_cast<py::ssize_t>(row), static_cast<py::ssize_t>(col));
    }
  }
}

} // namespace

void bindMlipOutput(const py::module_ &mod) {
  py::class_<MLIPOutput>(mod, "MLIPOutput",
                         "Container for machine learning interatomic potential outputs.")
      .def(py::init<>())
      .def_readwrite("total_energy", &MLIPOutput::total_energy, "Total predicted potential energy.")
      .def_readwrite("per_atom_energy", &MLIPOutput::per_atom_energy,
                     "Site-resolved per-atom energy.")
      .def_property("ldos", &getLdosNumpy, &setLdosNumpy,
                    "Local Density of States matrix [N_atoms x N_bins].")
      .def_readwrite("ldos_bins", &MLIPOutput::ldos_bins, "Number of LDOS energy bins.")
      .def_readwrite("ldos_e_min", &MLIPOutput::ldos_e_min,
                     "Lower bound of LDOS energy grid in eV.")
      .def_readwrite("ldos_e_max", &MLIPOutput::ldos_e_max,
                     "Upper bound of LDOS energy grid in eV.")
      .def_readwrite("ldos_sigma", &MLIPOutput::ldos_sigma, "Gaussian broadening sigma in eV.")
      .def_property(
          "forces", [](const MLIPOutput &out) { return vector3ListToNumpy(out.forces); },
          [](MLIPOutput &out, const py::array_t<real_t> &arr) {
            numpyToVector3List(arr, out.forces);
          },
          "Predicted atomic forces as a (N, 3) NumPy array.")
      .def_property("stress", &getStressNumpy, &setStressNumpy,
                    "Virial stress tensor as a (3, 3) NumPy array.")
      .def_property(
          "charges",
          [](const MLIPOutput &out) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(out.charges);
          },
          [](MLIPOutput &out, const py::array_t<real_t> &arr) {
            const auto buf = arr.unchecked<1>();
            out.charges.resize(static_cast<size_t>(buf.shape(0)));
            for (size_t i = 0; i < out.charges.size(); ++i) {
              out.charges[i] = buf(static_cast<py::ssize_t>(i));
            }
          },
          "Per-atom partial or Born effective charges (e).")
      .def_property(
          "magmoms", [](const MLIPOutput &out) { return vector3ListToNumpy(out.magmoms); },
          [](MLIPOutput &out, const py::array_t<real_t> &arr) {
            numpyToVector3List(arr, out.magmoms);
          },
          "Per-atom site magnetic moment vectors (mu_B).")
      .def_readwrite("energy_variance", &MLIPOutput::energy_variance,
                     "Committee or ensemble energy prediction variance (eV^2).")
      .def_readwrite("force_variances", &MLIPOutput::force_variances,
                     "Committee or ensemble per-atom force variances ((eV/A)^2).");
}

void bindSpinChargeCalculators(const py::module_ &mod) {
  py::class_<SpinCorrelationResult>(
      mod, "SpinCorrelationResult",
      "Result of spatial spin-spin and magnetic moment correlation analysis.")
      .def(py::init<>())
      .def_property_readonly(
          "r_bins",
          [](const SpinCorrelationResult &res) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(res.r_bins);
          },
          "Radial distance bin centers in Angstroms.")
      .def_property_readonly(
          "spin_correlation",
          [](const SpinCorrelationResult &res) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(res.spin_correlation);
          },
          "Normalized spatial spin-spin alignment <S_i · S_j>(r) in [-1, 1].")
      .def_property_readonly(
          "magnetic_moment_corr",
          [](const SpinCorrelationResult &res) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(res.magnetic_moment_corr);
          },
          "Unnormalized magnetic moment correlation <m_i · m_j>(r) in mu_B^2.")
      .def_property_readonly(
          "pair_counts",
          [](const SpinCorrelationResult &res) -> py::array_t<uint64_t> {
            return makeOwned1D<uint64_t>(res.pair_counts);
          },
          "Pair observation counts per radial bin.");

  py::class_<SpinCorrelationCalculator, BaseCalculator>(
      mod, "SpinCorrelationCalculator",
      "Calculates spatial spin-spin correlation <S_i · S_j>(r) and magnetic RDF.")
      .def(py::init<>())
      .def_static(
          "calculate",
          [](const correlation::core::Cell &cell, const py::array_t<real_t> &magmoms_arr,
             real_t r_max, real_t r_bin_width) {
            if (magmoms_arr.ndim() != 2 || magmoms_arr.shape(1) != 3) {
              throw std::invalid_argument(
                  "SpinCorrelationCalculator.calculate: magmoms must have shape (N, 3).");
            }
            const auto buf = magmoms_arr.unchecked<2>();
            const auto count = static_cast<size_t>(buf.shape(0));
            std::vector<correlation::math::Vector3<real_t>> vecs(count);
            for (size_t i = 0; i < count; ++i) {
              const auto row = static_cast<py::ssize_t>(i);
              vecs[i] = correlation::math::Vector3<real_t>{buf(row, 0), buf(row, 1), buf(row, 2)};
            }
            {
              const py::gil_scoped_release release;
              return SpinCorrelationCalculator::calculate(cell, vecs, r_max, r_bin_width);
            }
          },
          py::arg("cell"), py::arg("magmoms"), py::arg("r_max") = static_cast<real_t>(10.0),
          py::arg("r_bin_width") = static_cast<real_t>(0.05),
          "Compute spatial spin correlation from Cell and (N, 3) magnetic moments array.")
      .def_static("calculate_from_mlip", &SpinCorrelationCalculator::calculateFromMLIP,
                  py::arg("cell"), py::arg("mlip_out"),
                  py::arg("r_max") = static_cast<real_t>(10.0),
                  py::arg("r_bin_width") = static_cast<real_t>(0.05),
                  py::call_guard<py::gil_scoped_release>(),
                  "Compute spatial spin correlation from Cell and MLIPOutput.");

  py::class_<ChargeCorrelationResult>(
      mod, "ChargeCorrelationResult",
      "Result of charge-weighted pair distribution and screening analysis.")
      .def(py::init<>())
      .def_property_readonly(
          "r_bins",
          [](const ChargeCorrelationResult &res) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(res.r_bins);
          },
          "Radial distance bin centers in Angstroms.")
      .def_property_readonly(
          "g_qq",
          [](const ChargeCorrelationResult &res) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(res.g_qq);
          },
          "Charge-weighted pair distribution function g_qq(r).")
      .def_property_readonly(
          "charge_integral",
          [](const ChargeCorrelationResult &res) -> py::array_t<real_t> {
            return makeOwned1D<real_t>(res.charge_integral);
          },
          "Running cumulative charge neutrality screening integral Q(r).")
      .def_property_readonly(
          "pair_counts",
          [](const ChargeCorrelationResult &res) -> py::array_t<uint64_t> {
            return makeOwned1D<uint64_t>(res.pair_counts);
          },
          "Pair observation counts per radial bin.");

  py::class_<ChargeCorrelationCalculator, BaseCalculator>(
      mod, "ChargeCorrelationCalculator",
      "Calculates charge-weighted pair distribution g_qq(r) and screening integral Q(r).")
      .def(py::init<>())
      .def_static(
          "calculate",
          [](const correlation::core::Cell &cell, const py::array_t<real_t> &charges_arr,
             real_t r_max, real_t r_bin_width) {
            const auto buf = charges_arr.unchecked<1>();
            const auto count = static_cast<size_t>(buf.shape(0));
            std::vector<real_t> charges(count);
            for (size_t i = 0; i < count; ++i) {
              charges[i] = buf(static_cast<py::ssize_t>(i));
            }
            {
              const py::gil_scoped_release release;
              return ChargeCorrelationCalculator::calculate(cell, charges, r_max, r_bin_width);
            }
          },
          py::arg("cell"), py::arg("charges"), py::arg("r_max") = static_cast<real_t>(10.0),
          py::arg("r_bin_width") = static_cast<real_t>(0.05),
          "Compute charge pair distribution g_qq(r) from Cell and 1D charges array.")
      .def_static("calculate_from_mlip", &ChargeCorrelationCalculator::calculateFromMLIP,
                  py::arg("cell"), py::arg("mlip_out"),
                  py::arg("r_max") = static_cast<real_t>(10.0),
                  py::arg("r_bin_width") = static_cast<real_t>(0.05),
                  py::call_guard<py::gil_scoped_release>(),
                  "Compute charge pair distribution g_qq(r) from Cell and MLIPOutput.");
}

void bindMlipInterface(const py::module_ &mod) {
  py::class_<MLIPInterface, PyMLIPInterface>(mod, "MLIPInterface",
                                             "Abstract interface for MLIP engines.")
      .def(py::init<>())
      .def("get_model_name", &MLIPInterface::getModelName, "Return model descriptor name.")
      .def("evaluate", &MLIPInterface::evaluate, py::arg("cell"),
           py::call_guard<py::gil_scoped_release>(), "Evaluate model on an atomic cell.");

  py::class_<MaceGNNModel, MLIPInterface>(
      mod, "MaceGNNModel",
      "Native LibTorch MACE (Higher-Order Equivariant Message Passing) inference engine.")
      .def(py::init<std::string, std::string, real_t>(), py::arg("model_path"),
           py::arg("device") = "cpu", py::arg("cutoff") = static_cast<real_t>(5.0),
           "Construct MaceGNNModel from TorchScript .pt or .model file.")
      .def("is_loaded", &MaceGNNModel::isLoaded, "Check if model weights are loaded.")
      .def_property("cutoff", &MaceGNNModel::cutoff, &MaceGNNModel::setCutoff,
                    "Neighbor cutoff radius in Angstroms.");

  py::class_<OrbV3GNNModel, MLIPInterface>(
      mod, "OrbV3GNNModel", "Native C++23 ORB-v3 Graph Neural Network + LDOSHead inference engine.")
      .def(py::init<std::string>(), py::arg("model_path") = "",
           "Construct OrbV3GNNModel from binary weight file (auto-discovers default if empty).")
      .def_static("find_default_model_path", &OrbV3GNNModel::findDefaultModelPath,
                  py::arg("preferred_path") = "",
                  "Find default universal / joint / cellulose LDOS .bin model path.")
      .def("is_loaded", &OrbV3GNNModel::isLoaded, "Check if model weights are loaded.")
      .def("model_path", &OrbV3GNNModel::modelPath, "Return resolved path to loaded weight file.")
      .def_property_readonly("version", &OrbV3GNNModel::version,
                             "CORRORB3 binary format version (1 or 2).")
      .def_property_readonly("element_embed_dim", &OrbV3GNNModel::elementEmbedDim,
                             "LDOS atomic-number embedding width (0 for v1 models).")
      .def_property_readonly("has_direct_forces", &OrbV3GNNModel::hasDirectForces,
                             "True if the loaded binary contains an active direct forces head.")
      .def_property_readonly("has_direct_stress", &OrbV3GNNModel::hasDirectStress,
                             "True if the loaded binary contains an active direct stress head.")
      .def_property_readonly("is_fermi_referenced", &OrbV3GNNModel::isFermiReferenced,
                             "True if the LDOS energy grid is referenced to E_F (E - E_F).")
      .def_property_readonly(
          "ldos_bins", [](const OrbV3GNNModel &model) { return model.header().ldos_bins; },
          "Number of continuous LDOS energy grid bins.")
      .def_property_readonly(
          "ldos_e_min", [](const OrbV3GNNModel &model) { return model.header().ldos_emin; },
          "Lower bound of the LDOS energy grid in eV.")
      .def_property_readonly(
          "ldos_e_max", [](const OrbV3GNNModel &model) { return model.header().ldos_emax; },
          "Upper bound of the LDOS energy grid in eV.");

  py::class_<TorchGNNModel, MLIPInterface>(
      mod, "TorchGNNModel",
      "Native LibTorch generic TorchScript GNN inference engine for atomic systems.")
      .def(py::init<std::string, std::string, real_t>(), py::arg("model_path"),
           py::arg("device") = "cpu", py::arg("cutoff") = static_cast<real_t>(5.0),
           "Construct TorchGNNModel from TorchScript .pt file.")
      .def("is_loaded", &TorchGNNModel::isLoaded, "Check if model weights are loaded.")
      .def_property("cutoff", &TorchGNNModel::cutoff, &TorchGNNModel::setCutoff,
                    "Neighbor cutoff radius in Angstroms.");

  py::class_<MLIPModelConfig>(mod, "MLIPModelConfig", "Runtime configuration for MLIPModelFactory.")
      .def(py::init<>())
      .def_readwrite("backend", &MLIPModelConfig::backend,
                     "Target MLIPBackend (default MLIPBackend.Auto).")
      .def_readwrite("model_path", &MLIPModelConfig::model_path,
                     "Filesystem path to model weights (empty = auto).")
      .def_readwrite("device", &MLIPModelConfig::device,
                     "Execution device ('cpu', 'cuda', 'cuda:0').")
      .def_readwrite("cutoff", &MLIPModelConfig::cutoff,
                     "Neighbor cutoff in Å (<= 0 uses model default).");

  py::class_<MLIPModelFactory>(mod, "MLIPModelFactory",
                               "Unified factory for instantiating MLIP inference engines.")
      .def_static("has_libtorch", &MLIPModelFactory::hasLibTorch,
                  "Return True if LibTorch support was compiled in.")
      .def_static("is_backend_available", &MLIPModelFactory::isBackendAvailable, py::arg("backend"),
                  "Return True if the specified MLIPBackend is available in this build.")
      .def_static("backend_name", &MLIPModelFactory::backendName, py::arg("backend"),
                  "Return canonical lowercase name for an MLIPBackend.")
      .def_static(
          "parse_backend",
          [](const std::string &name) {
            auto res = MLIPModelFactory::parseBackend(name);
            if (!res) {
              throw py::value_error(res.error());
            }
            return *res;
          },
          py::arg("name"), "Parse a case-insensitive backend string into MLIPBackend.")
      .def_static("detect_backend", &MLIPModelFactory::detectBackend, py::arg("model_path"),
                  "Detect concrete MLIPBackend from file magic bytes or extension.")
      .def_static(
          "create",
          [](const MLIPModelConfig &config) -> std::unique_ptr<MLIPInterface> {
            auto res = MLIPModelFactory::create(config);
            if (!res) {
              throw std::runtime_error(res.error());
            }
            return std::move(*res);
          },
          py::arg("config"), "Create and validate an MLIPInterface engine from MLIPModelConfig.");

  py::class_<MLIPCalculator, BaseCalculator>(
      mod, "MLIPCalculator", "Calculator interface for machine learning interatomic potentials.")
      .def(py::init<>())
      .def_static(
          "calculate",
          [](const correlation::core::Cell &cell, const MLIPInterface *model) {
            return MLIPCalculator::calculate(cell, model);
          },
          py::arg("cell"), py::arg("model") = nullptr, py::call_guard<py::gil_scoped_release>(),
          "Evaluate MLIP on a given cell.");
}

} // namespace correlation::bindings::mlip_detail
