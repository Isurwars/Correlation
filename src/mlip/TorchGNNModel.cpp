/**
 * @file TorchGNNModel.cpp
 * @brief Implementation of TorchGNNModel for LibTorch GNN evaluation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "mlip/TorchGNNModel.hpp"
#include <iostream>
#include <utility>

#ifdef CORRELATION_HAS_LIBTORCH
#include "mlip/PeriodicGraphBuilder.hpp"
#include <torch/script.h>
#include <torch/torch.h>
#endif

namespace correlation::mlip {

struct TorchGNNModel::Impl {
#ifdef CORRELATION_HAS_LIBTORCH
  torch::jit::script::Module module;
  torch::Device device{torch::kCPU};
  bool is_orb_conservative_8_input{false};
  bool loaded{false};
#else
  bool loaded{false};
#endif
};

#ifdef CORRELATION_HAS_LIBTORCH
namespace {

constexpr size_t K_ORB_CONSERVATIVE_SCHEMA_ARGS = 9U; // self + 8 tensor inputs
constexpr size_t K_ORB_CONSERVATIVE_MAX_NEIGHBORS = 20U;
constexpr real_t K_ORB_CONSERVATIVE_DEFAULT_CUTOFF = static_cast<real_t>(6.0);
constexpr real_t K_LEGACY_TORCH_DEFAULT_CUTOFF = static_cast<real_t>(5.0);
constexpr real_t K_ORB_DEFAULT_LDOS_EMIN = static_cast<real_t>(-30.0);
constexpr real_t K_ORB_DEFAULT_LDOS_EMAX = static_cast<real_t>(15.0);

void unpackForcesTensor(const torch::Tensor &forces_tensor, size_t number_atoms,
                        torch::ScalarType tensor_dtype, MLIPOutput &output) {
  const auto forces_cpu = forces_tensor.detach().to(torch::kCPU).to(tensor_dtype).contiguous();
  const auto required_elems = static_cast<int64_t>(number_atoms * 3U);
  if (forces_cpu.numel() < required_elems) {
    return;
  }
  output.forces.resize(number_atoms);
  const auto *f_ptr = forces_cpu.data_ptr<real_t>();
  for (size_t i = 0; i < number_atoms; ++i) {
    output.forces[i] = correlation::math::Vector3<real_t>{f_ptr[i * 3 + 0], f_ptr[i * 3 + 1],
                                                          f_ptr[i * 3 + 2]};
  }
}

void unpackLdosTensor(const torch::Tensor &ldos_tensor, size_t number_atoms,
                      torch::ScalarType tensor_dtype, MLIPOutput &output) {
  const auto ldos_cpu = ldos_tensor.detach().to(torch::kCPU).to(tensor_dtype).contiguous();
  const auto sizes = ldos_cpu.sizes();
  if (sizes.size() == 2 && std::cmp_equal(sizes[0], number_atoms) && sizes[1] >= 0) {
    const auto n_bins = static_cast<size_t>(sizes[1]);
    const auto total_elems = number_atoms * n_bins;
    if (ldos_cpu.numel() < static_cast<int64_t>(total_elems)) {
      return;
    }
    const auto *ldos_ptr = ldos_cpu.data_ptr<real_t>();
    output.ldos_bins = n_bins;
    output.ldos.assign(ldos_ptr, ldos_ptr + total_elems);
  }
}

[[nodiscard]] MLIPOutput evaluateOrbConservative(torch::jit::script::Module &module,
                                                 const torch::Device &device,
                                                 const correlation::core::Cell &cell,
                                                 real_t configured_cutoff) {
  MLIPOutput output;
  const size_t number_atoms = cell.atoms().size();
  const real_t effective_cutoff = (configured_cutoff > static_cast<real_t>(0.0))
                                      ? configured_cutoff
                                      : K_ORB_CONSERVATIVE_DEFAULT_CUTOFF;
  const auto graph = PeriodicGraphBuilder::buildGraph(cell, effective_cutoff, false, 0,
                                                      K_ORB_CONSERVATIVE_MAX_NEIGHBORS);
  const size_t edge_count = graph.edge_count;
  const torch::ScalarType host_dtype =
      (sizeof(real_t) == sizeof(double)) ? torch::kFloat64 : torch::kFloat32;

  auto positions_buf = graph.positions_flat;
  torch::Tensor pos =
      torch::from_blob(positions_buf.data(), {static_cast<int64_t>(number_atoms), 3}, host_dtype)
          .to(device, torch::kFloat32)
          .clone()
          .requires_grad_(true);

  auto atomic_numbers_buf = graph.atomic_numbers;
  torch::Tensor atomic_numbers =
      torch::from_blob(atomic_numbers_buf.data(), {static_cast<int64_t>(number_atoms)},
                       torch::kInt64)
          .to(device)
          .clone();

  torch::Tensor senders;
  torch::Tensor receivers;
  torch::Tensor unit_shifts;
  if (edge_count > 0) {
    auto edge_index_buf = graph.edge_index_flat;
    const auto edge_index =
        torch::from_blob(edge_index_buf.data(), {2, static_cast<int64_t>(edge_count)},
                         torch::kInt64)
            .to(device)
            .clone();
    senders = edge_index.select(0, 0).contiguous();
    receivers = edge_index.select(0, 1).contiguous();

    auto edge_shifts_buf = graph.edge_shifts_flat;
    unit_shifts =
        torch::from_blob(edge_shifts_buf.data(), {static_cast<int64_t>(edge_count), 3}, host_dtype)
            .to(device, torch::kFloat32)
            .clone();
  } else {
    const auto i64_opts = torch::TensorOptions().dtype(torch::kInt64).device(device);
    const auto f32_opts = torch::TensorOptions().dtype(torch::kFloat32).device(device);
    senders = torch::empty({0}, i64_opts);
    receivers = torch::empty({0}, i64_opts);
    unit_shifts = torch::empty({0, 3}, f32_opts);
  }

  auto cell_buf = graph.cell_flat;
  torch::Tensor cell_t =
      torch::from_blob(cell_buf.data(), {3, 3}, host_dtype).to(device, torch::kFloat32).clone();
  torch::Tensor n_node =
      torch::tensor({static_cast<int64_t>(number_atoms)},
                    torch::TensorOptions().dtype(torch::kInt64).device(device));
  torch::Tensor n_edge =
      torch::tensor({static_cast<int64_t>(edge_count)},
                    torch::TensorOptions().dtype(torch::kInt64).device(device));

  std::vector<torch::jit::IValue> inputs;
  inputs.reserve(8);
  inputs.emplace_back(pos);
  inputs.emplace_back(atomic_numbers);
  inputs.emplace_back(senders);
  inputs.emplace_back(receivers);
  inputs.emplace_back(unit_shifts);
  inputs.emplace_back(cell_t);
  inputs.emplace_back(n_node);
  inputs.emplace_back(n_edge);

  auto result_ivalue = module.forward(inputs);
  if (!result_ivalue.isTuple()) {
    return output;
  }
  const auto &elements = result_ivalue.toTupleRef().elements();
  if (elements.empty()) {
    return output;
  }

  const torch::Tensor energy_t = elements[0].toTensor();
  output.total_energy = energy_t.detach().to(torch::kCPU).to(host_dtype).sum().item<real_t>();

  // Conservative forces: F = -dE/dR via LibTorch autograd (zero forces for isolated 0-edge atoms)
  const auto grads = torch::autograd::grad({energy_t.sum()}, {pos}, {}, false, false, true);
  if (!grads.empty() && grads[0].defined()) {
    unpackForcesTensor(-grads[0], number_atoms, host_dtype, output);
  } else {
    output.forces.assign(number_atoms, correlation::math::Vector3<real_t>{0.0, 0.0, 0.0});
  }

  // Tuple layout: (energy, node_features, ldos)
  if (elements.size() >= 3U && elements[2].isTensor()) {
    unpackLdosTensor(elements[2].toTensor(), number_atoms, host_dtype, output);
    output.ldos_e_min = K_ORB_DEFAULT_LDOS_EMIN;
    output.ldos_e_max = K_ORB_DEFAULT_LDOS_EMAX;
  }
  return output;
}

[[nodiscard]] MLIPOutput evaluateLegacyDict(torch::jit::script::Module &module,
                                            const torch::Device &device,
                                            const correlation::core::Cell &cell,
                                            real_t configured_cutoff) {
  MLIPOutput output;
  const size_t number_atoms = cell.atoms().size();
  const real_t effective_cutoff = (configured_cutoff > static_cast<real_t>(0.0))
                                      ? configured_cutoff
                                      : K_LEGACY_TORCH_DEFAULT_CUTOFF;
  const auto graph = PeriodicGraphBuilder::buildGraph(cell, effective_cutoff, false);
  const size_t edge_count = graph.edge_count;
  const torch::ScalarType tensor_dtype =
      (sizeof(real_t) == sizeof(double)) ? torch::kFloat64 : torch::kFloat32;

  auto positions_buf = graph.positions_flat;
  torch::Tensor pos =
      torch::from_blob(positions_buf.data(), {static_cast<int64_t>(number_atoms), 3}, tensor_dtype)
          .to(device)
          .clone();

  auto atomic_numbers_buf = graph.atomic_numbers;
  torch::Tensor atomic_numbers =
      torch::from_blob(atomic_numbers_buf.data(), {static_cast<int64_t>(number_atoms)},
                       torch::kInt64)
          .to(device)
          .clone();

  torch::Tensor edge_index;
  torch::Tensor edge_shift;
  if (edge_count > 0) {
    auto edge_index_buf = graph.edge_index_flat;
    edge_index =
        torch::from_blob(edge_index_buf.data(), {2, static_cast<int64_t>(edge_count)},
                         torch::kInt64)
            .to(device)
            .clone();
    auto edge_shifts_buf = graph.edge_shifts_flat;
    edge_shift =
        torch::from_blob(edge_shifts_buf.data(), {static_cast<int64_t>(edge_count), 3},
                         tensor_dtype)
            .to(device)
            .clone();
  } else {
    edge_index =
        torch::empty({2, 0}, torch::TensorOptions().dtype(torch::kInt64).device(device));
    edge_shift =
        torch::empty({0, 3}, torch::TensorOptions().dtype(tensor_dtype).device(device));
  }

  auto cell_buf = graph.cell_flat;
  torch::Tensor cell_t =
      torch::from_blob(cell_buf.data(), {3, 3}, tensor_dtype).to(device).clone();

  std::vector<torch::jit::IValue> inputs;
  inputs.reserve(5);
  inputs.emplace_back(pos);
  inputs.emplace_back(atomic_numbers);
  inputs.emplace_back(edge_index);
  inputs.emplace_back(edge_shift);
  inputs.emplace_back(cell_t);

  torch::NoGradGuard const no_grad;
  auto result_ivalue = module.forward(inputs);
  if (result_ivalue.isGenericDict()) {
    const auto dict = result_ivalue.toGenericDict();
    if (dict.contains("forces")) {
      unpackForcesTensor(dict.at("forces").toTensor(), number_atoms, tensor_dtype, output);
    }
    if (dict.contains("ldos")) {
      unpackLdosTensor(dict.at("ldos").toTensor(), number_atoms, tensor_dtype, output);
    }
    if (dict.contains("energy")) {
      const auto energy_t = dict.at("energy").toTensor().to(torch::kCPU).to(tensor_dtype);
      output.total_energy = energy_t.item<real_t>();
    }
  }
  return output;
}

} // namespace
#endif

TorchGNNModel::TorchGNNModel(std::string model_path, std::string device, real_t cutoff)
    : impl_(std::make_unique<Impl>()), model_path_(std::move(model_path)),
      device_str_(std::move(device)), cutoff_(cutoff) {
#ifdef CORRELATION_HAS_LIBTORCH
  try {
    if (device_str_ == "cuda" || device_str_.starts_with("cuda:")) {
      if (torch::cuda::is_available()) {
        impl_->device = torch::Device(device_str_);
      } else {
        std::cerr << "[TorchGNNModel] CUDA requested but not available. Falling back to CPU.\n";
        impl_->device = torch::Device(torch::kCPU);
      }
    } else {
      impl_->device = torch::Device(torch::kCPU);
    }

    impl_->module = torch::jit::load(model_path_, impl_->device);
    impl_->module.eval();
    try {
      const auto &schema = impl_->module.get_method("forward").function().getSchema();
      impl_->is_orb_conservative_8_input =
          (schema.arguments().size() == K_ORB_CONSERVATIVE_SCHEMA_ARGS);
    } catch (const std::exception &) {
      impl_->is_orb_conservative_8_input = false;
    }
    impl_->loaded = true;
  } catch (const c10::Error &e) {
    std::cerr << "[TorchGNNModel] Failed to load TorchScript model: " << e.what() << "\n";
    impl_->loaded = false;
  } catch (const std::exception &e) {
    std::cerr << "[TorchGNNModel] Error initializing model: " << e.what() << "\n";
    impl_->loaded = false;
  }
#else
  std::cerr
      << "[TorchGNNModel] LibTorch support was not compiled in (-DCORRELATION_ENABLE_LIBTORCH=OFF).\n";
#endif
}

TorchGNNModel::~TorchGNNModel() = default;
TorchGNNModel::TorchGNNModel(TorchGNNModel &&) noexcept = default;
TorchGNNModel &TorchGNNModel::operator=(TorchGNNModel &&) noexcept = default;

std::string TorchGNNModel::getModelName() const { return "TorchGNN [" + model_path_ + "]"; }

bool TorchGNNModel::isLoaded() const noexcept { return impl_ && impl_->loaded; }

MLIPOutput TorchGNNModel::evaluate(const correlation::core::Cell &cell) const {
  MLIPOutput output;
  const size_t number_atoms = cell.atoms().size();
  if (number_atoms == 0) {
    return output;
  }

#ifdef CORRELATION_HAS_LIBTORCH
  if (!isLoaded()) {
    throw std::runtime_error("[TorchGNNModel] Model is not loaded or failed initialization.");
  }

  if (impl_->is_orb_conservative_8_input) {
    return evaluateOrbConservative(impl_->module, impl_->device, cell, cutoff_);
  }
  return evaluateLegacyDict(impl_->module, impl_->device, cell, cutoff_);

#else
  // Fallback if LibTorch was not enabled at compile-time
  output.total_energy = static_cast<real_t>(0.0);
  output.per_atom_energy.resize(number_atoms, static_cast<real_t>(0.0));
  output.forces.resize(number_atoms, correlation::math::Vector3<real_t>{0.0, 0.0, 0.0});
  output.stress = correlation::math::Matrix3<real_t>();
#endif

  return output;
}

} // namespace correlation::mlip
