/**
 * @file MLIPModelFactory.cpp
 * @brief Implementation of MLIPModelFactory for unified MLIP engine instantiation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "mlip/MLIPModelFactory.hpp"
#include "mlip/MaceGNNModel.hpp"
#include "mlip/OrbV3GNNModel.hpp"
#include "mlip/TorchGNNModel.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <filesystem>
#include <fstream>
#include <string>

namespace correlation::mlip {

namespace {

constexpr real_t K_DEFAULT_TORCH_CUTOFF = static_cast<real_t>(5.0);
constexpr std::array<char, 8> K_ORB_MAGIC = {'C', 'O', 'R', 'R', 'O', 'R', 'B', '3'};

[[nodiscard]] std::string toLowerAscii(std::string_view input) {
  std::string out(input);
  std::ranges::transform(out, out.begin(), [](unsigned char character) {
    return static_cast<char>(std::tolower(character));
  });
  return out;
}

[[nodiscard]] bool hasOrbMagicHeader(const std::filesystem::path &path) noexcept {
  try {
    std::ifstream stream(path, std::ios::binary);
    if (!stream.is_open()) {
      return false;
    }
    std::array<char, 8> magic{};
    stream.read(magic.data(), static_cast<std::streamsize>(magic.size()));
    return stream.gcount() == static_cast<std::streamsize>(magic.size()) && magic == K_ORB_MAGIC;
  } catch (...) {
    return false;
  }
}

[[nodiscard]] std::expected<std::unique_ptr<MLIPInterface>, std::string>
createOrbModel(const MLIPModelConfig &config) {
  if (!config.model_path.empty() && !std::filesystem::exists(config.model_path)) {
    return std::unexpected("ORB-v3 model file not found: '" + config.model_path + "'.");
  }
  auto model = std::make_unique<OrbV3GNNModel>(config.model_path);
  if (!model->isLoaded()) {
    if (config.model_path.empty()) {
      return std::unexpected(
          "Failed to load default ORB-v3 weights (cellulose_ldos.bin not found).");
    }
    return std::unexpected("Failed to load ORB-v3 model from '" + config.model_path + "'.");
  }
  return model;
}

[[nodiscard]] std::expected<std::unique_ptr<MLIPInterface>, std::string>
createLibTorchModel(MLIPBackend backend, const MLIPModelConfig &config) {
  const std::string_view name = MLIPModelFactory::backendName(backend);
  if (!MLIPModelFactory::hasLibTorch()) {
    return std::unexpected("MLIP backend '" + std::string(name) +
                           "' requires LibTorch support. Rebuild with "
                           "-DCORRELATION_ENABLE_LIBTORCH=ON.");
  }
  if (config.model_path.empty()) {
    return std::unexpected("MLIP backend '" + std::string(name) +
                           "' requires an explicit model file path.");
  }

  const std::string device = config.device.empty() ? "cpu" : config.device;
  const real_t cutoff = (config.cutoff > static_cast<real_t>(0.0)) ? config.cutoff
                                                                   : K_DEFAULT_TORCH_CUTOFF;

  if (backend == MLIPBackend::Mace) {
    auto model = std::make_unique<MaceGNNModel>(config.model_path, device, cutoff);
    if (!model->isLoaded()) {
      return std::unexpected("Failed to load MACE TorchScript model from '" + config.model_path +
                             "'.");
    }
    return model;
  }

  auto model = std::make_unique<TorchGNNModel>(config.model_path, device, cutoff);
  if (!model->isLoaded()) {
    return std::unexpected("Failed to load TorchGNN TorchScript model from '" + config.model_path +
                           "'.");
  }
  return model;
}

} // namespace

bool MLIPModelFactory::hasLibTorch() noexcept {
#ifdef CORRELATION_HAS_LIBTORCH
  return true;
#else
  return false;
#endif
}

bool MLIPModelFactory::isBackendAvailable(MLIPBackend backend) noexcept {
  switch (backend) {
  case MLIPBackend::Auto:
  case MLIPBackend::OrbV3:
    return true;
  case MLIPBackend::Mace:
  case MLIPBackend::TorchGNN:
    return hasLibTorch();
  }
  return false;
}

std::string_view MLIPModelFactory::backendName(MLIPBackend backend) noexcept {
  switch (backend) {
  case MLIPBackend::Auto:
    return "auto";
  case MLIPBackend::OrbV3:
    return "orbv3";
  case MLIPBackend::Mace:
    return "mace";
  case MLIPBackend::TorchGNN:
    return "torchgnn";
  }
  return "auto";
}

std::expected<MLIPBackend, std::string>
MLIPModelFactory::parseBackend(std::string_view name) noexcept {
  try {
    const std::string lower = toLowerAscii(name);
    if (lower.empty() || lower == "auto") {
      return MLIPBackend::Auto;
    }
    if (lower == "orbv3" || lower == "orb-v3" || lower == "orb") {
      return MLIPBackend::OrbV3;
    }
    if (lower == "mace") {
      return MLIPBackend::Mace;
    }
    if (lower == "torchgnn" || lower == "torch-gnn" || lower == "torch") {
      return MLIPBackend::TorchGNN;
    }
    return std::unexpected("Unknown MLIP backend '" + std::string(name) +
                           "'. Expected one of: auto, orbv3, mace, torchgnn.");
  } catch (...) {
    return std::unexpected("Failed to parse MLIP backend name.");
  }
}

MLIPBackend MLIPModelFactory::detectBackend(std::string_view model_path) noexcept {
  if (model_path.empty()) {
    return MLIPBackend::OrbV3;
  }

  try {
    const std::filesystem::path fs_path(model_path);
    if (hasOrbMagicHeader(fs_path)) {
      return MLIPBackend::OrbV3;
    }

    const std::string ext = toLowerAscii(fs_path.extension().string());
    if (ext == ".bin") {
      return MLIPBackend::OrbV3;
    }
    if (ext == ".model") {
      return MLIPBackend::Mace;
    }
    if (ext == ".pt" || ext == ".pth") {
      return MLIPBackend::TorchGNN;
    }
  } catch (...) {
    return MLIPBackend::OrbV3;
  }

  return MLIPBackend::OrbV3;
}

std::expected<std::unique_ptr<MLIPInterface>, std::string>
MLIPModelFactory::create(const MLIPModelConfig &config) {
  const MLIPBackend resolved =
      (config.backend == MLIPBackend::Auto) ? detectBackend(config.model_path) : config.backend;

  if (resolved == MLIPBackend::OrbV3) {
    return createOrbModel(config);
  }
  return createLibTorchModel(resolved, config);
}

} // namespace correlation::mlip
