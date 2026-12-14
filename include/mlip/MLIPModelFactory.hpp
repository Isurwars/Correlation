/**
 * @file MLIPModelFactory.hpp
 * @brief Unified factory for instantiating MLIP inference engines (ORB-v3, MACE, TorchGNN).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "mlip/MLIPInterface.hpp"

#include <cstdint>
#include <expected>
#include <memory>
#include <string>
#include <string_view>

namespace correlation::mlip {

/**
 * @enum MLIPBackend
 * @brief Supported Machine Learning Interatomic Potential inference backends.
 */
enum class MLIPBackend : std::uint8_t {
  Auto = 0,     /**< Auto-detect backend from file magic bytes or extension. */
  OrbV3 = 1,    /**< Native C++23 ORB-v3 + LDOSHead binary weight engine (.bin). */
  Mace = 2,     /**< LibTorch MACE TorchScript engine (.model / .pt). */
  TorchGNN = 3, /**< LibTorch generic TorchScript GNN engine (.pt). */
};

/**
 * @struct MLIPModelConfig
 * @brief Runtime configuration for instantiating an MLIP inference engine.
 */
struct MLIPModelConfig {
  MLIPBackend backend{MLIPBackend::Auto};  /**< Target backend (or Auto for detection). */
  std::string model_path;                  /**< Filesystem path to model weights (empty = auto). */
  std::string device{"cpu"};               /**< Execution device ("cpu", "cuda", "cuda:0"). */
  real_t cutoff{static_cast<real_t>(0.0)}; /**< Neighbor cutoff in Å (<= 0 uses model default). */
};

/**
 * @class MLIPModelFactory
 * @brief Factory for constructing MLIPInterface implementations from unified runtime options.
 */
class MLIPModelFactory {
public:
  /**
   * @brief Returns whether LibTorch inference support was compiled into this binary.
   * @return True if CORRELATION_HAS_LIBTORCH is defined.
   */
  [[nodiscard]] static bool hasLibTorch() noexcept;

  /**
   * @brief Returns whether a specific MLIPBackend is available in the current build.
   * @param[in] backend Backend enum value to query.
   * @return True if the backend can be instantiated in this build.
   */
  [[nodiscard]] static bool isBackendAvailable(MLIPBackend backend) noexcept;

  /**
   * @brief Returns a canonical display name for an MLIPBackend value.
   * @param[in] backend Backend enum value.
   * @return Lowercase canonical identifier ("auto", "orbv3", "mace", "torchgnn").
   */
  [[nodiscard]] static std::string_view backendName(MLIPBackend backend) noexcept;

  /**
   * @brief Parses a case-insensitive backend string into an MLIPBackend enum.
   * @param[in] name Backend name (e.g. "auto", "orbv3", "orb", "mace", "torchgnn", "torch").
   * @return Parsed MLIPBackend, or an error string if unrecognized.
   */
  [[nodiscard]] static std::expected<MLIPBackend, std::string>
  parseBackend(std::string_view name) noexcept;

  /**
   * @brief Detects the most appropriate concrete backend from a model file path.
   *
   * Inspects the 8-byte magic header ("CORRORB3") when the file is readable, then falls back
   * to lowercase file extension (`.bin` -> OrbV3, `.model` -> Mace, `.pt`/`.pth` -> TorchGNN).
   * Empty paths default to OrbV3 (which auto-discovers `cellulose_ldos.bin`).
   *
   * @param[in] model_path Path to the model artifact.
   * @return Concrete MLIPBackend (never returns MLIPBackend::Auto).
   */
  [[nodiscard]] static MLIPBackend detectBackend(std::string_view model_path) noexcept;

  /**
   * @brief Creates and validates an MLIPInterface engine for the given configuration.
   * @param[in] config Unified MLIP runtime configuration.
   * @return Loaded MLIPInterface instance, or a diagnostic error string on failure.
   */
  [[nodiscard]] static std::expected<std::unique_ptr<MLIPInterface>, std::string>
  create(const MLIPModelConfig &config);
};

} // namespace correlation::mlip
