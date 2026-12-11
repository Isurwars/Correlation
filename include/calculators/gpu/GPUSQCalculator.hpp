/**
 * @file GPUSQCalculator.hpp
 * @brief GPU-accelerated structure factor S(Q) calculator with CPU fallback.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 *
 * When compiled with CORRELATION_USE_CUDA, this calculator performs the
 * plane-wave summation on an Nvidia GPU. If no compatible device is found
 * at runtime, it transparently falls back to the CPU-based
 * StructureFactorCalculator.
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

namespace correlation::calculators {

/**
 * @class GPUSQCalculator
 * @brief Computes S(Q) on the GPU (CUDA) with automatic CPU fallback.
 *
 * Build requirements:
 *   - Compile with `-DBUILD_WITH_CUDA=ON` and a CUDA toolkit.
 *   - The .cu translation unit (GPUSQCalculator.cu) contains the kernel.
 *
 * Runtime behaviour:
 *   - On construction the class probes `cudaGetDeviceCount()`.
 *   - If no device is found, `calculateFrame()` forwards to the CPU
 *     StructureFactorCalculator.
 */
class GPUSQCalculator : public BaseCalculator {
public:
  GPUSQCalculator();

  [[nodiscard]] std::string_view getName() const override {
    return "Static Structure Factor (GPU)";
  }
  [[nodiscard]] std::string_view getShortName() const override { return "S_Q_GPU"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kScattering; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "GPU-accelerated static structure factor S(Q). Falls back to CPU "
           "when no compatible GPU is detected.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Calculates static structure factor S(Q) on a frame using GPU if available.
   * @param[in,out] dists DistributionFunctions target container.
   * @param[in] settings Analysis configuration settings.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /// Returns true when a usable CUDA device was found at construction.
  [[nodiscard]] bool hasGPU() const noexcept { return has_gpu_; }

private:
  bool has_gpu_{false};
};

} // namespace correlation::calculators
