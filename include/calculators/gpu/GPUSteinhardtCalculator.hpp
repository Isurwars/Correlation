/**
 * @file GPUSteinhardtCalculator.hpp
 * @brief GPU-accelerated Steinhardt bond-order parameter calculator (Q4, Q6, W6) with CPU fallback.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 *
 * When compiled with CORRELATION_USE_CUDA, this calculator performs spherical
 * harmonic evaluations and bond-order accumulations on the GPU. If no
 * compatible GPU is found at runtime, it falls back to the CPU SteinhardtCalculator.
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"

namespace correlation::calculators {

/**
 * @class GPUSteinhardtCalculator
 * @brief Computes Steinhardt parameters (Q4, Q6, W6) on GPU (CUDA/HIP) with automatic CPU fallback.
 */
class GPUSteinhardtCalculator : public BaseCalculator {
public:
  GPUSteinhardtCalculator();

  [[nodiscard]] std::string_view getName() const override {
    return "Steinhardt Order Parameters (GPU)";
  }
  [[nodiscard]] std::string_view getShortName() const override { return "Steinhardt_GPU"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kLocalOrder; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "GPU-accelerated Steinhardt bond-orientational parameters (Q4, Q6, W6). "
           "Falls back to CPU when no compatible GPU is detected.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  /**
   * @brief Calculates Steinhardt order parameters on a frame.
   * @param[in,out] dists DistributionFunctions target container.
   * @param[in] settings Analysis configuration settings.
   */
  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Checks if a functional CUDA/HIP device was detected during instantiation.
   * @return True if GPU backend is available.
   */
  [[nodiscard]] bool hasGPU() const noexcept { return has_gpu_; }

private:
  bool has_gpu_{false};
};

} // namespace correlation::calculators
