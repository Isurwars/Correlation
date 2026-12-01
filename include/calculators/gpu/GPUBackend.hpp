/**
 * @file GPUBackend.hpp
 * @brief Unified backend-agnostic GPU compute interface and factory (CUDA/HIP, SYCL, CPU fallback).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/spatial/AngleCalculator.hpp"
#include "calculators/spatial/DistanceCalculator.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"
#include "math/Precision.hpp"

#include <cstdint>
#include <string_view>

namespace correlation::calculators::gpu {

/**
 * @brief Selects a concrete GPU/CPU execution backend.
 */
enum class GPUBackendKind : uint8_t {
  Auto,        ///< Automatically select best available hardware backend (CUDA/HIP > SYCL > CPU).
  CudaHip,     ///< NVIDIA CUDA or AMD ROCm HIP backend (falls back to CPU if no device present).
  Sycl,        ///< Khronos SYCL / Intel oneAPI backend (falls back to CPU if no device present).
  CpuFallback, ///< Always execute on multi-threaded CPU reference calculators.
};

/**
 * @brief Unified parameters for GPU/CPU static structure factor S(Q) evaluation.
 */
struct GPUSQRequest {
  real_t q_min = static_cast<real_t>(0.0);
  real_t q_max = static_cast<real_t>(20.0);
  real_t q_bin_width = static_cast<real_t>(0.05);
};

/**
 * @brief Unified parameters for GPU/CPU X-Ray Diffraction (XRD) evaluation.
 */
struct GPUXRDRequest {
  real_t lambda = static_cast<real_t>(1.5406);
  real_t theta_min = static_cast<real_t>(10.0);
  real_t theta_max = static_cast<real_t>(80.0);
  real_t bin_width = static_cast<real_t>(0.1);
};

/**
 * @brief Unified parameters for GPU/CPU 3-body plane angle histogram evaluation.
 */
struct GPUAngleRequest {
  real_t bin_width_deg = static_cast<real_t>(1.0);
  real_t min_angle_deg = static_cast<real_t>(0.0);
  real_t max_angle_deg = static_cast<real_t>(180.0);
};

/**
 * @brief Pure abstract boundary interface for accelerated structural analysis backends.
 */
class IGPUBackend {
public:
  IGPUBackend() = default;
  virtual ~IGPUBackend() = default;
  IGPUBackend(const IGPUBackend &) = delete;
  IGPUBackend &operator=(const IGPUBackend &) = delete;
  IGPUBackend(IGPUBackend &&) = delete;
  IGPUBackend &operator=(IGPUBackend &&) = delete;

  /// Human-readable backend identifier (e.g. "CUDA/HIP", "SYCL", "CPU Fallback").
  [[nodiscard]] virtual std::string_view name() const noexcept = 0;

  /// Enumerated backend kind.
  [[nodiscard]] virtual GPUBackendKind kind() const noexcept = 0;

  /// True if the underlying hardware device is present and ready.
  [[nodiscard]] virtual bool isAvailable() const noexcept = 0;

  /// Compute pairwise distances, neighbor graph CSR, and optional raw radial histograms.
  virtual void computeDistances(const core::Cell &cell, real_t cutoff_sq,
                                const analysis::BondCutoffMatrix &bond_cutoffs,
                                bool ignore_periodic_self_interactions,
                                core::NeighborGraph &out_graph, RawHistogramTensor *out_histograms,
                                DistanceCalculationConfig hist_config = {}) const = 0;

  /// Compute 3-body bond angle tensor from a precomputed neighbor graph.
  virtual void computeAngles(const core::Cell &cell, const core::NeighborGraph &graph,
                             AngleTensor &out_angles) const = 0;

  /// Compute normalized 3-body plane-angle distribution histogram.
  [[nodiscard]] virtual analysis::Histogram
  computeAngleHistogram(const core::Cell &cell, const core::NeighborGraph &graph,
                        const GPUAngleRequest &params = {}) const = 0;

  /// Compute static structure factor S(Q).
  [[nodiscard]] virtual analysis::Histogram
  computeSQ(const core::Cell &cell, const GPUSQRequest &params = {}) const = 0;

  /// Compute X-Ray Diffraction intensity I(2theta).
  [[nodiscard]] virtual analysis::Histogram
  computeXRD(const core::Cell &cell, const GPUXRDRequest &params = {}) const = 0;

  /// Compute Steinhardt bond-orientational order parameters into DistributionFunctions.
  virtual void computeSteinhardt(analysis::DistributionFunctions &dists,
                                 const analysis::AnalysisSettings &settings) const = 0;
};

/**
 * @brief Factory / registry returning singleton backend instances.
 */
class GPUBackendFactory {
public:
  /// Returns the highest-priority available backend (CUDA/HIP > SYCL > CPU Fallback).
  [[nodiscard]] static const IGPUBackend &bestAvailable() noexcept;

  /// Returns a specific backend (GPUBackendKind::Auto delegates to bestAvailable()).
  [[nodiscard]] static const IGPUBackend &get(GPUBackendKind kind) noexcept;

  /// True if any hardware GPU backend (CUDA/HIP or SYCL) is available.
  [[nodiscard]] static bool hasHardwareGpu() noexcept;
};

namespace detail {

[[nodiscard]] bool hasCudaHipDevice() noexcept;

void computeDistancesCudaHip(const core::Cell &cell, real_t cutoff_sq,
                             const analysis::BondCutoffMatrix &bond_cutoffs,
                             bool ignore_periodic_self_interactions, core::NeighborGraph &out_graph,
                             RawHistogramTensor *out_histograms,
                             DistanceCalculationConfig hist_config);

[[nodiscard]] analysis::Histogram computeSQCudaHip(const core::Cell &cell,
                                                   const GPUSQRequest &params);

[[nodiscard]] analysis::Histogram computeXRDCudaHip(const core::Cell &cell,
                                                    const GPUXRDRequest &params);

void computeSteinhardtCudaHip(analysis::DistributionFunctions &dists,
                              const analysis::AnalysisSettings &settings);

} // namespace detail

} // namespace correlation::calculators::gpu
