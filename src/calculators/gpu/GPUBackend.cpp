/**
 * @file GPUBackend.cpp
 * @brief Implementation of unified GPU compute backends (CUDA/HIP, SYCL, CPU fallback).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/gpu/GPUBackend.hpp"
#include "calculators/gpu/SYCLUtils.hpp"
#include "calculators/order/SteinhardtCalculator.hpp"
#include "calculators/scattering/StructureFactorCalculator.hpp"
#include "calculators/scattering/XRDCalculator.hpp"
#include "calculators/spatial/AngleCalculator.hpp"
#include "calculators/spatial/DistanceCalculator.hpp"
#include "calculators/spatial/PADCalculator.hpp"
#include "calculators/spatial/RDFCalculator.hpp"
#include "math/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace correlation::calculators::gpu {

namespace {

void accumulateAnglesIntoBins(const AngleTensor &angles, const GPUAngleRequest &params,
                              size_t num_bins, std::vector<uint64_t> &counts,
                              uint64_t &total_counts) noexcept {
  for (size_t i = 0; i < angles.size(); ++i) {
    for (size_t j = 0; j < angles[i].size(); ++j) {
      for (size_t k = i; k < angles[i][j].size(); ++k) {
        for (const real_t rad : angles[i][j][k]) {
          const real_t deg = rad * static_cast<real_t>(math::RAD_TO_DEG);
          if (deg < params.min_angle_deg || deg > params.max_angle_deg) {
            continue;
          }
          auto bin = static_cast<size_t>((deg - params.min_angle_deg) / params.bin_width_deg);
          if (bin == num_bins) {
            bin = num_bins - 1U;
          }
          ++counts[bin];
          ++total_counts;
        }
      }
    }
  }
}

[[nodiscard]] analysis::Histogram computeAngleHistogramCpu(const core::Cell &cell,
                                                           const core::NeighborGraph &graph,
                                                           const GPUAngleRequest &params) {
  if (params.bin_width_deg <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("Angle bin_width_deg must be strictly positive.");
  }
  if (params.max_angle_deg <= params.min_angle_deg) {
    throw std::invalid_argument("max_angle_deg must be greater than min_angle_deg.");
  }

  AngleTensor angles;
  AngleCalculator::compute(cell, graph, angles);

  const size_t num_bins = std::max<size_t>(
      1U, static_cast<size_t>(
              std::ceil((params.max_angle_deg - params.min_angle_deg) / params.bin_width_deg)));

  analysis::Histogram hist;
  hist.title = "PAD(θ) Normalized";
  hist.x_label = "θ";
  hist.y_label = "P(θ)";
  hist.x_unit = "°";
  hist.y_unit = "°⁻¹";
  hist.description = "Plane-Angle Distribution (Normalized)";
  hist.file_suffix = "_PAD";
  hist.bins.resize(num_bins);
  for (size_t i = 0; i < num_bins; ++i) {
    hist.bins[i] = params.min_angle_deg +
                   (static_cast<real_t>(i) + static_cast<real_t>(0.5)) * params.bin_width_deg;
  }

  std::vector<uint64_t> counts(num_bins, 0U);
  uint64_t total_counts = 0U;
  accumulateAnglesIntoBins(angles, params, num_bins, counts, total_counts);

  auto &total = hist.partials["Total"];
  total.assign(num_bins, static_cast<real_t>(0.0));
  if (total_counts > 0U) {
    const double inv_norm =
        1.0 / (static_cast<double>(total_counts) * static_cast<double>(params.bin_width_deg));
    for (size_t i = 0; i < num_bins; ++i) {
      total[i] = static_cast<real_t>(static_cast<double>(counts[i]) * inv_norm);
    }
  }
  return hist;
}

[[nodiscard]] analysis::Histogram computeSQCpu(const core::Cell &cell, const GPUSQRequest &params) {
  if (params.q_max <= static_cast<real_t>(0.0) || params.q_bin_width <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("q_max and q_bin_width must be strictly positive.");
  }
  if (cell.atomCount() == 0) {
    const auto num_bins =
        std::max<size_t>(1U, static_cast<size_t>(std::ceil(params.q_max / params.q_bin_width)));
    analysis::Histogram hist;
    hist.title = "Structure Factor S(Q)";
    hist.x_label = "Q";
    hist.y_label = "S(Q)";
    hist.x_unit = "Å⁻¹";
    hist.y_unit = "";
    hist.file_suffix = "_S_q";
    hist.bins.resize(num_bins);
    for (size_t i = 0; i < num_bins; ++i) {
      hist.bins[i] = (static_cast<real_t>(i) + static_cast<real_t>(0.5)) * params.q_bin_width;
    }
    hist.partials["Total"].assign(num_bins, static_cast<real_t>(0.0));
    return hist;
  }

  analysis::DistributionFunctions dists(cell);
  analysis::AnalysisSettings settings{};
  settings.q_max = params.q_max;
  settings.q_bin_width = params.q_bin_width;
  const StructureFactorCalculator cpu_calc;
  cpu_calc.calculateFrame(dists, settings);
  return dists.getHistogram("S_q");
}

[[nodiscard]] analysis::Histogram computeXRDCpu(const core::Cell &cell,
                                                const GPUXRDRequest &params) {
  if (params.bin_width <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("Angular resolution bin_width must be strictly positive.");
  }
  if (params.theta_max <= params.theta_min) {
    throw std::invalid_argument("theta_max must be greater than theta_min.");
  }
  if (params.lambda <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("Wavelength lambda must be strictly positive.");
  }

  const size_t num_bins =
      static_cast<size_t>((params.theta_max - params.theta_min) / params.bin_width) + 1U;
  if (cell.atomCount() == 0) {
    analysis::Histogram hist;
    hist.title = "X-Ray Diffraction (XRD)";
    hist.x_label = "2θ";
    hist.y_label = "Intensity";
    hist.x_unit = "°";
    hist.y_unit = "a.u.";
    hist.file_suffix = "_XRD";
    hist.bins.resize(num_bins);
    for (size_t i = 0; i < num_bins; ++i) {
      hist.bins[i] = params.theta_min + static_cast<real_t>(i) * params.bin_width;
    }
    hist.partials["Total"].assign(num_bins, static_cast<real_t>(0.0));
    return hist;
  }

  analysis::DistributionFunctions dists(cell);
  analysis::AnalysisSettings settings{};
  settings.r_max = static_cast<real_t>(10.0);
  settings.r_bin_width = static_cast<real_t>(0.05);
  settings.xrd_params.lambda = params.lambda;
  settings.xrd_params.theta_min = params.theta_min;
  settings.xrd_params.theta_max = params.theta_max;
  settings.xrd_params.bin_width = params.bin_width;

  const RDFCalculator rdf_calc;
  rdf_calc.calculateFrame(dists, settings);
  const XRDCalculator xrd_calc;
  xrd_calc.calculateFrame(dists, settings);
  return dists.getHistogram("XRD");
}

class CpuFallbackBackend final : public IGPUBackend {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CPU Fallback"; }
  [[nodiscard]] GPUBackendKind kind() const noexcept override {
    return GPUBackendKind::CpuFallback;
  }
  [[nodiscard]] bool isAvailable() const noexcept override { return true; }

  void computeDistances(const core::Cell &cell, real_t cutoff_sq,
                        const analysis::BondCutoffMatrix &bond_cutoffs,
                        bool ignore_periodic_self_interactions, core::NeighborGraph &out_graph,
                        RawHistogramTensor *out_histograms,
                        DistanceCalculationConfig hist_config) const override {
    DistanceCalculator::compute(cell, cutoff_sq, bond_cutoffs, ignore_periodic_self_interactions,
                                out_graph, out_histograms, hist_config);
  }

  void computeAngles(const core::Cell &cell, const core::NeighborGraph &graph,
                     AngleTensor &out_angles) const override {
    AngleCalculator::compute(cell, graph, out_angles);
  }

  [[nodiscard]] analysis::Histogram
  computeAngleHistogram(const core::Cell &cell, const core::NeighborGraph &graph,
                        const GPUAngleRequest &params) const override {
    return computeAngleHistogramCpu(cell, graph, params);
  }

  [[nodiscard]] analysis::Histogram computeSQ(const core::Cell &cell,
                                              const GPUSQRequest &params) const override {
    return computeSQCpu(cell, params);
  }

  [[nodiscard]] analysis::Histogram computeXRD(const core::Cell &cell,
                                               const GPUXRDRequest &params) const override {
    return computeXRDCpu(cell, params);
  }

  void computeSteinhardt(analysis::DistributionFunctions &dists,
                         const analysis::AnalysisSettings &settings) const override {
    const SteinhardtCalculator cpu_calc;
    cpu_calc.calculateFrame(dists, settings);
  }
};

class CudaHipBackend final : public IGPUBackend {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "CUDA/HIP"; }
  [[nodiscard]] GPUBackendKind kind() const noexcept override { return GPUBackendKind::CudaHip; }
  [[nodiscard]] bool isAvailable() const noexcept override { return detail::hasCudaHipDevice(); }

  void computeDistances(const core::Cell &cell, real_t cutoff_sq,
                        const analysis::BondCutoffMatrix &bond_cutoffs,
                        bool ignore_periodic_self_interactions, core::NeighborGraph &out_graph,
                        RawHistogramTensor *out_histograms,
                        DistanceCalculationConfig hist_config) const override {
    if (!isAvailable()) {
      GPUBackendFactory::get(GPUBackendKind::CpuFallback)
          .computeDistances(cell, cutoff_sq, bond_cutoffs, ignore_periodic_self_interactions,
                            out_graph, out_histograms, hist_config);
      return;
    }
    detail::computeDistancesCudaHip(cell, cutoff_sq, bond_cutoffs,
                                    ignore_periodic_self_interactions, out_graph, out_histograms,
                                    hist_config);
  }

  void computeAngles(const core::Cell &cell, const core::NeighborGraph &graph,
                     AngleTensor &out_angles) const override {
    GPUBackendFactory::get(GPUBackendKind::CpuFallback).computeAngles(cell, graph, out_angles);
  }

  [[nodiscard]] analysis::Histogram
  computeAngleHistogram(const core::Cell &cell, const core::NeighborGraph &graph,
                        const GPUAngleRequest &params) const override {
    return GPUBackendFactory::get(GPUBackendKind::CpuFallback)
        .computeAngleHistogram(cell, graph, params);
  }

  [[nodiscard]] analysis::Histogram computeSQ(const core::Cell &cell,
                                              const GPUSQRequest &params) const override {
    if (!isAvailable()) {
      return computeSQCpu(cell, params);
    }
    return detail::computeSQCudaHip(cell, params);
  }

  [[nodiscard]] analysis::Histogram computeXRD(const core::Cell &cell,
                                               const GPUXRDRequest &params) const override {
    if (!isAvailable()) {
      return computeXRDCpu(cell, params);
    }
    return detail::computeXRDCudaHip(cell, params);
  }

  void computeSteinhardt(analysis::DistributionFunctions &dists,
                         const analysis::AnalysisSettings &settings) const override {
    if (!isAvailable()) {
      GPUBackendFactory::get(GPUBackendKind::CpuFallback).computeSteinhardt(dists, settings);
      return;
    }
    detail::computeSteinhardtCudaHip(dists, settings);
  }
};

class SyclBackend final : public IGPUBackend {
public:
  [[nodiscard]] std::string_view name() const noexcept override { return "SYCL"; }
  [[nodiscard]] GPUBackendKind kind() const noexcept override { return GPUBackendKind::Sycl; }
  [[nodiscard]] bool isAvailable() const noexcept override {
    return sycl_gpu::hasSyclGpuDevice();
  }

  void computeDistances(const core::Cell &cell, real_t cutoff_sq,
                        const analysis::BondCutoffMatrix &bond_cutoffs,
                        bool ignore_periodic_self_interactions, core::NeighborGraph &out_graph,
                        RawHistogramTensor *out_histograms,
                        DistanceCalculationConfig hist_config) const override {
    GPUBackendFactory::get(GPUBackendKind::CpuFallback)
        .computeDistances(cell, cutoff_sq, bond_cutoffs, ignore_periodic_self_interactions,
                          out_graph, out_histograms, hist_config);
  }

  void computeAngles(const core::Cell &cell, const core::NeighborGraph &graph,
                     AngleTensor &out_angles) const override {
    GPUBackendFactory::get(GPUBackendKind::CpuFallback).computeAngles(cell, graph, out_angles);
  }

  [[nodiscard]] analysis::Histogram
  computeAngleHistogram(const core::Cell &cell, const core::NeighborGraph &graph,
                        const GPUAngleRequest &params) const override {
    return GPUBackendFactory::get(GPUBackendKind::CpuFallback)
        .computeAngleHistogram(cell, graph, params);
  }

  [[nodiscard]] analysis::Histogram computeSQ(const core::Cell &cell,
                                              const GPUSQRequest &params) const override {
    return computeSQCpu(cell, params);
  }

  [[nodiscard]] analysis::Histogram computeXRD(const core::Cell &cell,
                                               const GPUXRDRequest &params) const override {
    return computeXRDCpu(cell, params);
  }

  void computeSteinhardt(analysis::DistributionFunctions &dists,
                         const analysis::AnalysisSettings &settings) const override {
    GPUBackendFactory::get(GPUBackendKind::CpuFallback).computeSteinhardt(dists, settings);
  }
};

const IGPUBackend &cpuFallbackSingleton() noexcept {
  static const CpuFallbackBackend INSTANCE;
  return INSTANCE;
}

const IGPUBackend &cudaHipSingleton() noexcept {
  static const CudaHipBackend INSTANCE;
  return INSTANCE;
}

const IGPUBackend &syclSingleton() noexcept {
  static const SyclBackend INSTANCE;
  return INSTANCE;
}

} // namespace

const IGPUBackend &GPUBackendFactory::bestAvailable() noexcept {
  if (const auto &cuda_hip = cudaHipSingleton(); cuda_hip.isAvailable()) {
    return cuda_hip;
  }
  if (const auto &sycl = syclSingleton(); sycl.isAvailable()) {
    return sycl;
  }
  return cpuFallbackSingleton();
}

const IGPUBackend &GPUBackendFactory::get(GPUBackendKind kind) noexcept {
  switch (kind) {
  case GPUBackendKind::CudaHip:
    return cudaHipSingleton();
  case GPUBackendKind::Sycl:
    return syclSingleton();
  case GPUBackendKind::CpuFallback:
    return cpuFallbackSingleton();
  case GPUBackendKind::Auto:
  default:
    return bestAvailable();
  }
}

bool GPUBackendFactory::hasHardwareGpu() noexcept {
  return cudaHipSingleton().isAvailable() || syclSingleton().isAvailable();
}

} // namespace correlation::calculators::gpu
