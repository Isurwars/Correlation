/**
 * @file GPUSteinhardtCalculator.cu
 * @brief CUDA/HIP implementation of GPU-accelerated Steinhardt parameter calculation supporting
 * float and double.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/gpu/GPUBackend.hpp"
#include "calculators/gpu/GPUSteinhardtCalculator.hpp"
#include "calculators/order/SteinhardtCalculator.hpp"
#include "core/DeviceBuffer.hpp"
#include "core/GPUPortability.hpp"
#include "math/Constants.hpp"
#include "math/Precision.hpp"

#include <array>
#include <cmath>
#include <vector>

namespace correlation::calculators {

namespace {

const bool REGISTERED =
    CalculatorFactory::registerTypeSafe<GPUSteinhardtCalculator>("GPUSteinhardtCalculator");

bool hasGpuDevice() {
  int device_count = 0;
  hipError_t const err = hipGetDeviceCount(&device_count);
  return (err == hipSuccess && device_count > 0);
}

template <typename T> struct GPUPoint {
  T x;
  T y;
  T z;
};

template <typename T> struct SphericalHarmonicInput {
  T costheta;
  T phi;
};

template <typename T> struct SphericalHarmonicOutput {
  T *real_y;
  T *imag_y;
};

template <typename T> struct SteinhardtQ4Harmonics {
  std::array<T, 9> real{};
  std::array<T, 9> imag{};
};

template <typename T> struct SteinhardtQ6Harmonics {
  std::array<T, 13> real{};
  std::array<T, 13> imag{};
};

template <typename T> struct SteinhardtResult {
  T q4{static_cast<T>(0.0)};
  T q6{static_cast<T>(0.0)};
};

struct NeighborGraphPointers {
  const int *CORRELATION_RESTRICT offsets;
  const int *CORRELATION_RESTRICT indices;
};

template <typename T> struct SteinhardtOutputPointers {
  T *CORRELATION_RESTRICT q4_out;
  T *CORRELATION_RESTRICT q6_out;
};

// -------------------------------------------------------------------------
// Device helper: spherical harmonic Y_l^m for l=4 and l=6 (templated on T)
// -------------------------------------------------------------------------
template <typename T>
CORRELATION_DEVICE void computeY4m(SphericalHarmonicInput<T> input,
                                   SphericalHarmonicOutput<T> output) {
  T const costheta = input.costheta;
  T const phi = input.phi;
  T *real_y = output.real_y;
  T *imag_y = output.imag_y;

  T const sin2 = static_cast<T>(1.0) - costheta * costheta;
  T const sintheta = (sin2 > static_cast<T>(0.0)) ? std::sqrt(sin2) : static_cast<T>(0.0);

  T const p40 =
      static_cast<T>(0.125) * (static_cast<T>(35.0) * costheta * costheta * costheta * costheta -
                               static_cast<T>(30.0) * costheta * costheta + static_cast<T>(3.0));
  T const p41 = static_cast<T>(-2.5) * costheta *
                (static_cast<T>(7.0) * costheta * costheta - static_cast<T>(3.0)) * sintheta;
  T const p42 = static_cast<T>(7.5) *
                (static_cast<T>(7.0) * costheta * costheta - static_cast<T>(1.0)) * sin2;
  T const p43 = static_cast<T>(-105.0) * costheta * sintheta * sin2;
  T const p44 = static_cast<T>(105.0) * sin2 * sin2;

  T const norm0 = static_cast<T>(0.8462843753216345);
  T const norm1 = static_cast<T>(0.1892349391515120);
  T const norm2 = static_cast<T>(0.0446031029038193);
  T const norm3 = static_cast<T>(0.0119206806752224);
  T const norm4 = static_cast<T>(0.0042145970709046);

  std::array<T, 5> const poly = {p40 * norm0, p41 * norm1, p42 * norm2, p43 * norm3, p44 * norm4};

  for (int m_idx = 0; m_idx <= 4; ++m_idx) {
    T cos_mphi = std::cos(static_cast<T>(m_idx) * phi);
    T sin_mphi = std::sin(static_cast<T>(m_idx) * phi);

    *(real_y + m_idx + 4) = *(poly.data() + m_idx) * cos_mphi;
    *(imag_y + m_idx + 4) = *(poly.data() + m_idx) * sin_mphi;

    if (m_idx > 0) {
      T const sign = (m_idx % 2 == 0) ? static_cast<T>(1.0) : static_cast<T>(-1.0);
      *(real_y - m_idx + 4) = sign * *(poly.data() + m_idx) * cos_mphi;
      *(imag_y - m_idx + 4) = -sign * *(poly.data() + m_idx) * sin_mphi;
    }
  }
}

template <typename T>
CORRELATION_DEVICE void computeY6m(SphericalHarmonicInput<T> input,
                                   SphericalHarmonicOutput<T> output) {
  T const costheta = input.costheta;
  T const phi = input.phi;
  T *real_y = output.real_y;
  T *imag_y = output.imag_y;

  T const sin2 = static_cast<T>(1.0) - costheta * costheta;
  T const sintheta = (sin2 > static_cast<T>(0.0)) ? std::sqrt(sin2) : static_cast<T>(0.0);

  T const cos2 = costheta * costheta;
  T const cos4 = cos2 * cos2;
  T const cos6 = cos4 * cos2;

  T const p60 =
      static_cast<T>(0.0625) * (static_cast<T>(231.0) * cos6 - static_cast<T>(315.0) * cos4 +
                                static_cast<T>(105.0) * cos2 - static_cast<T>(5.0));
  T const p61 = static_cast<T>(-2.625) * costheta *
                (static_cast<T>(33.0) * cos4 - static_cast<T>(30.0) * cos2 + static_cast<T>(5.0)) *
                sintheta;
  T const p62 = static_cast<T>(13.125) *
                (static_cast<T>(33.0) * cos4 - static_cast<T>(18.0) * cos2 + static_cast<T>(1.0)) *
                sin2;
  T const p63 = static_cast<T>(-472.5) * costheta *
                (static_cast<T>(11.0) * cos2 - static_cast<T>(3.0)) * sintheta * sin2;
  T const p64 =
      static_cast<T>(472.5) * (static_cast<T>(11.0) * cos2 - static_cast<T>(1.0)) * sin2 * sin2;
  T const p65 = static_cast<T>(-10395.0) * costheta * sintheta * sin2 * sin2;
  T const p66 = static_cast<T>(10395.0) * sin2 * sin2 * sin2;

  T const norm0 = static_cast<T>(1.0171072362820548);
  T const norm1 = static_cast<T>(0.1569430538290060);
  T const norm2 = static_cast<T>(0.0248148756521035);
  T const norm3 = static_cast<T>(0.0041358126086839);
  T const norm4 = static_cast<T>(0.0007550926197968);
  T const norm5 = static_cast<T>(0.0001609862874555);
  T const norm6 = static_cast<T>(0.0000464727381991);

  std::array<T, 7> const poly = {
      p60 * norm0, p61 * norm1, p62 * norm2, p63 * norm3, p64 * norm4, p65 * norm5, p66 * norm6,
  };

  for (int m_idx = 0; m_idx <= 6; ++m_idx) {
    T cos_mphi = std::cos(static_cast<T>(m_idx) * phi);
    T sin_mphi = std::sin(static_cast<T>(m_idx) * phi);

    *(real_y + m_idx + 6) = *(poly.data() + m_idx) * cos_mphi;
    *(imag_y + m_idx + 6) = *(poly.data() + m_idx) * sin_mphi;

    if (m_idx > 0) {
      T const sign = (m_idx % 2 == 0) ? static_cast<T>(1.0) : static_cast<T>(-1.0);
      *(real_y - m_idx + 6) = sign * *(poly.data() + m_idx) * cos_mphi;
      *(imag_y - m_idx + 6) = -sign * *(poly.data() + m_idx) * sin_mphi;
    }
  }
}

// -------------------------------------------------------------------------
// CUDA Kernel: compute Steinhardt parameters Q4 and Q6 per atom
// -------------------------------------------------------------------------
template <typename T>
CORRELATION_GLOBAL void steinhardtKernel(GPUPoint<T> const *CORRELATION_RESTRICT atoms,
                                         NeighborGraphPointers graph, int num_atoms,
                                         SteinhardtOutputPointers<T> outputs) {

  int const atom_idx = static_cast<int>(blockIdx.x * blockDim.x + threadIdx.x);
  if (atom_idx >= num_atoms) {
    return;
  }

  int const start = *(graph.offsets + atom_idx);
  int const end = *(graph.offsets + atom_idx + 1);
  int const num_neighbors = end - start;

  if (num_neighbors < 2) {
    *(outputs.q4_out + atom_idx) = static_cast<T>(0.0);
    *(outputs.q6_out + atom_idx) = static_cast<T>(0.0);
    return;
  }

  std::array<T, 9> q4_real{};
  std::array<T, 9> q4_imag{};
  std::array<T, 13> q6_real{};
  std::array<T, 13> q6_imag{};
  int valid_neighbors = 0;

  for (int n_idx = start; n_idx < end; ++n_idx) {
    // atoms buffer holds exact PBC-resolved neighbor displacement vectors r_ij for each CSR edge.
    GPUPoint<T> const r_vec = *(atoms + n_idx);
    T const delta_x = r_vec.x;
    T const delta_y = r_vec.y;
    T const delta_z = r_vec.z;

    T const r_sq = delta_x * delta_x + delta_y * delta_y + delta_z * delta_z;
    T const r_val = std::sqrt(r_sq);

    if (r_val <= static_cast<T>(1e-12)) {
      continue;
    }
    ++valid_neighbors;

    T const costheta = delta_z / r_val;
    T const phi = std::atan2(delta_y, delta_x);

    std::array<T, 9> y4_r{};
    std::array<T, 9> y4_i{};
    std::array<T, 13> y6_r{};
    std::array<T, 13> y6_i{};

    computeY4m<T>(
        {
            .costheta = costheta,
            .phi = phi,
        },
        {
            .real_y = y4_r.data(),
            .imag_y = y4_i.data(),
        });
    computeY6m<T>(
        {
            .costheta = costheta,
            .phi = phi,
        },
        {
            .real_y = y6_r.data(),
            .imag_y = y6_i.data(),
        });

    for (int m_idx = 0; m_idx < 9; ++m_idx) {
      *(q4_real.data() + m_idx) += *(y4_r.data() + m_idx);
      *(q4_imag.data() + m_idx) += *(y4_i.data() + m_idx);
    }
    for (int m_idx = 0; m_idx < 13; ++m_idx) {
      *(q6_real.data() + m_idx) += *(y6_r.data() + m_idx);
      *(q6_imag.data() + m_idx) += *(y6_i.data() + m_idx);
    }
  }

  if (valid_neighbors < 2) {
    *(outputs.q4_out + atom_idx) = static_cast<T>(0.0);
    *(outputs.q6_out + atom_idx) = static_cast<T>(0.0);
    return;
  }

  T const inv_n = static_cast<T>(1.0) / static_cast<T>(valid_neighbors);
  T sum_sq4 = static_cast<T>(0.0);
  for (int m_idx = 0; m_idx < 9; ++m_idx) {
    *(q4_real.data() + m_idx) *= inv_n;
    *(q4_imag.data() + m_idx) *= inv_n;
    T const real4 = *(q4_real.data() + m_idx);
    T const imag4 = *(q4_imag.data() + m_idx);
    sum_sq4 += (real4 * real4 + imag4 * imag4);
  }

  T sum_sq6 = static_cast<T>(0.0);
  for (int m_idx = 0; m_idx < 13; ++m_idx) {
    *(q6_real.data() + m_idx) *= inv_n;
    *(q6_imag.data() + m_idx) *= inv_n;
    T const real6 = *(q6_real.data() + m_idx);
    T const imag6 = *(q6_imag.data() + m_idx);
    sum_sq6 += (real6 * real6 + imag6 * imag6);
  }

  T const pi_val = static_cast<T>(correlation::math::PI);
  T const norm_q4 = std::sqrt((static_cast<T>(4.0) * pi_val / static_cast<T>(9.0)) * sum_sq4);
  T const norm_q6 = std::sqrt((static_cast<T>(4.0) * pi_val / static_cast<T>(13.0)) * sum_sq6);

  *(outputs.q4_out + atom_idx) = norm_q4;
  *(outputs.q6_out + atom_idx) = norm_q6;
}

} // namespace

GPUSteinhardtCalculator::GPUSteinhardtCalculator() {
  int device_count = 0;
  const hipError_t err = hipGetDeviceCount(&device_count);
  has_gpu_ = (err == hipSuccess && device_count > 0);
}

void GPUSteinhardtCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {

  if (!has_gpu_) {
    const SteinhardtCalculator cpu_calc;
    cpu_calc.calculateFrame(dists, settings);
    return;
  }

  using T = real_t;

  if (!hasGpuDevice() || dists.neighbors() == nullptr) {
    const SteinhardtCalculator cpu_calc;
    cpu_calc.calculateFrame(dists, settings);
    return;
  }

  const auto &graph = dists.neighbors()->neighborGraph();
  const auto &cell = dists.cell();
  const auto &atoms = cell.atoms();
  size_t const num_atoms = atoms.size();

  if (num_atoms == 0) {
    return;
  }

  std::vector<int> h_offsets(num_atoms + 1, 0);
  std::vector<GPUPoint<T>> h_bond_vecs;

  for (size_t i = 0; i < num_atoms; ++i) {
    const auto &neighbors = graph.getNeighbors(i);
    h_offsets[i] = static_cast<int>(h_bond_vecs.size());
    for (const auto &neighbor : neighbors) {
      h_bond_vecs.push_back(GPUPoint<T>{
          .x = static_cast<T>(neighbor.r_ij.x()),
          .y = static_cast<T>(neighbor.r_ij.y()),
          .z = static_cast<T>(neighbor.r_ij.z()),
      });
    }
  }
  h_offsets[num_atoms] = static_cast<int>(h_bond_vecs.size());

  if (h_bond_vecs.empty()) {
    auto histograms = SteinhardtCalculator::calculate(dists.cell(), dists.neighbors());
    for (auto &[name, hist] : histograms) {
      dists.addHistogram(name, std::move(hist));
    }
    return;
  }

  correlation::core::gpu::DeviceBuffer<GPUPoint<T>> d_bonds(h_bond_vecs.size());
  correlation::core::gpu::DeviceBuffer<int> d_offsets(num_atoms + 1);
  correlation::core::gpu::DeviceBuffer<T> d_q4(num_atoms);
  correlation::core::gpu::DeviceBuffer<T> d_q6(num_atoms);

  d_bonds.copyFromHost(h_bond_vecs.data(), h_bond_vecs.size());
  d_offsets.copyFromHost(h_offsets.data(), num_atoms + 1);

  int const block_size = 256;
  int const grid_size = (static_cast<int>(num_atoms) + block_size - 1) / block_size;
  hipLaunchKernelGGL(steinhardtKernel<T>, grid_size, block_size, 0, nullptr, d_bonds.get(),
                     NeighborGraphPointers{.offsets = d_offsets.get(), .indices = nullptr},
                     static_cast<int>(num_atoms),
                     SteinhardtOutputPointers<T>{.q4_out = d_q4.get(), .q6_out = d_q6.get()});
  correlation::core::gpu::hipCheck(hipDeviceSynchronize());

  std::vector<T> h_q4(num_atoms, static_cast<T>(0.0));
  std::vector<T> h_q6(num_atoms, static_cast<T>(0.0));
  d_q4.copyToHost(h_q4.data(), num_atoms);
  d_q6.copyToHost(h_q6.data(), num_atoms);

  size_t const bins_q = 100;
  T const q_max = static_cast<T>(1.0);
  T const d_q = q_max / static_cast<T>(bins_q);

  correlation::analysis::Histogram hist_q4;
  hist_q4.x_label = "Q4";
  hist_q4.title = "Steinhardt Q4 Interface Parameter (GPU)";
  hist_q4.y_label = "Probability";
  hist_q4.x_unit = "dimensionless";
  hist_q4.y_unit = "counts";
  hist_q4.description = "Steinhardt Q4 Bond Orientational Order Parameter (GPU)";
  hist_q4.file_suffix = "_Q4_gpu";
  hist_q4.bins.resize(bins_q);
  std::vector<real_t> q4_bins(bins_q, static_cast<real_t>(0.0));

  correlation::analysis::Histogram hist_q6;
  hist_q6.x_label = "Q6";
  hist_q6.title = "Steinhardt Q6 Interface Parameter (GPU)";
  hist_q6.y_label = "Probability";
  hist_q6.x_unit = "dimensionless";
  hist_q6.y_unit = "counts";
  hist_q6.description = "Steinhardt Q6 Bond Orientational Order Parameter (GPU)";
  hist_q6.file_suffix = "_Q6_gpu";
  hist_q6.bins.resize(bins_q);
  std::vector<real_t> q6_bins(bins_q, static_cast<real_t>(0.0));

  for (size_t bin_idx = 0; bin_idx < bins_q; ++bin_idx) {
    *(hist_q4.bins.data() + bin_idx) =
        static_cast<real_t>((static_cast<T>(bin_idx) + static_cast<T>(0.5)) * d_q);
    *(hist_q6.bins.data() + bin_idx) =
        static_cast<real_t>((static_cast<T>(bin_idx) + static_cast<T>(0.5)) * d_q);
  }

  for (size_t i = 0; i < num_atoms; ++i) {
    T const q4_val = *(h_q4.data() + i);
    T const q6_val = *(h_q6.data() + i);
    if (q4_val >= static_cast<T>(0.0) && q4_val < q_max) {
      auto const bin = static_cast<size_t>(q4_val / d_q);
      if (bin < bins_q) {
        *(q4_bins.data() + bin) += static_cast<real_t>(1.0);
      }
    }
    if (q6_val >= static_cast<T>(0.0) && q6_val < q_max) {
      auto const bin = static_cast<size_t>(q6_val / d_q);
      if (bin < bins_q) {
        *(q6_bins.data() + bin) += static_cast<real_t>(1.0);
      }
    }
  }

  hist_q4.partials["Total"] = q4_bins;
  hist_q6.partials["Total"] = q6_bins;

  correlation::analysis::Histogram q4_copy = hist_q4;
  q4_copy.file_suffix = "_Q4";
  dists.addHistogram("Q4", std::move(q4_copy));
  dists.addHistogram("Q4_gpu", std::move(hist_q4));

  correlation::analysis::Histogram q6_copy = hist_q6;
  q6_copy.file_suffix = "_Q6";
  dists.addHistogram("Q6", std::move(q6_copy));
  dists.addHistogram("Q6_gpu", std::move(hist_q6));
}

namespace gpu::detail {

void computeSteinhardtCudaHip(analysis::DistributionFunctions &dists,
                              const analysis::AnalysisSettings &settings) {
  const GPUSteinhardtCalculator calc;
  calc.calculateFrame(dists, settings);
}

} // namespace gpu::detail

} // namespace correlation::calculators
