/**
 * @file NufftScatteringKernel.cpp
 * @brief 3D FINUFFT exponential-of-semicircle spreading, pruned real-to-complex FFT, and
 * deconvolution kernels for StructureFactorCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/scattering/detail/StructureFactorInternal.hpp"
#include "math/Constants.hpp"
#include "math/FFTUtils.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <span>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <vector>

namespace correlation::calculators::sq_detail {

namespace {

void computePrunedRealToComplex3dFft(const std::vector<double> &real_grid,
                                     std::vector<std::complex<double>> &cgrid, NufftGridDims dims) {
  cgrid.resize(dims.mx * dims.my * dims.nz_out);

  // 1. Real-input FFT along z-pencils, retaining only k_z in [0, lmax] (Hermitian symmetry)
  tbb::enumerable_thread_specific<std::vector<std::complex<double>>> tls_z(
      [dims] { return std::vector<std::complex<double>>(dims.mz); });
  tbb::parallel_for(tbb::blocked_range<size_t>(0, dims.mx * dims.my),
                    [&](const tbb::blocked_range<size_t> &range) {
                      auto &line = tls_z.local();
                      for (size_t xy_idx = range.begin(); xy_idx != range.end(); ++xy_idx) {
                        const double *src = real_grid.data() + (xy_idx * dims.mz);
                        for (size_t idx_z = 0; idx_z < dims.mz; ++idx_z) {
                          line[idx_z] = std::complex<double>{src[idx_z], 0.0};
                        }
                        correlation::math::computeFFT(line, false);
                        std::copy_n(line.data(), dims.nz_out,
                                    cgrid.data() + (xy_idx * dims.nz_out));
                      }
                    });

  // 2. FFT along y-pencils (pruned z-range: nz_out slices instead of mz)
  tbb::enumerable_thread_specific<std::vector<std::complex<double>>> tls_y(
      [dims] { return std::vector<std::complex<double>>(dims.my); });
  tbb::parallel_for(tbb::blocked_range<size_t>(0, dims.mx * dims.nz_out),
                    [&](const tbb::blocked_range<size_t> &range) {
                      auto &line = tls_y.local();
                      for (size_t xz_idx = range.begin(); xz_idx != range.end(); ++xz_idx) {
                        const size_t idx_x = xz_idx / dims.nz_out;
                        const size_t idx_z = xz_idx % dims.nz_out;
                        const size_t x_off = idx_x * dims.my * dims.nz_out + idx_z;
                        for (size_t idx_y = 0; idx_y < dims.my; ++idx_y) {
                          line[idx_y] = cgrid[x_off + (idx_y * dims.nz_out)];
                        }
                        correlation::math::computeFFT(line, false);
                        for (size_t idx_y = 0; idx_y < dims.my; ++idx_y) {
                          cgrid[x_off + (idx_y * dims.nz_out)] = line[idx_y];
                        }
                      }
                    });

  // 3. FFT along x-pencils (pruned z-range: nz_out slices instead of mz)
  tbb::enumerable_thread_specific<std::vector<std::complex<double>>> tls_x(
      [dims] { return std::vector<std::complex<double>>(dims.mx); });
  const size_t stride_x = dims.my * dims.nz_out;
  tbb::parallel_for(tbb::blocked_range<size_t>(0, dims.my * dims.nz_out),
                    [&](const tbb::blocked_range<size_t> &range) {
                      auto &line = tls_x.local();
                      for (size_t yz_idx = range.begin(); yz_idx != range.end(); ++yz_idx) {
                        for (size_t idx_x = 0; idx_x < dims.mx; ++idx_x) {
                          line[idx_x] = cgrid[(idx_x * stride_x) + yz_idx];
                        }
                        correlation::math::computeFFT(line, false);
                        for (size_t idx_x = 0; idx_x < dims.mx; ++idx_x) {
                          cgrid[(idx_x * stride_x) + yz_idx] = line[idx_x];
                        }
                      }
                    });
}

struct EsKernelSpec {
  int max_idx;
  size_t grid_dim;
  double half_support;
  double beta;
};

[[nodiscard]] std::vector<double> buildEsDeconvTable(EsKernelSpec spec) {
  constexpr size_t K_QUAD_PTS = 64U;
  const double step_t = (2.0 * spec.half_support) / static_cast<double>(K_QUAD_PTS);
  std::array<double, K_QUAD_PTS> quad_t{};
  std::array<double, K_QUAD_PTS> quad_phi{};
  for (size_t q_idx = 0; q_idx < K_QUAD_PTS; ++q_idx) {
    const double t_val = -spec.half_support + (static_cast<double>(q_idx) + 0.5) * step_t;
    const double u_val = t_val / spec.half_support;
    const double rad = std::max(0.0, 1.0 - (u_val * u_val));
    quad_t.at(q_idx) = t_val;
    quad_phi.at(q_idx) = std::exp(spec.beta * (std::sqrt(rad) - 1.0)) * step_t;
  }

  std::vector<double> inv_deconv(static_cast<size_t>(spec.max_idx) + 1U, 1.0);
  const double two_pi_over_m = correlation::math::TWO_PI / static_cast<double>(spec.grid_dim);
  for (int idx = 0; idx <= spec.max_idx; ++idx) {
    const double k_val = static_cast<double>(idx) * two_pi_over_m;
    double phi_hat = 0.0;
    for (size_t q_idx = 0; q_idx < K_QUAD_PTS; ++q_idx) {
      phi_hat += quad_phi.at(q_idx) * std::cos(k_val * quad_t.at(q_idx));
    }
    inv_deconv[static_cast<size_t>(idx)] = (std::abs(phi_hat) > 1e-15) ? (1.0 / phi_hat) : 0.0;
  }
  return inv_deconv;
}

void spreadSpeciesOntoRealGrid(const correlation::core::Cell &cell, const TypeBlock &block,
                               std::span<const real_t> x_s, std::span<const real_t> y_s,
                               std::span<const real_t> z_s, NufftGridDims dims, double beta,
                               std::vector<double> &real_grid) {
  constexpr int K_HALF_WIDTH = 3;
  constexpr size_t K_SPAN = (2U * static_cast<size_t>(K_HALF_WIDTH)) + 1U;
  constexpr double K_INV_SUPPORT = 1.0 / (static_cast<double>(K_HALF_WIDTH) + 0.5);
  const auto &inv_lat = cell.inverseLatticeVectors();

  real_grid.assign(dims.mx * dims.my * dims.mz, 0.0);
  std::array<double, K_SPAN> weight_x{};
  std::array<double, K_SPAN> weight_y{};
  std::array<double, K_SPAN> weight_z{};
  std::array<size_t, K_SPAN> ix_arr{};
  std::array<size_t, K_SPAN> iy_arr{};
  std::array<size_t, K_SPAN> iz_arr{};

  const auto wrap_mod = [](int val, size_t mod) noexcept -> size_t {
    const auto mod_i = static_cast<int>(mod);
    int rem = val % mod_i;
    if (rem < 0) {
      rem += mod_i;
    }
    return static_cast<size_t>(rem);
  };
  const auto eval_es = [beta](double diff) noexcept -> double {
    const double u_val = diff * K_INV_SUPPORT;
    const double rad = 1.0 - (u_val * u_val);
    return (rad > 0.0) ? std::exp(beta * (std::sqrt(rad) - 1.0)) : 0.0;
  };

  for (size_t a_idx = block.offset; a_idx < block.offset + block.count; ++a_idx) {
    const correlation::math::Vector3<real_t> pos{x_s[a_idx], y_s[a_idx], z_s[a_idx]};
    const auto frac = inv_lat * pos;
    const double frac_x = static_cast<double>(frac.x()) - std::floor(static_cast<double>(frac.x()));
    const double frac_y = static_cast<double>(frac.y()) - std::floor(static_cast<double>(frac.y()));
    const double frac_z = static_cast<double>(frac.z()) - std::floor(static_cast<double>(frac.z()));

    const double grid_x = frac_x * static_cast<double>(dims.mx);
    const double grid_y = frac_y * static_cast<double>(dims.my);
    const double grid_z = frac_z * static_cast<double>(dims.mz);
    const auto n0_x = static_cast<int>(std::llround(grid_x));
    const auto n0_y = static_cast<int>(std::llround(grid_y));
    const auto n0_z = static_cast<int>(std::llround(grid_z));

    for (size_t slot = 0; slot < K_SPAN; ++slot) {
      const int off = static_cast<int>(slot) - K_HALF_WIDTH;
      weight_x.at(slot) = eval_es(static_cast<double>(n0_x + off) - grid_x);
      weight_y.at(slot) = eval_es(static_cast<double>(n0_y + off) - grid_y);
      weight_z.at(slot) = eval_es(static_cast<double>(n0_z + off) - grid_z);
      ix_arr.at(slot) = wrap_mod(n0_x + off, dims.mx);
      iy_arr.at(slot) = wrap_mod(n0_y + off, dims.my);
      iz_arr.at(slot) = wrap_mod(n0_z + off, dims.mz);
    }

    for (size_t sx = 0; sx < K_SPAN; ++sx) {
      const size_t x_base = ix_arr.at(sx) * dims.my;
      for (size_t sy = 0; sy < K_SPAN; ++sy) {
        const double wxy = weight_x.at(sx) * weight_y.at(sy);
        const size_t xy_base = (x_base + iy_arr.at(sy)) * dims.mz;
        for (size_t sz = 0; sz < K_SPAN; ++sz) {
          real_grid[xy_base + iz_arr.at(sz)] += wxy * weight_z.at(sz);
        }
      }
    }
  }
}

struct NufftDeconvTables {
  const std::vector<double> *inv_dx;
  const std::vector<double> *inv_dy;
  const std::vector<double> *inv_dz;
};

void accumulateNufftQVectors(std::span<const QVector> q_vectors, QBinning binning,
                             NufftGridDims dims,
                             const std::vector<std::vector<std::complex<double>>> &species_grids,
                             NufftDeconvTables deconv_tables,
                             const std::vector<PartialInfo> &partials_info, size_t num_atoms,
                             std::vector<real_t> &sq_total_sum, std::vector<size_t> &sq_total_count,
                             std::vector<std::vector<real_t>> &partial_sums,
                             std::vector<std::vector<size_t>> &partial_counts) {
  const size_t num_types = species_grids.size();
  const auto inv_num_atoms = 1.0 / static_cast<double>(num_atoms);
  std::vector<double> inv_sqrt_na_nb(partials_info.size(), 0.0);
  for (size_t p_idx = 0; p_idx < partials_info.size(); ++p_idx) {
    const double prod = static_cast<double>(partials_info[p_idx].N_A) *
                        static_cast<double>(partials_info[p_idx].N_B);
    inv_sqrt_na_nb[p_idx] = (prod > 0.0) ? (1.0 / std::sqrt(prod)) : 0.0;
  }

  const auto wrap_idx = [](int h_val, size_t grid_n) noexcept -> size_t {
    return (h_val >= 0) ? static_cast<size_t>(h_val)
                        : static_cast<size_t>(static_cast<int>(grid_n) + h_val);
  };

  const auto &inv_dx = *deconv_tables.inv_dx;
  const auto &inv_dy = *deconv_tables.inv_dy;
  const auto &inv_dz = *deconv_tables.inv_dz;

  std::vector<double> total_sum_d(binning.num_bins, 0.0);
  std::vector<std::vector<double>> partial_sums_d(partials_info.size(),
                                                  std::vector<double>(binning.num_bins, 0.0));
  std::vector<double> type_cos(num_types, 0.0);
  std::vector<double> type_sin(num_types, 0.0);

  for (const auto &q_vec : q_vectors) {
    auto bin = static_cast<size_t>(q_vec.qmag / binning.width);
    if (bin == binning.num_bins && binning.num_bins > 0) {
      bin = binning.num_bins - 1U;
    }
    if (bin >= binning.num_bins) {
      continue;
    }
    const int sign = (q_vec.l < 0) ? -1 : 1;
    const size_t idx_x = wrap_idx(sign * q_vec.h, dims.mx);
    const size_t idx_y = wrap_idx(sign * q_vec.k, dims.my);
    const auto idx_z = static_cast<size_t>(std::abs(q_vec.l));
    const size_t flat_idx = (idx_x * dims.my + idx_y) * dims.nz_out + idx_z;
    const double deconv = inv_dx[static_cast<size_t>(std::abs(q_vec.h))] *
                          inv_dy[static_cast<size_t>(std::abs(q_vec.k))] * inv_dz[idx_z];
    const auto im_sign = static_cast<double>(sign);

    double total_cos = 0.0;
    double total_sin = 0.0;
    for (size_t t_idx = 0; t_idx < num_types; ++t_idx) {
      const auto raw_rho = species_grids[t_idx][flat_idx] * deconv;
      const double rho_re = raw_rho.real();
      const double rho_im = im_sign * raw_rho.imag();
      type_cos[t_idx] = rho_re;
      type_sin[t_idx] = rho_im;
      total_cos += rho_re;
      total_sin += rho_im;
    }

    total_sum_d[bin] += (total_cos * total_cos + total_sin * total_sin) * inv_num_atoms;
    ++sq_total_count[bin];

    for (size_t p_idx = 0; p_idx < partials_info.size(); ++p_idx) {
      const auto &p_info = partials_info[p_idx];
      const double re_prod = type_cos[p_info.typeA_idx] * type_cos[p_info.typeB_idx] +
                             type_sin[p_info.typeA_idx] * type_sin[p_info.typeB_idx];
      partial_sums_d[p_idx][bin] += re_prod * inv_sqrt_na_nb[p_idx];
      ++partial_counts[p_idx][bin];
    }
  }

  for (size_t bin = 0; bin < binning.num_bins; ++bin) {
    sq_total_sum[bin] = static_cast<real_t>(total_sum_d[bin]);
  }
  for (size_t p_idx = 0; p_idx < partials_info.size(); ++p_idx) {
    for (size_t bin = 0; bin < binning.num_bins; ++bin) {
      partial_sums[p_idx][bin] = static_cast<real_t>(partial_sums_d[p_idx][bin]);
    }
  }
}

} // namespace

NufftGridDims computeNufftGridDims(const ReciprocalBasis &basis) {
  return NufftGridDims{
      .mx = correlation::math::findNextGoodFFTSize(3U * static_cast<size_t>(basis.hmax) + 2U),
      .my = correlation::math::findNextGoodFFTSize(3U * static_cast<size_t>(basis.kmax) + 2U),
      .mz = correlation::math::findNextGoodFFTSize(3U * static_cast<size_t>(basis.lmax) + 2U),
      .nz_out = static_cast<size_t>(basis.lmax) + 1U,
  };
}

bool tryComputeSqViaNufft(const correlation::core::Cell &cell, const ReciprocalBasis &basis,
                          std::span<const QVector> q_vectors, QBinning binning,
                          const std::vector<TypeBlock> &type_blocks,
                          const std::vector<PartialInfo> &partials_info,
                          std::span<const real_t> x_s, std::span<const real_t> y_s,
                          std::span<const real_t> z_s, std::vector<real_t> &sq_total_sum,
                          std::vector<size_t> &sq_total_count,
                          std::vector<std::vector<real_t>> &partial_sums,
                          std::vector<std::vector<size_t>> &partial_counts) {
  // 1.5x oversampled FINUFFT ES kernel (7^3 = 343 stencil, ~2e-4 accuracy) + pruned real-input FFT
  constexpr double K_ES_HALF_SUPPORT = 3.5;
  constexpr double K_ES_BETA = 10.5;

  const NufftGridDims dims = computeNufftGridDims(basis);
  if (dims.mx * dims.my * dims.mz > K_MAX_NUFFT_CELLS) {
    return false;
  }

  const size_t num_types = type_blocks.size();
  std::vector<std::vector<double>> real_grids(num_types);
  tbb::parallel_for(static_cast<size_t>(0), num_types, [&](size_t t_idx) {
    spreadSpeciesOntoRealGrid(cell, type_blocks[t_idx], x_s, y_s, z_s, dims, K_ES_BETA,
                              real_grids[t_idx]);
  });

  std::vector<std::vector<std::complex<double>>> species_grids(num_types);
  for (size_t t_idx = 0; t_idx < num_types; ++t_idx) {
    computePrunedRealToComplex3dFft(real_grids[t_idx], species_grids[t_idx], dims);
    real_grids[t_idx].clear();
    real_grids[t_idx].shrink_to_fit();
  }

  const auto inv_dx = buildEsDeconvTable({.max_idx = basis.hmax,
                                          .grid_dim = dims.mx,
                                          .half_support = K_ES_HALF_SUPPORT,
                                          .beta = K_ES_BETA});
  const auto inv_dy = buildEsDeconvTable({.max_idx = basis.kmax,
                                          .grid_dim = dims.my,
                                          .half_support = K_ES_HALF_SUPPORT,
                                          .beta = K_ES_BETA});
  const auto inv_dz = buildEsDeconvTable({.max_idx = basis.lmax,
                                          .grid_dim = dims.mz,
                                          .half_support = K_ES_HALF_SUPPORT,
                                          .beta = K_ES_BETA});

  accumulateNufftQVectors(q_vectors, binning, dims, species_grids,
                          {.inv_dx = &inv_dx, .inv_dy = &inv_dy, .inv_dz = &inv_dz}, partials_info,
                          x_s.size(), sq_total_sum, sq_total_count, partial_sums, partial_counts);
  return true;
}

} // namespace correlation::calculators::sq_detail
