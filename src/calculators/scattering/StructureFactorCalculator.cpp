/**
 * @file StructureFactorCalculator.cpp
 * @brief Implementation of structure factor S(Q) calculations.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/scattering/StructureFactorCalculator.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/scattering/detail/StructureFactorInternal.hpp"
#include "math/SIMDUtils.hpp"

#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
#include "calculators/gpu/GPUSQCalculator.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <tuple>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace {

using namespace sq_detail;

// Static registration of the calculator in the factory
const bool REGISTERED =
    CalculatorFactory::registerTypeSafe<StructureFactorCalculator>("StructureFactorCalculator");

struct CoordinateArrays {
  const real_t *x;
  const real_t *y;
  const real_t *z;
};

struct PhaseArrays {
  std::vector<real_t> *cos;
  std::vector<real_t> *sin;
};

struct PrecomputedPhases {
  const real_t *e1_cos;
  const real_t *e1_sin;
  const real_t *e2_cos;
  const real_t *e2_sin;
  const real_t *e3_cos;
  const real_t *e3_sin;
};

struct ThreadAccumulators {
  std::vector<real_t> *total_sum;
  std::vector<size_t> *total_count;
  std::vector<std::vector<real_t>> *partial_sums;
  std::vector<std::vector<size_t>> *partial_counts;
  std::vector<real_t> *c_total_sum;
  std::vector<std::vector<real_t>> *c_partial_sums;
};

void precomputePhases(int max_idx, const ReciprocalVector &rec_vec, size_t num_atoms,
                      const CoordinateArrays &coords, PhaseArrays phases) {
  phases.cos->resize((2 * max_idx + 1) * num_atoms);
  phases.sin->resize((2 * max_idx + 1) * num_atoms);

  real_t *cos_zero = &(*phases.cos)[max_idx * num_atoms];
  real_t *sin_zero = &(*phases.sin)[max_idx * num_atoms];
  std::fill_n(cos_zero, num_atoms, static_cast<real_t>(1.0));
  std::fill_n(sin_zero, num_atoms, static_cast<real_t>(0.0));

  if (max_idx == 0) {
    return;
  }

  // Compute initial phase and recurrence in double precision to prevent float quantization drift.
  std::vector<double> prev_cos_d(num_atoms);
  std::vector<double> prev_sin_d(num_atoms);
  std::vector<double> base_cos_d(num_atoms);
  std::vector<double> base_sin_d(num_atoms);

  real_t *cos_one = &(*phases.cos)[(1 + max_idx) * num_atoms];
  real_t *sin_one = &(*phases.sin)[(1 + max_idx) * num_atoms];
  real_t *cos_neg_one = &(*phases.cos)[(-1 + max_idx) * num_atoms];
  real_t *sin_neg_one = &(*phases.sin)[(-1 + max_idx) * num_atoms];

  const auto rx_d = static_cast<double>(rec_vec.x);
  const auto ry_d = static_cast<double>(rec_vec.y);
  const auto rz_d = static_cast<double>(rec_vec.z);
  for (size_t j = 0; j < num_atoms; ++j) {
    const double phase = rx_d * static_cast<double>(coords.x[j]) +
                         ry_d * static_cast<double>(coords.y[j]) +
                         rz_d * static_cast<double>(coords.z[j]);
    const double c_val = std::cos(phase);
    const double s_val = std::sin(phase);
    base_cos_d[j] = c_val;
    base_sin_d[j] = s_val;
    prev_cos_d[j] = c_val;
    prev_sin_d[j] = s_val;
    const auto c_out = static_cast<real_t>(c_val);
    const auto s_out = static_cast<real_t>(s_val);
    cos_one[j] = c_out;
    sin_one[j] = s_out;
    cos_neg_one[j] = c_out;
    sin_neg_one[j] = -s_out;
  }

  for (int h_idx = 2; h_idx <= max_idx; ++h_idx) {
    real_t *cos_curr = &(*phases.cos)[(h_idx + max_idx) * num_atoms];
    real_t *sin_curr = &(*phases.sin)[(h_idx + max_idx) * num_atoms];
    real_t *cos_neg = &(*phases.cos)[(-h_idx + max_idx) * num_atoms];
    real_t *sin_neg = &(*phases.sin)[(-h_idx + max_idx) * num_atoms];

    for (size_t j = 0; j < num_atoms; ++j) {
      const double c_val = prev_cos_d[j] * base_cos_d[j] - prev_sin_d[j] * base_sin_d[j];
      const double s_val = prev_sin_d[j] * base_cos_d[j] + prev_cos_d[j] * base_sin_d[j];
      prev_cos_d[j] = c_val;
      prev_sin_d[j] = s_val;
      const auto c_out = static_cast<real_t>(c_val);
      const auto s_out = static_cast<real_t>(s_val);
      cos_curr[j] = c_out;
      sin_curr[j] = s_out;
      cos_neg[j] = c_out;
      sin_neg[j] = -s_out;
    }
  }
}

inline void processSingleQVector(const QVector &q_vec, QBinning binning, size_t num_atoms,
                                 const ReciprocalBasis &basis,
                                 const std::vector<TypeBlock> &type_blocks,
                                 const std::vector<PartialInfo> &partials_info,
                                 const PrecomputedPhases &phases, ThreadAccumulators accum,
                                 std::vector<real_t> &type_cos, std::vector<real_t> &type_sin) {
  auto bin = static_cast<size_t>(q_vec.qmag / binning.width);
  if (bin == binning.num_bins && binning.num_bins > 0) {
    bin = binning.num_bins - 1;
  }
  if (bin >= binning.num_bins) {
    return;
  }

  // Compute cos/sin sums for each type block into thread-local reusable scratch buffers.
  type_cos.assign(type_blocks.size(), static_cast<real_t>(0.0));
  type_sin.assign(type_blocks.size(), static_cast<real_t>(0.0));

  for (size_t ti = 0; ti < type_blocks.size(); ++ti) {
    const size_t off = type_blocks[ti].offset;
    const size_t cnt = type_blocks[ti].count;
    const auto result =
        correlation::math::millerPhaseSum(correlation::math::MillerPhaseSumParams<real_t>{
            .cos1 = phases.e1_cos + (q_vec.h + basis.hmax) * num_atoms + off,
            .sin1 = phases.e1_sin + (q_vec.h + basis.hmax) * num_atoms + off,
            .cos2 = phases.e2_cos + (q_vec.k + basis.kmax) * num_atoms + off,
            .sin2 = phases.e2_sin + (q_vec.k + basis.kmax) * num_atoms + off,
            .cos3 = phases.e3_cos + (q_vec.l + basis.lmax) * num_atoms + off,
            .sin3 = phases.e3_sin + (q_vec.l + basis.lmax) * num_atoms + off,
            .count = cnt,
        });
    type_cos[ti] = result.cos_sum;
    type_sin[ti] = result.sin_sum;
  }

  // Accumulate total S(Q) via the full sum |rho(q)|^2 / N.
  auto full_cos = static_cast<real_t>(0.0);
  auto full_sin = static_cast<real_t>(0.0);
  for (size_t ti = 0; ti < type_blocks.size(); ++ti) {
    full_cos += type_cos[ti];
    full_sin += type_sin[ti];
  }
  const real_t sq_total =
      (full_cos * full_cos + full_sin * full_sin) / static_cast<real_t>(num_atoms);
  {
    real_t const y_total = sq_total - (*accum.c_total_sum)[bin];
    real_t const t_total = (*accum.total_sum)[bin] + y_total;
    (*accum.c_total_sum)[bin] = (t_total - (*accum.total_sum)[bin]) - y_total;
    (*accum.total_sum)[bin] = t_total;
  }
  (*accum.total_count)[bin] += 1;

  // Per-partial: S_AB(Q) = Re[rho_A(q)* · rho_B(q)] / sqrt(N_A * N_B)
  const size_t num_partials = partials_info.size();
  for (size_t pi = 0; pi < num_partials; ++pi) {
    const auto &pinfo = partials_info[pi];
    const size_t ti_a = pinfo.typeA_idx;
    const size_t ti_b = pinfo.typeB_idx;
    // Re[rho_A* rho_B] = cosA*cosB + sinA*sinB
    real_t const cross = type_cos[ti_a] * type_cos[ti_b] + type_sin[ti_a] * type_sin[ti_b];
    real_t const denom = std::sqrt(static_cast<real_t>(pinfo.N_A) * static_cast<real_t>(pinfo.N_B));
    real_t const sq_partial =
        (denom > static_cast<real_t>(0.0)) ? cross / denom : static_cast<real_t>(0.0);
    real_t const y_partial = sq_partial - (*accum.c_partial_sums)[pi][bin];
    real_t const t_partial = (*accum.partial_sums)[pi][bin] + y_partial;
    (*accum.c_partial_sums)[pi][bin] = (t_partial - (*accum.partial_sums)[pi][bin]) - y_partial;
    (*accum.partial_sums)[pi][bin] = t_partial;
    (*accum.partial_counts)[pi][bin] += 1;
  }
}

using LocalAccumulatorTuple =
    std::tuple<std::vector<real_t>, std::vector<size_t>, std::vector<std::vector<real_t>>,
               std::vector<std::vector<size_t>>, std::vector<real_t>,
               std::vector<std::vector<real_t>>>;

correlation::analysis::Histogram
createInitialHistogram(const QBinning &binning, const std::vector<PartialInfo> &partials_info) {
  correlation::analysis::Histogram s_q_hist;
  s_q_hist.bins.resize(binning.num_bins);
  s_q_hist.x_label = "Q";
  s_q_hist.title = "S(Q) — Structure Factor";
  s_q_hist.y_label = "S(Q)";
  s_q_hist.x_unit = "Å⁻¹";
  s_q_hist.y_unit = "";
  s_q_hist.description = "Structure Factor S(Q)";
  s_q_hist.file_suffix = "_S";
  for (size_t i = 0; i < binning.num_bins; ++i) {
    s_q_hist.bins[i] = (static_cast<real_t>(i) + static_cast<real_t>(0.5)) * binning.width;
  }

  for (const auto &partial : partials_info) {
    s_q_hist.partials[partial.key].assign(binning.num_bins, static_cast<real_t>(0.0));
  }
  return s_q_hist;
}

void combineAccumulators(tbb::enumerable_thread_specific<LocalAccumulatorTuple> &local_ets,
                         size_t num_q_bins, size_t num_partials, std::vector<real_t> &sq_total_sum,
                         std::vector<size_t> &sq_total_count,
                         std::vector<std::vector<real_t>> &partial_sums,
                         std::vector<std::vector<size_t>> &partial_counts) {
  std::vector<real_t> c_sq_total_sum(num_q_bins, static_cast<real_t>(0.0));
  std::vector<std::vector<real_t>> c_partial_sums(
      num_partials, std::vector<real_t>(num_q_bins, static_cast<real_t>(0.0)));

  local_ets.combine_each([&](const auto &local) {
    const auto &[lt_sum, lt_count, lp_sums, lp_counts, lc_sum, lcp_sums] = local;
    for (size_t i = 0; i < num_q_bins; ++i) {
      real_t const y_val = lt_sum[i] - c_sq_total_sum[i];
      real_t const t_val = sq_total_sum[i] + y_val;
      c_sq_total_sum[i] = (t_val - sq_total_sum[i]) - y_val;
      sq_total_sum[i] = t_val;

      sq_total_count[i] += lt_count[i];
    }
    for (size_t pi = 0; pi < num_partials; ++pi) {
      for (size_t i = 0; i < num_q_bins; ++i) {
        real_t const y_val = lp_sums[pi][i] - c_partial_sums[pi][i];
        real_t const t_val = partial_sums[pi][i] + y_val;
        c_partial_sums[pi][i] = (t_val - partial_sums[pi][i]) - y_val;
        partial_sums[pi][i] = t_val;

        partial_counts[pi][i] += lp_counts[pi][i];
      }
    }
  });
}

void normalizeAndStoreResults(correlation::analysis::Histogram &s_q_hist,
                              const std::vector<real_t> &sq_total_sum,
                              const std::vector<size_t> &sq_total_count,
                              const std::vector<std::vector<real_t>> &partial_sums,
                              const std::vector<std::vector<size_t>> &partial_counts,
                              const std::vector<PartialInfo> &partials_info, size_t num_q_bins) {
  const size_t num_partials = partials_info.size();
  std::vector<real_t> total_sq(num_q_bins, static_cast<real_t>(0.0));
  for (size_t i = 0; i < num_q_bins; ++i) {
    if (sq_total_count[i] > 0) {
      total_sq[i] = sq_total_sum[i] / static_cast<real_t>(sq_total_count[i]);
    }
  }

  for (size_t pi = 0; pi < num_partials; ++pi) {
    auto &out = s_q_hist.partials[partials_info[pi].key];
    for (size_t i = 0; i < num_q_bins; ++i) {
      if (partial_counts[pi][i] > 0) {
        out[i] = partial_sums[pi][i] / static_cast<real_t>(partial_counts[pi][i]);
      }
    }
  }

  s_q_hist.partials["Total"] = std::move(total_sq);
}

} // namespace

void StructureFactorCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {
  if (settings.q_bin_width <= 0 || settings.q_max <= 0) {
    throw std::invalid_argument("Q-space parameters must be positive.");
  }

  const correlation::core::Cell &cell = dists.cell();
  const auto &atoms = cell.atoms();
  const size_t num_atoms = atoms.size();
  if (num_atoms == 0) {
    return;
  }

#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
  static const GPUSQCalculator GPU_SQ_CALC;
  if (GPU_SQ_CALC.hasGPU() && cell.elements().size() == 1) {
    GPU_SQ_CALC.calculateFrame(dists, settings);
    return;
  }
#endif

  const auto q_max = static_cast<real_t>(settings.q_max);
  const auto q_bin_width = static_cast<real_t>(settings.q_bin_width);
  const auto num_q_bins = static_cast<size_t>(std::floor(q_max / q_bin_width));
  if (num_q_bins == 0) {
    throw std::invalid_argument("Q_max is too small for the given Q_bin_width.");
  }

  const real_t cell_volume = cell.volume();
  QBinning const binning{
      .width = q_bin_width,
      .num_bins = num_q_bins,
  };
  ReciprocalBasis const basis = computeReciprocalBasis(cell, q_max);

  // 3-tier dispatch:
  //   Tier 1 (Direct Full):        sq_exact_direct || num_atoms < 1000
  //   Tier 2 (3D NUFFT Full):      num_atoms >= 1000 && grid <= 4M cells && N*N_q > 20*N_s*M^3
  //   Tier 3 (Hybrid Stratified):  fallback ONLY when NUFFT grid exceeds memory cap
  const bool force_full_direct =
      settings.sq_exact_direct || (num_atoms < K_SMALL_CELL_ATOM_THRESHOLD);
  const NufftGridDims nufft_dims = computeNufftGridDims(basis);
  const size_t nufft_cells = nufft_dims.mx * nufft_dims.my * nufft_dims.mz;
  const bool nufft_fits_memory = (nufft_cells <= K_MAX_NUFFT_CELLS);

  const real_t q_direct_max = (force_full_direct || nufft_fits_memory)
                                  ? q_max
                                  : computeDirectQCutoff(cell_volume, q_max, q_bin_width);
  const bool use_stratified = (q_direct_max < q_max);

  std::vector<QVector> const q_vectors =
      use_stratified ? generateStratifiedQVectors(cell, basis, q_direct_max, binning)
                     : generateQVectors(basis, q_max);

  if (q_vectors.empty()) {
    return;
  }

  std::vector<TypeBlock> type_blocks;
  std::vector<real_t> x_s;
  std::vector<real_t> y_s;
  std::vector<real_t> z_s;
  buildTypeBlocks(atoms, type_blocks, x_s, y_s, z_s);

  const auto &ashcroft_weights = dists.getAshcroftWeights();
  std::vector<PartialInfo> const partials_info = buildPartialsInfo(type_blocks, ashcroft_weights);

  correlation::analysis::Histogram s_q_hist = createInitialHistogram(binning, partials_info);

  std::vector<real_t> sq_total_sum(num_q_bins, static_cast<real_t>(0.0));
  std::vector<size_t> sq_total_count(num_q_bins, 0);

  const size_t num_partials = partials_info.size();
  std::vector<std::vector<real_t>> partial_sums(
      num_partials, std::vector<real_t>(num_q_bins, static_cast<real_t>(0.0)));
  std::vector<std::vector<size_t>> partial_counts(num_partials, std::vector<size_t>(num_q_bins, 0));

  constexpr size_t K_NUFFT_COST_FACTOR = 20U;
  const bool nufft_cost_effective =
      (num_atoms * q_vectors.size()) > (K_NUFFT_COST_FACTOR * type_blocks.size() * nufft_cells);
  const bool use_nufft = !force_full_direct && nufft_fits_memory && nufft_cost_effective;
  const bool computed_via_nufft =
      use_nufft &&
      tryComputeSqViaNufft(cell, basis, q_vectors, binning, type_blocks, partials_info, x_s, y_s,
                           z_s, sq_total_sum, sq_total_count, partial_sums, partial_counts);

  if (!computed_via_nufft && !q_vectors.empty()) {
    std::vector<real_t> e1_cos;
    std::vector<real_t> e1_sin;
    std::vector<real_t> e2_cos;
    std::vector<real_t> e2_sin;
    std::vector<real_t> e3_cos;
    std::vector<real_t> e3_sin;

    precomputePhases(basis.hmax, basis.b1, num_atoms,
                     {.x = x_s.data(), .y = y_s.data(), .z = z_s.data()},
                     {.cos = &e1_cos, .sin = &e1_sin});
    precomputePhases(basis.kmax, basis.b2, num_atoms,
                     {.x = x_s.data(), .y = y_s.data(), .z = z_s.data()},
                     {.cos = &e2_cos, .sin = &e2_sin});
    precomputePhases(basis.lmax, basis.b3, num_atoms,
                     {.x = x_s.data(), .y = y_s.data(), .z = z_s.data()},
                     {.cos = &e3_cos, .sin = &e3_sin});

    tbb::enumerable_thread_specific<LocalAccumulatorTuple> local_ets([&] {
      return std::make_tuple(
          std::vector<real_t>(num_q_bins, static_cast<real_t>(0.0)),
          std::vector<size_t>(num_q_bins, 0),
          std::vector<std::vector<real_t>>(
              num_partials, std::vector<real_t>(num_q_bins, static_cast<real_t>(0.0))),
          std::vector<std::vector<size_t>>(num_partials, std::vector<size_t>(num_q_bins, 0)),
          std::vector<real_t>(num_q_bins, static_cast<real_t>(0.0)),
          std::vector<std::vector<real_t>>(
              num_partials, std::vector<real_t>(num_q_bins, static_cast<real_t>(0.0))));
    });

    tbb::parallel_for(tbb::blocked_range<size_t>(0, q_vectors.size()),
                      [&](const tbb::blocked_range<size_t> &range) {
                        auto &[local_total_sum, local_total_count, local_partial_sums,
                               local_partial_counts, local_c_total_sum, local_c_partial_sums] =
                            local_ets.local();
                        std::vector<real_t> type_cos(type_blocks.size(), static_cast<real_t>(0.0));
                        std::vector<real_t> type_sin(type_blocks.size(), static_cast<real_t>(0.0));

                        for (size_t qi = range.begin(); qi != range.end(); ++qi) {
                          processSingleQVector(q_vectors[qi], binning, num_atoms, basis,
                                               type_blocks, partials_info,
                                               {
                                                   .e1_cos = e1_cos.data(),
                                                   .e1_sin = e1_sin.data(),
                                                   .e2_cos = e2_cos.data(),
                                                   .e2_sin = e2_sin.data(),
                                                   .e3_cos = e3_cos.data(),
                                                   .e3_sin = e3_sin.data(),
                                               },
                                               {
                                                   .total_sum = &local_total_sum,
                                                   .total_count = &local_total_count,
                                                   .partial_sums = &local_partial_sums,
                                                   .partial_counts = &local_partial_counts,
                                                   .c_total_sum = &local_c_total_sum,
                                                   .c_partial_sums = &local_c_partial_sums,
                                               },
                                               type_cos, type_sin);
                        }
                      });

    combineAccumulators(local_ets, num_q_bins, num_partials, sq_total_sum, sq_total_count,
                        partial_sums, partial_counts);
  }

  normalizeAndStoreResults(s_q_hist, sq_total_sum, sq_total_count, partial_sums, partial_counts,
                           partials_info, num_q_bins);

  dists.addHistogram("S_q", std::move(s_q_hist));
}

} // namespace correlation::calculators
