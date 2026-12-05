/**
 * @file DistanceCalculator.cpp
 * @brief Implementation of pairwise distance calculations.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/DistanceCalculator.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "calculators/spatial/CellListTraversal.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/Precision.hpp"
#include "math/SIMDUtils.hpp"

#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
#include "calculators/gpu/GPUBackend.hpp"
#endif

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <memory>
#include <mutex>
#include <span>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <utility>
#include <vector>

namespace correlation::calculators {

void DistanceCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions & /*dists*/,
    const correlation::analysis::AnalysisSettings & /*settings*/) const {}

namespace {
using detail::BinSortedPositions;
using detail::buildBinSortedPositions;
using detail::buildSearchGridConfig;
using detail::computePeriodicShiftAndBin;
using detail::SearchGridConfig;
using detail::SoACoordinates;

/**
 * @struct ThreadLocalBond
 * @brief Compact directed edge in flat thread-local storage.
 */
struct ThreadLocalBond {
  uint32_t from;
  uint32_t to;
  real_t distance;
  correlation::math::Vector3<real_t> r_ij;
};

/**
 * @struct FlatBondCutoff
 * @brief Flat lookup entry for species-pair bond distance cutoffs.
 */
struct FlatBondCutoff {
  real_t min_sq = 0.0;
  real_t max_sq = 0.0;
};

/**
 * @struct ThreadLocalConfig
 * @brief Thread-local configuration parameters.
 */
struct ThreadLocalConfig {
  size_t num_elements = 0;
  real_t cutoff_sq = 0.0;
  real_t r_max_sq = 0.0;
  real_t inv_r_bin_width = 0.0;
  size_t num_bins = 0;
  bool has_histograms = false;
};

/**
 * @struct EvalContext
 * @brief Read-only per-frame context passed to zero-copy bin evaluators.
 */
struct EvalContext {
  SoACoordinates sorted_coords;
  const size_t *orig_indices{nullptr};
  const int16_t *sorted_element_ids{nullptr};
  const size_t *bin_offsets{nullptr};
  std::span<const FlatBondCutoff> flat_cutoffs;
  const correlation::math::Matrix3<real_t> *lattice{nullptr};
  const SearchGridConfig *grid_config{nullptr};
  bool ignore_periodic_self_interactions{true};
};

/**
 * @struct AtomEvalState
 * @brief Per-atom immutable state during bin evaluation.
 */
struct AtomEvalState {
  size_t atom_slot{0};
  size_t orig_idx{0};
  int type_a{-1};
  correlation::math::Vector3<real_t> pos;
};

[[nodiscard]] constexpr bool isPositiveShift(int shift_x, int shift_y, int shift_z) noexcept {
  return (shift_x > 0) || (shift_x == 0 && shift_y > 0) ||
         (shift_x == 0 && shift_y == 0 && shift_z > 0);
}

/**
 * @struct ThreadLocalDistances
 * @brief Cache-line aligned thread-local storage for zero-copy distance calculation and inline
 * histogramming.
 */
struct alignas(64) ThreadLocalDistances {
  std::vector<uint64_t>
      flat_histograms; ///< Flat raw histogram bins [(e1 * num_elements + e2) * num_bins + bin].
  std::vector<ThreadLocalBond> bonds; ///< Local flat bond/neighbor lists.
  real_t cutoff_sq = 0.0;
  real_t r_max_sq = 0.0;
  real_t inv_r_bin_width = 0.0;
  size_t num_bins = 0;
  size_t num_elements = 0;
  bool has_histograms = false;
  uint64_t last_epoch = 0;

  std::vector<real_t> dsq_scratch; ///< Scratch for SIMD squared distance results per bin.
  std::vector<size_t> hit_slots;   ///< Compacted surviving bin slots (d_sq < cutoff_sq).
  std::vector<real_t> hit_dsq;     ///< Compacted surviving squared distances.
  std::vector<real_t> hit_dist;    ///< Batched SIMD sqrt distances for surviving hits.

  void ensureScratchCapacity(size_t count) {
    if (dsq_scratch.size() < count) {
      const size_t new_cap = std::max(count, dsq_scratch.size() * 2U);
      dsq_scratch.resize(new_cap);
      hit_slots.resize(new_cap);
      hit_dsq.resize(new_cap);
      hit_dist.resize(new_cap);
    }
  }

  void reset(ThreadLocalConfig config) {
    cutoff_sq = config.cutoff_sq;
    r_max_sq = config.r_max_sq;
    inv_r_bin_width = config.inv_r_bin_width;
    num_bins = config.num_bins;
    num_elements = config.num_elements;
    has_histograms = config.has_histograms;
    bonds.clear();

    const size_t total_bins = has_histograms ? (num_elements * num_elements * num_bins) : 0U;
    if (flat_histograms.size() != total_bins) {
      flat_histograms.assign(total_bins, 0U);
    } else if (total_bins > 0U) {
      std::ranges::fill(flat_histograms, 0U);
    }
  }

  explicit ThreadLocalDistances(ThreadLocalConfig config = {}) {
    reset(config);
    ensureScratchCapacity(256);
    bonds.reserve(2048);
  }

  void processSurvivingHits(const AtomEvalState &atom, real_t ref_x, real_t ref_y, real_t ref_z,
                            size_t hit_count, const EvalContext &ctx) {
    // Contiguous sqrt pass: auto-vectorizes to AVX2 vsqrtps / vsqrtpd
    const real_t *CORRELATION_RESTRICT in_dsq = hit_dsq.data();
    real_t *CORRELATION_RESTRICT out_dist = hit_dist.data();
    for (size_t hit = 0; hit < hit_count; ++hit) {
      out_dist[hit] = std::sqrt(in_dsq[hit]);
    }

    const bool type_a_valid = atom.type_a >= 0 && std::cmp_less(atom.type_a, num_elements);
    const size_t row_a = type_a_valid ? (static_cast<size_t>(atom.type_a) * num_elements) : 0U;

    for (size_t hit = 0; hit < hit_count; ++hit) {
      const size_t slot_j = hit_slots[hit];
      const real_t d_sq = in_dsq[hit];
      const real_t dist = out_dist[hit];
      const int type_b = static_cast<int>(ctx.sorted_element_ids[slot_j]);
      if (!type_a_valid || type_b < 0 || std::cmp_greater_equal(type_b, num_elements)) {
        continue;
      }

      const size_t j_idx = ctx.orig_indices[slot_j];
      const size_t pair_idx = row_a + static_cast<size_t>(type_b);

      if (has_histograms && d_sq < r_max_sq) {
        const auto bin_idx = static_cast<size_t>(dist * inv_r_bin_width);
        if (bin_idx < num_bins) {
          ++flat_histograms[pair_idx * num_bins + bin_idx];
          if (atom.orig_idx != j_idx && atom.type_a != type_b) {
            const size_t pair_ba =
                static_cast<size_t>(type_b) * num_elements + static_cast<size_t>(atom.type_a);
            ++flat_histograms[pair_ba * num_bins + bin_idx];
          }
        }
      }

      if (pair_idx < ctx.flat_cutoffs.size()) {
        const auto &range = ctx.flat_cutoffs[pair_idx];
        if (d_sq >= range.min_sq && d_sq <= range.max_sq) {
          const correlation::math::Vector3<real_t> r_ij{
              ctx.sorted_coords.x[slot_j] - ref_x,
              ctx.sorted_coords.y[slot_j] - ref_y,
              ctx.sorted_coords.z[slot_j] - ref_z,
          };
          const auto u_from = static_cast<uint32_t>(atom.orig_idx);
          const auto u_to = static_cast<uint32_t>(j_idx);
          bonds.push_back(ThreadLocalBond{
              .from = u_from,
              .to = u_to,
              .distance = dist,
              .r_ij = r_ij,
          });
          bonds.push_back(ThreadLocalBond{
              .from = u_to,
              .to = u_from,
              .distance = dist,
              .r_ij = static_cast<real_t>(-1.0) * r_ij,
          });
        }
      }
    }
  }

  void evaluateBinRange(const AtomEvalState &atom, size_t range_start, size_t range_end,
                        const correlation::math::Vector3<real_t> &disp, bool skip_self_slot,
                        const EvalContext &ctx) {
    if (range_start >= range_end) {
      return;
    }
    const size_t count = range_end - range_start;
    ensureScratchCapacity(count);

    const real_t ref_x = atom.pos.x() - disp.x();
    const real_t ref_y = atom.pos.y() - disp.y();
    const real_t ref_z = atom.pos.z() - disp.z();

    const correlation::math::PositionBlock block{
        .x = ctx.sorted_coords.x + range_start,
        .y = ctx.sorted_coords.y + range_start,
        .z = ctx.sorted_coords.z + range_start,
        .count = count,
    };
    correlation::math::computeDsqBlock(ref_x, ref_y, ref_z, block, dsq_scratch.data());

    size_t hit_count = 0;
    const real_t *CORRELATION_RESTRICT dsq_ptr = dsq_scratch.data();
    const real_t c_sq = cutoff_sq;
    if (!skip_self_slot) {
      for (size_t k = 0; k < count; ++k) {
        const real_t d_sq = dsq_ptr[k];
        if (d_sq < c_sq) {
          hit_slots[hit_count] = range_start + k;
          hit_dsq[hit_count] = d_sq;
          ++hit_count;
        }
      }
    } else {
      for (size_t k = 0; k < count; ++k) {
        const size_t slot_j = range_start + k;
        const real_t d_sq = dsq_ptr[k];
        if (d_sq < c_sq && slot_j != atom.atom_slot) {
          hit_slots[hit_count] = slot_j;
          hit_dsq[hit_count] = d_sq;
          ++hit_count;
        }
      }
    }

    if (hit_count > 0U) {
      processSurvivingHits(atom, ref_x, ref_y, ref_z, hit_count, ctx);
    }
  }

  void evaluateSmallCell(const AtomEvalState &atom, const EvalContext &ctx) {
    const size_t bin_start = ctx.bin_offsets[0];
    const size_t bin_end = ctx.bin_offsets[1];
    const correlation::math::Vector3<real_t> zero_disp{0.0, 0.0, 0.0};

    // Primary cell: strictly upper triangular slots [slot + 1, bin_end)
    evaluateBinRange(atom, atom.atom_slot + 1U, bin_end, zero_disp, false, ctx);

    // Precomputed lexicographically positive multi-image shifts (n > 0)
    for (const auto &disp : ctx.grid_config->small_cell_shifts) {
      evaluateBinRange(atom, bin_start, bin_end, disp, ctx.ignore_periodic_self_interactions, ctx);
    }
  }

  void evaluatePartitionedInterior(const AtomEvalState &atom, int current_bin,
                                   const EvalContext &ctx) {
    const correlation::math::Vector3<real_t> zero_disp{0.0, 0.0, 0.0};

    // Current bin: upper triangular slots [slot + 1, bin_end)
    evaluateBinRange(atom, atom.atom_slot + 1U, ctx.bin_offsets[current_bin + 1], zero_disp, false,
                     ctx);

    // 13 forward half-shell neighbor bins
    for (const int delta : ctx.grid_config->forward_bin_deltas) {
      const int neighbor_bin = current_bin + delta;
      evaluateBinRange(atom, ctx.bin_offsets[neighbor_bin], ctx.bin_offsets[neighbor_bin + 1],
                       zero_disp, false, ctx);
    }
  }

  void evaluateBoundarySlice(const AtomEvalState &atom, int current_bin, int c_x, int delta_x,
                             int c_y, int delta_y, int c_z, const EvalContext &ctx) {
    const auto &grid = *ctx.grid_config;
    const auto &lattice = *ctx.lattice;
    const correlation::math::Vector3<real_t> zero_disp{0.0, 0.0, 0.0};

    int shift_x = 0;
    int wrap_x = 0;
    computePeriodicShiftAndBin(c_x, delta_x, grid.k_x, shift_x, wrap_x);

    int shift_y = 0;
    int wrap_y = 0;
    computePeriodicShiftAndBin(c_y, delta_y, grid.k_y, shift_y, wrap_y);

    for (int dz = -grid.max_dz; dz <= grid.max_dz; ++dz) {
      int shift_z = 0;
      int wrap_z = 0;
      computePeriodicShiftAndBin(c_z, dz, grid.k_z, shift_z, wrap_z);

      const int n_bin_idx = wrap_x * (grid.k_y * grid.k_z) + wrap_y * grid.k_z + wrap_z;
      const size_t bin_start = ctx.bin_offsets[n_bin_idx];
      const size_t bin_end = ctx.bin_offsets[n_bin_idx + 1];

      if (shift_x == 0 && shift_y == 0 && shift_z == 0) {
        if (n_bin_idx < current_bin) {
          continue;
        }
        const size_t start = (n_bin_idx == current_bin) ? (atom.atom_slot + 1U) : bin_start;
        evaluateBinRange(atom, start, bin_end, zero_disp, false, ctx);
      } else {
        if (!isPositiveShift(shift_x, shift_y, shift_z)) {
          continue;
        }
        const real_t disp_x = std::fma(static_cast<real_t>(shift_z), lattice[2].x(),
                                       std::fma(static_cast<real_t>(shift_y), lattice[1].x(),
                                                static_cast<real_t>(shift_x) * lattice[0].x()));
        const real_t disp_y = std::fma(static_cast<real_t>(shift_z), lattice[2].y(),
                                       std::fma(static_cast<real_t>(shift_y), lattice[1].y(),
                                                static_cast<real_t>(shift_x) * lattice[0].y()));
        const real_t disp_z = std::fma(static_cast<real_t>(shift_z), lattice[2].z(),
                                       std::fma(static_cast<real_t>(shift_y), lattice[1].z(),
                                                static_cast<real_t>(shift_x) * lattice[0].z()));
        const correlation::math::Vector3<real_t> disp{disp_x, disp_y, disp_z};
        const bool skip_self = ctx.ignore_periodic_self_interactions && (n_bin_idx == current_bin);
        evaluateBinRange(atom, bin_start, bin_end, disp, skip_self, ctx);
      }
    }
  }

  void evaluateAtom(const AtomEvalState &atom, int current_bin, const EvalContext &ctx) {
    const auto &grid = *ctx.grid_config;
    if (grid.is_small_cell) {
      evaluateSmallCell(atom, ctx);
      return;
    }

    const int c_x = current_bin / (grid.k_y * grid.k_z);
    const int c_y = (current_bin / grid.k_z) % grid.k_y;
    const int c_z = current_bin % grid.k_z;

    const bool is_interior = (grid.max_dx == 1 && grid.max_dy == 1 && grid.max_dz == 1) &&
                             (c_x > 0 && c_x < grid.k_x - 1) && (c_y > 0 && c_y < grid.k_y - 1) &&
                             (c_z > 0 && c_z < grid.k_z - 1);

    if (is_interior) {
      evaluatePartitionedInterior(atom, current_bin, ctx);
      return;
    }

    for (int dx = -grid.max_dx; dx <= grid.max_dx; ++dx) {
      for (int dy = -grid.max_dy; dy <= grid.max_dy; ++dy) {
        evaluateBoundarySlice(atom, current_bin, c_x, dx, c_y, dy, c_z, ctx);
      }
    }
  }
};

using DistanceEts = tbb::enumerable_thread_specific<ThreadLocalDistances>;

/**
 * @brief Thread-safe reusable pool of DistanceEts instances to eliminate per-frame heap churn.
 */
class ScopedDistanceEts {
public:
  ScopedDistanceEts() {
    std::scoped_lock const lock(poolMutex());
    auto &pool = poolStorage();
    if (!pool.empty()) {
      ets_ = std::move(pool.back());
      pool.pop_back();
    } else {
      ets_ = std::make_unique<DistanceEts>([] { return ThreadLocalDistances(); });
    }
  }

  ~ScopedDistanceEts() {
    if (ets_) {
      std::scoped_lock const lock(poolMutex());
      auto &pool = poolStorage();
      if (pool.size() < 16U) {
        pool.push_back(std::move(ets_));
      }
    }
  }

  ScopedDistanceEts(const ScopedDistanceEts &) = delete;
  ScopedDistanceEts &operator=(const ScopedDistanceEts &) = delete;
  ScopedDistanceEts(ScopedDistanceEts &&) = delete;
  ScopedDistanceEts &operator=(ScopedDistanceEts &&) = delete;

  [[nodiscard]] DistanceEts &get() noexcept { return *ets_; }

private:
  static std::mutex &poolMutex() noexcept {
    static std::mutex mutex;
    return mutex;
  }

  static std::vector<std::unique_ptr<DistanceEts>> &poolStorage() noexcept {
    static std::vector<std::unique_ptr<DistanceEts>> storage;
    return storage;
  }

  std::unique_ptr<DistanceEts> ets_;
};

[[nodiscard]] std::vector<FlatBondCutoff>
buildFlatBondCutoffs(const correlation::analysis::BondCutoffMatrix &bond_cutoffs,
                     size_t num_elements) {
  std::vector<FlatBondCutoff> flat_cutoffs(num_elements * num_elements, FlatBondCutoff{});
  for (size_t i = 0; i < num_elements && i < bond_cutoffs.size(); ++i) {
    for (size_t j = 0; j < num_elements && j < bond_cutoffs[i].size(); ++j) {
      const auto &range = bond_cutoffs(i, j);
      flat_cutoffs[i * num_elements + j] = FlatBondCutoff{
          .min_sq = range.min_sq,
          .max_sq = range.max_sq,
      };
    }
  }
  return flat_cutoffs;
}

void validateInputs(real_t cutoff_sq, const correlation::analysis::BondCutoffMatrix &bond_cutoffs) {
  if (cutoff_sq <= 0.0) {
    throw std::invalid_argument("Cutoff squared must be strictly positive.");
  }

  for (const auto &row : bond_cutoffs) {
    for (const auto &range : row) {
      if (range.min_sq < 0.0 || range.max_sq < 0.0) {
        throw std::invalid_argument("Bond cutoff bounds cannot be negative.");
      }
      if (range.min_sq > range.max_sq) {
        throw std::invalid_argument(
            "Minimum bond cutoff cannot be greater than maximum bond cutoff.");
      }
      constexpr auto K_EPSILON = static_cast<real_t>(1e-4);
      if (range.max_sq > cutoff_sq + K_EPSILON) {
        throw std::invalid_argument(
            "Maximum bond cutoff squared cannot exceed search cutoff squared.");
      }
    }
  }
}

#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
bool tryComputeGpu(const correlation::core::Cell &cell, real_t cutoff_sq,
                   const correlation::analysis::BondCutoffMatrix &bond_cutoffs,
                   bool ignore_periodic_self_interactions, RawHistogramTensor *out_histograms,
                   DistanceCalculationConfig hist_config,
                   correlation::core::NeighborGraph &out_graph,
                   const SearchGridConfig &grid_config) {
  if (grid_config.is_small_cell) {
    return false;
  }
  for (const auto &row : bond_cutoffs) {
    for (const auto &b : row) {
      if (b.min_sq > 0.0) {
        return false;
      }
    }
  }
  if (const auto &backend = gpu::GPUBackendFactory::get(gpu::GPUBackendKind::CudaHip);
      backend.isAvailable()) {
    backend.computeDistances(cell, cutoff_sq, bond_cutoffs, ignore_periodic_self_interactions,
                             out_graph, out_histograms, hist_config);
    return true;
  }
  return false;
}
#endif

void mergeHistograms(const DistanceEts &ets, uint64_t current_epoch, size_t num_elements,
                     size_t num_bins, RawHistogramTensor &out_histograms) {
  std::vector<uint64_t> totals(num_elements * num_elements * num_bins, 0U);
  for (const auto &local_results : ets) {
    if (local_results.last_epoch != current_epoch || local_results.flat_histograms.empty()) {
      continue;
    }
    for (size_t idx = 0; idx < totals.size(); ++idx) {
      totals[idx] += local_results.flat_histograms[idx];
    }
  }
  for (size_t i = 0; i < num_elements; ++i) {
    for (size_t j_idx = 0; j_idx < num_elements; ++j_idx) {
      const size_t base_offset = (i * num_elements + j_idx) * num_bins;
      for (size_t bin_idx = 0; bin_idx < num_bins; ++bin_idx) {
        out_histograms[i][j_idx][bin_idx] = static_cast<real_t>(totals[base_offset + bin_idx]);
      }
    }
  }
}

void countRowBonds(const DistanceEts &ets, uint64_t current_epoch, size_t atom_count,
                   std::span<size_t> row_counts, size_t &total_bonds) {
  for (const auto &local_results : ets) {
    if (local_results.last_epoch != current_epoch) {
      continue;
    }
    total_bonds += local_results.bonds.size();
    for (const auto &bond : local_results.bonds) {
      if (bond.from < atom_count) {
        row_counts[bond.from]++;
      }
    }
  }
}

void populateCSRBonds(const DistanceEts &ets, uint64_t current_epoch, size_t atom_count,
                      std::span<size_t> write_pos,
                      std::span<correlation::core::Neighbor> neighbors) {
  for (const auto &local_results : ets) {
    if (local_results.last_epoch != current_epoch) {
      continue;
    }
    for (const auto &bond : local_results.bonds) {
      if (bond.from < atom_count) {
        const size_t slot = write_pos[bond.from]++;
        neighbors[slot] = correlation::core::Neighbor{
            .index = static_cast<correlation::core::AtomID>(bond.to),
            .distance = bond.distance,
            .r_ij = bond.r_ij,
        };
      }
    }
  }
}

void sortCSRRows(size_t atom_count, std::span<const size_t> offsets,
                 std::span<correlation::core::Neighbor> neighbors,
                 std::span<correlation::core::AtomID> targets) {
  tbb::parallel_for(tbb::blocked_range<size_t>(0, atom_count),
                    [&](const tbb::blocked_range<size_t> &range) {
                      for (size_t node_idx = range.begin(); node_idx != range.end(); ++node_idx) {
                        const size_t start = offsets[node_idx];
                        const size_t end = offsets[node_idx + 1];
                        std::sort(neighbors.begin() + static_cast<std::ptrdiff_t>(start),
                                  neighbors.begin() + static_cast<std::ptrdiff_t>(end),
                                  [](const correlation::core::Neighbor &nbr_a,
                                     const correlation::core::Neighbor &nbr_b) {
                                    if (nbr_a.index != nbr_b.index) {
                                      return nbr_a.index < nbr_b.index;
                                    }
                                    if (nbr_a.distance != nbr_b.distance) {
                                      return nbr_a.distance < nbr_b.distance;
                                    }
                                    if (nbr_a.r_ij.x() != nbr_b.r_ij.x()) {
                                      return nbr_a.r_ij.x() < nbr_b.r_ij.x();
                                    }
                                    if (nbr_a.r_ij.y() != nbr_b.r_ij.y()) {
                                      return nbr_a.r_ij.y() < nbr_b.r_ij.y();
                                    }
                                    return nbr_a.r_ij.z() < nbr_b.r_ij.z();
                                  });
                        for (size_t k = start; k < end; ++k) {
                          targets[k] = neighbors[k].index;
                        }
                      }
                    });
}

void buildDeterministicCSR(const DistanceEts &ets, uint64_t current_epoch, size_t atom_count,
                           correlation::core::NeighborGraph &out_graph) {
  std::vector<size_t> row_counts(atom_count, 0);
  size_t total_bonds = 0;
  countRowBonds(ets, current_epoch, atom_count, row_counts, total_bonds);

  std::vector<size_t> offsets(atom_count + 1, 0);
  for (size_t i = 0; i < atom_count; ++i) {
    offsets[i + 1] = offsets[i] + row_counts[i];
  }

  std::vector<correlation::core::Neighbor> neighbors(total_bonds);
  std::vector<correlation::core::AtomID> targets(total_bonds);
  std::vector<size_t> write_pos = offsets;
  populateCSRBonds(ets, current_epoch, atom_count, write_pos, neighbors);
  sortCSRRows(atom_count, offsets, neighbors, targets);

  out_graph.assignCSR(atom_count, std::move(offsets), std::move(neighbors), std::move(targets));
}

void mergeThreadResults(const DistanceEts &ets, uint64_t current_epoch, size_t num_elements,
                        RawHistogramTensor *out_histograms, size_t num_bins,
                        correlation::core::NeighborGraph &out_graph, size_t atom_count) {
  if (out_histograms != nullptr && num_bins > 0U) {
    mergeHistograms(ets, current_epoch, num_elements, num_bins, *out_histograms);
  }
  buildDeterministicCSR(ets, current_epoch, atom_count, out_graph);
}

} // namespace

void DistanceCalculator::compute(const correlation::core::Cell &cell, real_t cutoff_sq,
                                 const correlation::analysis::BondCutoffMatrix &bond_cutoffs,
                                 bool ignore_periodic_self_interactions,
                                 correlation::core::NeighborGraph &out_graph,
                                 RawHistogramTensor *out_histograms,
                                 DistanceCalculationConfig hist_config) {
  validateInputs(cutoff_sq, bond_cutoffs);

  const auto &atoms = cell.atoms();
  const size_t atom_count = atoms.size();
  const size_t num_elements = cell.elements().size();
  const auto &lattice = cell.latticeVectors();

  if (out_graph.nodeCount() != atom_count) {
    out_graph = correlation::core::NeighborGraph(atom_count);
  }

  const bool has_histograms =
      (out_histograms != nullptr && hist_config.num_bins > 0U && hist_config.r_bin_width > 0.0);
  if (has_histograms) {
    out_histograms->assign(num_elements,
                           std::vector<std::vector<real_t>>(
                               num_elements, std::vector<real_t>(hist_config.num_bins, 0.0)));
  }

  const SearchGridConfig grid_config = buildSearchGridConfig(cell, cutoff_sq);

#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
  if (tryComputeGpu(cell, cutoff_sq, bond_cutoffs, ignore_periodic_self_interactions,
                    out_histograms, hist_config, out_graph, grid_config)) {
    return;
  }
#endif
  const BinSortedPositions bin_sorted = buildBinSortedPositions(cell, grid_config);
  const auto flat_cutoffs = buildFlatBondCutoffs(bond_cutoffs, num_elements);

  const EvalContext ctx{
      .sorted_coords =
          SoACoordinates{
              .x = bin_sorted.x_sorted.data(),
              .y = bin_sorted.y_sorted.data(),
              .z = bin_sorted.z_sorted.data(),
          },
      .orig_indices = bin_sorted.orig_indices.data(),
      .sorted_element_ids = bin_sorted.sorted_element_ids.data(),
      .bin_offsets = bin_sorted.bin_offsets.data(),
      .flat_cutoffs = flat_cutoffs,
      .lattice = &lattice,
      .grid_config = &grid_config,
      .ignore_periodic_self_interactions = ignore_periodic_self_interactions,
  };

  static std::atomic<uint64_t> global_epoch{0};
  const uint64_t epoch = global_epoch.fetch_add(1U, std::memory_order_relaxed) + 1U;
  ScopedDistanceEts scoped_ets;
  DistanceEts &ets = scoped_ets.get();

  const ThreadLocalConfig tl_config{
      .num_elements = num_elements,
      .cutoff_sq = cutoff_sq,
      .r_max_sq = hist_config.r_max * hist_config.r_max,
      .inv_r_bin_width = has_histograms ? (static_cast<real_t>(1.0) / hist_config.r_bin_width)
                                        : static_cast<real_t>(0.0),
      .num_bins = hist_config.num_bins,
      .has_histograms = has_histograms,
  };

  tbb::parallel_for(tbb::blocked_range<size_t>(0, atom_count),
                    [&](const tbb::blocked_range<size_t> &range) {
                      ThreadLocalDistances &local_results = ets.local();
                      if (local_results.last_epoch != epoch) {
                        local_results.reset(tl_config);
                        local_results.last_epoch = epoch;
                      }

                      for (size_t slot = range.begin(); slot != range.end(); ++slot) {
                        const AtomEvalState atom{
                            .atom_slot = slot,
                            .orig_idx = bin_sorted.orig_indices[slot],
                            .type_a = static_cast<int>(bin_sorted.sorted_element_ids[slot]),
                            .pos =
                                correlation::math::Vector3<real_t>{
                                    bin_sorted.x_sorted[slot],
                                    bin_sorted.y_sorted[slot],
                                    bin_sorted.z_sorted[slot],
                                },
                        };
                        local_results.evaluateAtom(atom, bin_sorted.sorted_atom_bin[slot], ctx);
                      }
                    });

  mergeThreadResults(ets, epoch, num_elements, out_histograms, hist_config.num_bins, out_graph,
                     atom_count);
}

} // namespace correlation::calculators
