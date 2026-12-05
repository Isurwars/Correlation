/**
 * @file AngleCalculator.cpp
 * @brief Implementation of zero-allocation inline 3-body plane angle histogramming.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/AngleCalculator.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "math/Constants.hpp"
#include "math/Precision.hpp"
#include "math/SIMDUtils.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <stdexcept>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <utility>
#include <vector>

namespace correlation::calculators {

void AngleCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions & /*dists*/,
    const correlation::analysis::AnalysisSettings & /*settings*/) const {}

namespace {

struct alignas(64) AngleThreadState {
  std::vector<real_t> ux;
  std::vector<real_t> uy;
  std::vector<real_t> uz;
  std::vector<int> types;
  std::vector<real_t> dots;
  std::vector<uint64_t> flat_counts;

  void ensureScratch(size_t neighbor_count) {
    if (ux.size() < neighbor_count) {
      ux.resize(neighbor_count);
      uy.resize(neighbor_count);
      uz.resize(neighbor_count);
      types.resize(neighbor_count);
      dots.resize(neighbor_count);
    }
  }
};

struct CosBinTable {
  std::vector<real_t> cos_edges; ///< Descending cos(edge_deg) for edges [0..num_bins].
  real_t cos_max_valid{static_cast<real_t>(1.0)};
  real_t cos_min_valid{static_cast<real_t>(-1.0)};
  size_t num_bins{0};
};

[[nodiscard]] CosBinTable buildCosBinTable(const AngleHistogramConfig &config) {
  const real_t span = config.max_angle_deg - config.min_angle_deg;
  const size_t num_bins =
      std::max<size_t>(1U, static_cast<size_t>(std::ceil(span / config.bin_width_deg)));

  CosBinTable table;
  table.num_bins = num_bins;
  table.cos_edges.resize(num_bins + 1U);
  for (size_t bin = 0; bin <= num_bins; ++bin) {
    const double edge_deg =
        std::min(static_cast<double>(config.max_angle_deg),
                 static_cast<double>(config.min_angle_deg) +
                     static_cast<double>(bin) * static_cast<double>(config.bin_width_deg));
    table.cos_edges[bin] = static_cast<real_t>(std::cos(edge_deg * correlation::math::DEG_TO_RAD));
  }

  constexpr double K_TOL_DEG = 1e-5;
  const double min_clamped = std::max(0.0, static_cast<double>(config.min_angle_deg) - K_TOL_DEG);
  const double max_clamped = std::min(180.0, static_cast<double>(config.max_angle_deg) + K_TOL_DEG);
  table.cos_max_valid = static_cast<real_t>(std::cos(min_clamped * correlation::math::DEG_TO_RAD));
  table.cos_min_valid = static_cast<real_t>(std::cos(max_clamped * correlation::math::DEG_TO_RAD));
  return table;
}

[[nodiscard]] inline size_t findCosBin(real_t cos_theta, const CosBinTable &table) noexcept {
  const auto iter = std::ranges::upper_bound(table.cos_edges, cos_theta, std::greater<real_t>{});
  const auto idx = static_cast<size_t>(std::distance(table.cos_edges.begin(), iter));
  const size_t bin = (idx > 0U) ? (idx - 1U) : 0U;
  return std::min(bin, table.num_bins - 1U);
}

struct TriadAccumParams {
  int type_central{0};
  size_t valid_count{0};
  size_t num_elements{0};
};

void accumulateTriads(const TriadAccumParams &params, const CosBinTable &cos_table,
                      AngleThreadState &state) noexcept {
  const size_t num_bins = cos_table.num_bins;
  const size_t num_elements = params.num_elements;
  const auto c_u = static_cast<size_t>(params.type_central);
  const size_t stride_outer1 = num_elements * num_elements * num_bins;
  const size_t center_offset = c_u * num_elements * num_bins;

  for (size_t j_idx = 0; j_idx + 1U < params.valid_count; ++j_idx) {
    const size_t k_count = params.valid_count - j_idx - 1U;
    correlation::math::dotBlock(state.ux[j_idx], state.uy[j_idx], state.uz[j_idx],
                                state.ux.data() + j_idx + 1U, state.uy.data() + j_idx + 1U,
                                state.uz.data() + j_idx + 1U, state.dots.data(), k_count);

    const auto type1 = static_cast<size_t>(state.types[j_idx]);
    const size_t base_1c = type1 * stride_outer1 + center_offset;

    for (size_t m_idx = 0; m_idx < k_count; ++m_idx) {
      const real_t raw_cos = state.dots[m_idx];
      if (!std::isfinite(raw_cos)) {
        continue;
      }
      const real_t cos_theta =
          std::clamp(raw_cos, static_cast<real_t>(-1.0), static_cast<real_t>(1.0));
      if (cos_theta > cos_table.cos_max_valid || cos_theta < cos_table.cos_min_valid) {
        continue;
      }

      const size_t bin = findCosBin(cos_theta, cos_table);
      const auto type2 = static_cast<size_t>(state.types[j_idx + 1U + m_idx]);
      ++state.flat_counts[base_1c + type2 * num_bins + bin];
      if (type1 != type2) {
        ++state.flat_counts[type2 * stride_outer1 + center_offset + type1 * num_bins + bin];
      }
    }
  }
}

void processCentralAtom(size_t atom_idx, const correlation::core::Cell &cell,
                        const correlation::core::NeighborGraph &graph, size_t num_elements,
                        const CosBinTable &cos_table, AngleThreadState &state) {
  const auto &atoms = cell.atoms();
  const auto neighbors = graph.getNeighbors(atom_idx);
  const size_t neighbor_count = neighbors.size();
  if (neighbor_count < 2U) {
    return;
  }

  const int type_central = atoms[atom_idx].elementId();
  if (type_central < 0 || std::cmp_greater_equal(type_central, num_elements)) {
    return;
  }

  state.ensureScratch(neighbor_count);
  size_t valid_count = 0;
  for (size_t nb_idx = 0; nb_idx < neighbor_count; ++nb_idx) {
    const real_t dist = neighbors[nb_idx].distance;
    if (!(dist >= static_cast<real_t>(1e-6))) {
      continue;
    }
    const int nb_type = atoms[neighbors[nb_idx].index].elementId();
    if (nb_type < 0 || std::cmp_greater_equal(nb_type, num_elements)) {
      continue;
    }
    const real_t inv_dist = static_cast<real_t>(1.0) / dist;
    const auto &r_ij = neighbors[nb_idx].r_ij;
    state.ux[valid_count] = r_ij.x() * inv_dist;
    state.uy[valid_count] = r_ij.y() * inv_dist;
    state.uz[valid_count] = r_ij.z() * inv_dist;
    state.types[valid_count] = nb_type;
    ++valid_count;
  }

  if (valid_count >= 2U) {
    accumulateTriads(
        TriadAccumParams{
            .type_central = type_central,
            .valid_count = valid_count,
            .num_elements = num_elements,
        },
        cos_table, state);
  }
}

} // namespace

FlatAngleHistogram AngleCalculator::computeHistogram(const correlation::core::Cell &cell,
                                                     const correlation::core::NeighborGraph &graph,
                                                     const AngleHistogramConfig &config) {
  if (config.bin_width_deg <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("Angle bin_width_deg must be strictly positive.");
  }
  if (config.max_angle_deg <= config.min_angle_deg) {
    throw std::invalid_argument("max_angle_deg must be greater than min_angle_deg.");
  }

  const size_t atom_count = cell.atomCount();
  const size_t num_elements = cell.elements().size();
  const CosBinTable cos_table = buildCosBinTable(config);

  FlatAngleHistogram result{
      .num_elements = num_elements,
      .num_bins = cos_table.num_bins,
      .counts = {},
  };
  if (num_elements == 0U || atom_count == 0U) {
    result.counts.assign(num_elements * num_elements * num_elements * cos_table.num_bins, 0U);
    return result;
  }

  const size_t total_bins = num_elements * num_elements * num_elements * cos_table.num_bins;
  tbb::enumerable_thread_specific<AngleThreadState> ets([total_bins] {
    AngleThreadState state;
    state.flat_counts.assign(total_bins, 0U);
    return state;
  });

  tbb::parallel_for(tbb::blocked_range<size_t>(0, atom_count),
                    [&](const tbb::blocked_range<size_t> &range) {
                      auto &state = ets.local();
                      for (size_t atom_idx = range.begin(); atom_idx != range.end(); ++atom_idx) {
                        processCentralAtom(atom_idx, cell, graph, num_elements, cos_table, state);
                      }
                    });

  result.counts.assign(total_bins, 0U);
  for (const auto &state : ets) {
    for (size_t idx = 0; idx < total_bins; ++idx) {
      result.counts[idx] += state.flat_counts[idx];
    }
  }
  return result;
}

} // namespace correlation::calculators
