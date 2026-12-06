/**
 * @file DihedralCalculator.cpp
 * @brief Implementation of zero-allocation inline 4-body dihedral angle histogramming.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/DihedralCalculator.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "math/Constants.hpp"
#include "math/LinearAlgebra.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <utility>
#include <vector>

namespace correlation::calculators {

void DihedralCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions & /*dists*/,
    const correlation::analysis::AnalysisSettings & /*settings*/) const {}

namespace {

struct PrecomputedPlaneA {
  size_t atom_idx{0};
  size_t type_a{0};
  correlation::math::Vector3<real_t> n1_hat;
  correlation::math::Vector3<real_t> vec_m;
};

struct PrecomputedPlaneD {
  size_t atom_idx{0};
  size_t type_d{0};
  correlation::math::Vector3<real_t> n2_hat;
};

struct alignas(64) DihedralThreadState {
  std::vector<PrecomputedPlaneA> planes_a;
  std::vector<PrecomputedPlaneD> planes_d;
  std::vector<uint64_t> flat_counts;
};

struct DihedralBinParams {
  size_t num_elements{0};
  size_t num_bins{0};
  real_t min_deg{static_cast<real_t>(-180.0)};
  real_t max_deg{static_cast<real_t>(180.0)};
  real_t inv_bin_width{static_cast<real_t>(0.5)};
};

void precomputePlanesA(size_t idx_c, std::span<const correlation::core::Neighbor> neighbors_b,
                       const std::vector<correlation::core::Atom> &atoms, size_t num_elements,
                       const correlation::math::Vector3<real_t> &r_bc,
                       const correlation::math::Vector3<real_t> &b2_hat,
                       std::vector<PrecomputedPlaneA> &out_planes) {
  out_planes.clear();
  for (const auto &neighbor_a : neighbors_b) {
    const size_t idx_a = neighbor_a.index;
    if (idx_a == idx_c) {
      continue;
    }
    const int type_a = atoms[idx_a].elementId();
    if (type_a < 0 || std::cmp_greater_equal(type_a, num_elements)) {
      continue;
    }
    const correlation::math::Vector3<real_t> vec_ab = static_cast<real_t>(-1.0) * neighbor_a.r_ij;
    const correlation::math::Vector3<real_t> normal_n1 = correlation::math::cross(vec_ab, r_bc);
    const real_t n1_norm = correlation::math::norm(normal_n1);
    if (n1_norm < static_cast<real_t>(1e-8)) {
      continue;
    }
    const correlation::math::Vector3<real_t> n1_hat = normal_n1 / n1_norm;
    out_planes.push_back(PrecomputedPlaneA{
        .atom_idx = idx_a,
        .type_a = static_cast<size_t>(type_a),
        .n1_hat = n1_hat,
        .vec_m = correlation::math::cross(n1_hat, b2_hat),
    });
  }
}

void precomputePlanesD(size_t idx_b, std::span<const correlation::core::Neighbor> neighbors_c,
                       const std::vector<correlation::core::Atom> &atoms, size_t num_elements,
                       const correlation::math::Vector3<real_t> &r_bc,
                       std::vector<PrecomputedPlaneD> &out_planes) {
  out_planes.clear();
  for (const auto &neighbor_d : neighbors_c) {
    const size_t idx_d = neighbor_d.index;
    if (idx_d == idx_b) {
      continue;
    }
    const int type_d = atoms[idx_d].elementId();
    if (type_d < 0 || std::cmp_greater_equal(type_d, num_elements)) {
      continue;
    }
    const correlation::math::Vector3<real_t> normal_n2 =
        correlation::math::cross(r_bc, neighbor_d.r_ij);
    const real_t n2_norm = correlation::math::norm(normal_n2);
    if (n2_norm < static_cast<real_t>(1e-8)) {
      continue;
    }
    out_planes.push_back(PrecomputedPlaneD{
        .atom_idx = idx_d,
        .type_d = static_cast<size_t>(type_d),
        .n2_hat = normal_n2 / n2_norm,
    });
  }
}

[[nodiscard]] size_t computeDihedralBin(const PrecomputedPlaneA &plane_a,
                                        const PrecomputedPlaneD &plane_d,
                                        const DihedralBinParams &params,
                                        real_t rad_to_deg) noexcept {
  const real_t dot_x = correlation::math::dot(plane_a.n1_hat, plane_d.n2_hat);
  const real_t raw_dot_y = correlation::math::dot(plane_a.vec_m, plane_d.n2_hat);
  constexpr real_t K_ZERO_EPS = std::numeric_limits<real_t>::epsilon() * static_cast<real_t>(8.0);
  const real_t dot_y = (std::abs(raw_dot_y) <= K_ZERO_EPS) ? static_cast<real_t>(0.0) : raw_dot_y;
  const real_t angle_rad = std::atan2(dot_y, dot_x);
  if (!std::isfinite(angle_rad)) {
    return params.num_bins;
  }

  real_t angle_deg = std::remainder(angle_rad * rad_to_deg, static_cast<real_t>(360.0));
  constexpr real_t K_BRANCH_EPS =
      std::numeric_limits<real_t>::epsilon() * static_cast<real_t>(256.0);
  if (angle_deg <= static_cast<real_t>(-180.0) + K_BRANCH_EPS) {
    angle_deg = static_cast<real_t>(180.0);
  }
  if (angle_deg < params.min_deg || angle_deg > params.max_deg) {
    return params.num_bins;
  }

  const auto bin = static_cast<size_t>((angle_deg - params.min_deg) * params.inv_bin_width);
  return std::min(bin, params.num_bins - 1U);
}

void accumulateBondDihedrals(size_t type_b, size_t type_c, const DihedralBinParams &params,
                             DihedralThreadState &state) noexcept {
  const size_t num_e = params.num_elements;
  const size_t num_bins = params.num_bins;
  const size_t elem_sq = num_e * num_e;
  const size_t elem_cube = elem_sq * num_e;
  const auto rad_to_deg = static_cast<real_t>(correlation::math::RAD_TO_DEG);

  for (const auto &plane_a : state.planes_a) {
    const size_t base_abc =
        (plane_a.type_a * elem_cube + type_b * elem_sq + type_c * num_e) * num_bins;
    for (const auto &plane_d : state.planes_d) {
      if (plane_d.atom_idx == plane_a.atom_idx) {
        continue;
      }
      const size_t bin = computeDihedralBin(plane_a, plane_d, params, rad_to_deg);
      if (bin >= num_bins) {
        continue;
      }

      ++state.flat_counts[base_abc + plane_d.type_d * num_bins + bin];
      if (plane_a.type_a != plane_d.type_d || type_b != type_c) {
        const size_t rev_offset =
            (plane_d.type_d * elem_cube + type_c * elem_sq + type_b * num_e + plane_a.type_a) *
            num_bins;
        ++state.flat_counts[rev_offset + bin];
      }
    }
  }
}

void processCentralBond(size_t idx_b, const correlation::core::Neighbor &neighbor_c,
                        const correlation::core::NeighborGraph &graph,
                        const std::vector<correlation::core::Atom> &atoms,
                        const DihedralBinParams &params, DihedralThreadState &state) {
  const size_t idx_c = neighbor_c.index;
  if (idx_c <= idx_b) {
    return;
  }

  const real_t b2_norm = neighbor_c.distance;
  if (b2_norm < static_cast<real_t>(1e-8)) {
    return;
  }

  const int type_b = atoms[idx_b].elementId();
  const int type_c = atoms[idx_c].elementId();
  if (type_b < 0 || type_c < 0 || std::cmp_greater_equal(type_b, params.num_elements) ||
      std::cmp_greater_equal(type_c, params.num_elements)) {
    return;
  }

  const correlation::math::Vector3<real_t> &r_bc = neighbor_c.r_ij;
  const correlation::math::Vector3<real_t> b2_hat = r_bc / b2_norm;

  precomputePlanesA(idx_c, graph.getNeighbors(idx_b), atoms, params.num_elements, r_bc, b2_hat,
                    state.planes_a);
  if (state.planes_a.empty()) {
    return;
  }

  precomputePlanesD(idx_b, graph.getNeighbors(idx_c), atoms, params.num_elements, r_bc,
                    state.planes_d);
  if (state.planes_d.empty()) {
    return;
  }

  accumulateBondDihedrals(static_cast<size_t>(type_b), static_cast<size_t>(type_c), params, state);
}

} // namespace

FlatDihedralHistogram
DihedralCalculator::computeHistogram(const correlation::core::Cell &cell,
                                     const correlation::core::NeighborGraph &graph,
                                     const DihedralHistogramConfig &config) {
  if (config.bin_width_deg <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("Dihedral bin_width_deg must be strictly positive.");
  }
  if (config.max_angle_deg <= config.min_angle_deg) {
    throw std::invalid_argument("max_angle_deg must be greater than min_angle_deg.");
  }

  const auto &atoms = cell.atoms();
  const size_t atom_count = atoms.size();
  const size_t num_elements = cell.elements().size();
  const size_t num_bins = std::max<size_t>(
      1U, static_cast<size_t>(
              std::ceil((config.max_angle_deg - config.min_angle_deg) / config.bin_width_deg)));

  const size_t elem_sq = num_elements * num_elements;
  const size_t total_bins = elem_sq * elem_sq * num_bins;

  FlatDihedralHistogram result{
      .num_elements = num_elements,
      .num_bins = num_bins,
      .counts = {},
  };
  if (num_elements == 0U || atom_count == 0U) {
    result.counts.assign(total_bins, 0U);
    return result;
  }

  const DihedralBinParams params{
      .num_elements = num_elements,
      .num_bins = num_bins,
      .min_deg = config.min_angle_deg,
      .max_deg = config.max_angle_deg,
      .inv_bin_width = static_cast<real_t>(1.0) / config.bin_width_deg,
  };

  tbb::enumerable_thread_specific<DihedralThreadState> ets([total_bins] {
    DihedralThreadState state;
    state.flat_counts.assign(total_bins, 0U);
    state.planes_a.reserve(32);
    state.planes_d.reserve(32);
    return state;
  });

  tbb::parallel_for(tbb::blocked_range<size_t>(0, atom_count),
                    [&](const tbb::blocked_range<size_t> &range) {
                      auto &state = ets.local();
                      for (size_t idx_b = range.begin(); idx_b != range.end(); ++idx_b) {
                        for (const auto &neighbor_c : graph.getNeighbors(idx_b)) {
                          processCentralBond(idx_b, neighbor_c, graph, atoms, params, state);
                        }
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
