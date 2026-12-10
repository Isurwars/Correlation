/**
 * @file OrbGraphBuilder.cpp
 * @brief ORB-v3 periodic graph edge feature construction and parallel edge evaluation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "math/LinearAlgebra.hpp"
#include "mlip/PeriodicGraphBuilder.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>
#include <vector>

namespace correlation::mlip {

namespace {

constexpr real_t PI_VAL = std::numbers::pi_v<real_t>;

struct OrbUnitCutoffResult {
  real_t unit_x{0.0};
  real_t unit_y{0.0};
  real_t unit_z{0.0};
  real_t cutoff_val{0.0};
};

[[nodiscard]] inline OrbUnitCutoffResult
computeOrbUnitAndCutoff(const correlation::math::Vector3<real_t> &vec, real_t edge_dist,
                        real_t cutoff_radius) noexcept {
  OrbUnitCutoffResult res;
  if (edge_dist > static_cast<real_t>(1e-10)) {
    const real_t inv_dist = static_cast<real_t>(1.0) / edge_dist;
    res.unit_x = vec.x() * inv_dist;
    res.unit_y = vec.y() * inv_dist;
    res.unit_z = vec.z() * inv_dist;
  }
  res.cutoff_val = PeriodicGraphBuilder::computeOrbCutoffEnvelope(edge_dist, cutoff_radius);
  return res;
}

struct OrbEdgeContext {
  real_t cutoff_radius{6.0};
  real_t bessel_prefactor{0.0};
  size_t num_rbf{8};
  size_t num_sh{16};
  size_t effective_l_max{3};
  bool compute_orb_features{true};
  std::span<const real_t> bessel_weights;
};

struct OrbLocalBuffers {
  std::span<real_t> sh_buffer;
  std::span<real_t> rbf_buffer;
};

inline void evaluateOrbEdge(size_t idx_edge, const PeriodicGraphData &data_in,
                            const OrbEdgeContext &ctx, PeriodicGraphData &data_out,
                            const OrbLocalBuffers &buffers) noexcept {
  const real_t vec_x = data_in.edge_vectors_flat[idx_edge * 3 + 0];
  const real_t vec_y = data_in.edge_vectors_flat[idx_edge * 3 + 1];
  const real_t vec_z = data_in.edge_vectors_flat[idx_edge * 3 + 2];
  const real_t edge_dist = data_in.edge_distances[idx_edge];

  const auto geom = computeOrbUnitAndCutoff(correlation::math::Vector3<real_t>{vec_x, vec_y, vec_z},
                                            edge_dist, ctx.cutoff_radius);
  data_out.edge_unit_vectors_flat[idx_edge * 3 + 0] = geom.unit_x;
  data_out.edge_unit_vectors_flat[idx_edge * 3 + 1] = geom.unit_y;
  data_out.edge_unit_vectors_flat[idx_edge * 3 + 2] = geom.unit_z;
  data_out.edge_cutoff_envelope_flat[idx_edge] = geom.cutoff_val;

  for (size_t idx_rbf = 0; idx_rbf < ctx.num_rbf; ++idx_rbf) {
    const real_t weight_n = ctx.bessel_weights[idx_rbf];
    real_t rbf_val = 0.0;
    if (edge_dist < static_cast<real_t>(1e-8)) {
      rbf_val = ctx.bessel_prefactor * weight_n;
    } else {
      rbf_val = ctx.bessel_prefactor * std::sin(weight_n * edge_dist) / edge_dist;
    }
    buffers.rbf_buffer[idx_rbf] = rbf_val;
    data_out.edge_radial_basis_flat[idx_edge * ctx.num_rbf + idx_rbf] = rbf_val;
  }

  PeriodicGraphBuilder::computeOrbSphericalHarmonics(
      correlation::math::Vector3<real_t>{geom.unit_x, geom.unit_y, geom.unit_z},
      ctx.effective_l_max, buffers.sh_buffer);
  for (size_t idx_sh = 0; idx_sh < ctx.num_sh; ++idx_sh) {
    data_out.edge_spherical_harmonics_flat[idx_edge * ctx.num_sh + idx_sh] =
        buffers.sh_buffer[idx_sh];
  }

  if (ctx.compute_orb_features) {
    const size_t orb_feat_dim = ctx.num_rbf * ctx.num_sh;
    for (size_t idx_rbf = 0; idx_rbf < ctx.num_rbf; ++idx_rbf) {
      const real_t scaled_rbf = geom.cutoff_val * buffers.rbf_buffer[idx_rbf];
      for (size_t idx_sh = 0; idx_sh < ctx.num_sh; ++idx_sh) {
        data_out.edge_orb_features_flat[idx_edge * orb_feat_dim + idx_rbf * ctx.num_sh + idx_sh] =
            scaled_rbf * buffers.sh_buffer[idx_sh];
      }
    }
  }
}

/// @brief Flattens thread-local edge buffers into COO-format output
/// arrays.

} // namespace

PeriodicGraphData PeriodicGraphBuilder::buildOrbGraph(const correlation::core::Cell &cell,
                                                      const OrbDescriptorConfig &config) {
  const real_t cutoff = config.r_max;
  const bool include_self_loops = config.include_self_loops;
  const size_t effective_l_max = std::min(config.l_max, size_t{3});

  PeriodicGraphData data =
      buildGraph(cell, cutoff, include_self_loops, 0, config.max_num_neighbors);
  const size_t total_edges = data.edge_count;

  const size_t num_rbf = config.num_rbf;
  const size_t num_sh = (effective_l_max + 1) * (effective_l_max + 1);

  data.edge_unit_vectors_flat.resize(total_edges * 3);
  data.edge_radial_basis_flat.resize(total_edges * num_rbf);
  data.edge_spherical_harmonics_flat.resize(total_edges * num_sh);
  data.edge_cutoff_envelope_flat.resize(total_edges);

  const size_t orb_feat_dim = num_rbf * num_sh;
  if (config.compute_orb_features) {
    data.edge_orb_features_flat.resize(total_edges * orb_feat_dim);
  } else {
    data.edge_orb_features_flat.clear();
  }

  const real_t cutoff_radius = config.r_max;
  const real_t bessel_prefactor = (cutoff_radius > static_cast<real_t>(0.0))
                                      ? std::sqrt(static_cast<real_t>(2.0) / cutoff_radius)
                                      : static_cast<real_t>(0.0);

  std::vector<real_t> bessel_weights(num_rbf);
  for (size_t idx_weight = 0; idx_weight < num_rbf; ++idx_weight) {
    bessel_weights[idx_weight] = static_cast<real_t>(idx_weight + 1) * PI_VAL / cutoff_radius;
  }

  const OrbEdgeContext ctx{
      .cutoff_radius = cutoff_radius,
      .bessel_prefactor = bessel_prefactor,
      .num_rbf = num_rbf,
      .num_sh = num_sh,
      .effective_l_max = effective_l_max,
      .compute_orb_features = config.compute_orb_features,
      .bessel_weights = bessel_weights,
  };

  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, total_edges), [&](const tbb::blocked_range<size_t> &range) {
        std::vector<real_t> local_sh_buf(num_sh);
        std::vector<real_t> local_rbf_buf(num_rbf);
        const std::span<real_t> local_sh(local_sh_buf.data(), num_sh);
        const std::span<real_t> local_rbf(local_rbf_buf.data(), num_rbf);

        for (size_t idx_edge = range.begin(); idx_edge < range.end(); ++idx_edge) {
          evaluateOrbEdge(idx_edge, data, ctx, data,
                          OrbLocalBuffers{.sh_buffer = local_sh, .rbf_buffer = local_rbf});
        }
      });

  return data;
}

} // namespace correlation::mlip
