/**
 * @file DxaBurgersIntegrator.cpp
 * @brief Winding-number Burgers circuit integration, 3D tube emission, and junction assembly for
 * DXA.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/detail/DxaInternal.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <queue>
#include <unordered_map>
#include <utility>
#include <vector>

namespace correlation::calculators::dxa_detail {

namespace {

struct ShellAtom {
  std::size_t atom_idx{0U};
  double angle{0.0};
  double radius{0.0};
};

[[nodiscard]] double wrapPi(double angle) noexcept {
  constexpr double K_PI = std::numbers::pi;
  constexpr double K_TWO_PI = 2.0 * K_PI;
  while (angle > K_PI) {
    angle -= K_TWO_PI;
  }
  while (angle <= -K_PI) {
    angle += K_TWO_PI;
  }
  return angle;
}

struct WindingBfsState {
  std::vector<std::size_t> dist;
  std::vector<std::size_t> parent;
  std::vector<Vec3d> edge_vec;
  std::queue<std::size_t> queue;
};

[[nodiscard]] int computeBranchCrossingDelta(double cur_ang, double nb_ang) noexcept {
  if (cur_ang > 0.0 && nb_ang <= 0.0 && (nb_ang - cur_ang) < -std::numbers::pi) {
    return 1;
  }
  if (cur_ang <= 0.0 && nb_ang > 0.0 && (nb_ang - cur_ang) > std::numbers::pi) {
    return -1;
  }
  return 0;
}

[[nodiscard]] std::size_t
expandWindingBfsNode(const std::vector<ShellAtom> &shell,
                     const std::unordered_map<std::size_t, std::size_t> &atom_to_shell,
                     const std::vector<std::vector<GoodEdge>> &good_graph, std::size_t start_sh,
                     std::size_t cur_state, WindingBfsState &bfs_state) {
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  const std::size_t n_shell = shell.size();
  const std::size_t cur_hops = bfs_state.dist[cur_state];
  const std::size_t cur_cross = cur_state / n_shell;
  const std::size_t cur_sh = cur_state % n_shell;
  const double cur_ang = shell[cur_sh].angle;

  for (const auto &edge : good_graph[shell[cur_sh].atom_idx]) {
    const auto map_it = atom_to_shell.find(edge.target);
    if (map_it == atom_to_shell.end()) {
      continue;
    }
    const std::size_t nb_sh = map_it->second;
    const double nb_ang = shell[nb_sh].angle;
    if (wrapPi(nb_ang - cur_ang) < -0.45) {
      continue;
    }
    const int next_cross =
        static_cast<int>(cur_cross) + computeBranchCrossingDelta(cur_ang, nb_ang);
    if (next_cross < 0 || next_cross > 1) {
      continue;
    }
    const std::size_t nb_state = (static_cast<std::size_t>(next_cross) * n_shell) + nb_sh;
    if (nb_sh == start_sh && next_cross == 1 && cur_hops + 1U >= 3U) {
      bfs_state.parent[nb_state] = cur_state;
      bfs_state.edge_vec[nb_state] = edge.ideal_vec;
      return nb_state;
    }
    if (bfs_state.dist[nb_state] == K_NONE) {
      bfs_state.dist[nb_state] = cur_hops + 1U;
      bfs_state.parent[nb_state] = cur_state;
      bfs_state.edge_vec[nb_state] = edge.ideal_vec;
      bfs_state.queue.push(nb_state);
    }
  }
  return K_NONE;
}

[[nodiscard]] BurgersIntegrationResult
runWindingOneBfs(const std::vector<ShellAtom> &shell,
                 const std::unordered_map<std::size_t, std::size_t> &atom_to_shell,
                 const std::vector<std::vector<GoodEdge>> &good_graph,
                 const std::vector<Quat4d> &aligned_q, std::size_t start_sh, std::size_t max_hops) {
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  const std::size_t n_states = shell.size() * 2U;
  WindingBfsState bfs_state;
  bfs_state.dist.assign(n_states, K_NONE);
  bfs_state.parent.assign(n_states, K_NONE);
  bfs_state.edge_vec.assign(n_states, {0.0, 0.0, 0.0});
  bfs_state.dist[start_sh] = 0U;
  bfs_state.queue.push(start_sh);

  std::size_t goal_state = K_NONE;
  while (!bfs_state.queue.empty() && goal_state == K_NONE) {
    const std::size_t cur_state = bfs_state.queue.front();
    bfs_state.queue.pop();
    if (bfs_state.dist[cur_state] >= max_hops) {
      continue;
    }
    goal_state =
        expandWindingBfsNode(shell, atom_to_shell, good_graph, start_sh, cur_state, bfs_state);
  }

  if (goal_state == K_NONE) {
    return {};
  }

  Vec3d sum_ideal{0.0, 0.0, 0.0};
  std::size_t trace = goal_state;
  while (trace != start_sh && trace != K_NONE) {
    sum_ideal[0] += bfs_state.edge_vec[trace][0];
    sum_ideal[1] += bfs_state.edge_vec[trace][1];
    sum_ideal[2] += bfs_state.edge_vec[trace][2];
    trace = bfs_state.parent[trace];
  }
  return BurgersIntegrationResult{
      .valid = true,
      .burgers_crystal = {-sum_ideal[0], -sum_ideal[1], -sum_ideal[2]},
      .local_quat = aligned_q[shell[start_sh].atom_idx],
  };
}

[[nodiscard]] double chainEndpointSign(const ExtractedChain &chain, std::size_t node_id) noexcept {
  if (chain.node_ids.front() == node_id) {
    return 1.0;
  }
  if (chain.node_ids.back() == node_id) {
    return -1.0;
  }
  return 0.0;
}

} // namespace

BurgersIntegrationResult
integrateSegmentBurgers(const core::Cell &cell, const std::vector<std::uint8_t> &defect_mask,
                        const std::vector<std::vector<GoodEdge>> &good_graph,
                        const std::vector<Quat4d> &aligned_q, const math::Vector3<real_t> &center,
                        const Vec3d &tangent_in, double lat_a, std::size_t max_hops) {
  const Vec3d tangent = normalize3(tangent_in);
  const Vec3d ref_axis = (std::abs(tangent[0]) < 0.8) ? Vec3d{1.0, 0.0, 0.0} : Vec3d{0.0, 1.0, 0.0};
  const Vec3d u_axis = normalize3(cross3(tangent, ref_axis));
  const Vec3d v_axis = normalize3(cross3(tangent, u_axis));

  const double min_r = 0.40 * lat_a;
  const double max_r = 3.20 * lat_a;
  const double max_z = 1.45 * lat_a;
  const auto &atoms = cell.atoms();

  std::vector<ShellAtom> shell;
  std::unordered_map<std::size_t, std::size_t> atom_to_shell;
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    if (defect_mask[idx] != 0U) {
      continue;
    }
    const auto diff = cell.minimumImage(atoms[idx].position() - center);
    const Vec3d d_vec{static_cast<double>(diff.x()), static_cast<double>(diff.y()),
                      static_cast<double>(diff.z())};
    const double z_proj = dot3(d_vec, tangent);
    if (std::abs(z_proj) > max_z) {
      continue;
    }
    const double u_proj = dot3(d_vec, u_axis);
    const double v_proj = dot3(d_vec, v_axis);
    const double rad = std::hypot(u_proj, v_proj);
    if (rad < min_r || rad > max_r) {
      continue;
    }
    atom_to_shell.emplace(idx, shell.size());
    shell.push_back(ShellAtom{.atom_idx = idx, .angle = std::atan2(v_proj, u_proj), .radius = rad});
  }

  if (shell.size() < 4U) {
    return {};
  }

  std::vector<std::size_t> start_order(shell.size());
  for (std::size_t idx = 0U; idx < shell.size(); ++idx) {
    start_order[idx] = idx;
  }
  std::ranges::sort(start_order, [&shell](std::size_t lhs, std::size_t rhs) {
    return shell[lhs].radius < shell[rhs].radius;
  });

  const std::size_t max_trials = std::min<std::size_t>(start_order.size(), 10U);
  for (std::size_t trial = 0U; trial < max_trials; ++trial) {
    const auto res =
        runWindingOneBfs(shell, atom_to_shell, good_graph, aligned_q, start_order[trial], max_hops);
    if (res.valid) {
      return res;
    }
  }
  return {};
}

void emitSegmentTubes(const core::Cell &cell, const DislocationSegment &seg, float tube_radius,
                      std::vector<render3d::ArrowInstance> &tubes) {
  if (seg.points.size() < 2U) {
    return;
  }
  for (std::size_t idx = 0U; idx + 1U < seg.points.size(); ++idx) {
    const math::Vector3<real_t> p0{static_cast<real_t>(seg.points[idx][0]),
                                   static_cast<real_t>(seg.points[idx][1]),
                                   static_cast<real_t>(seg.points[idx][2])};
    const math::Vector3<real_t> p1{static_cast<real_t>(seg.points[idx + 1U][0]),
                                   static_cast<real_t>(seg.points[idx + 1U][1]),
                                   static_cast<real_t>(seg.points[idx + 1U][2])};
    const auto delta = cell.minimumImage(p1 - p0);
    const math::Vector3<float> raw_delta{seg.points[idx + 1U][0] - seg.points[idx][0],
                                         seg.points[idx + 1U][1] - seg.points[idx][1],
                                         seg.points[idx + 1U][2] - seg.points[idx][2]};
    if (math::norm(raw_delta) > static_cast<float>(math::norm(delta)) * 1.5F + 0.1F) {
      continue; // Skip periodic wrap-around jump
    }
    const auto to_byte = [](float val) {
      return static_cast<std::uint8_t>(std::clamp(std::lround(val * 255.0F), 0L, 255L));
    };
    tubes.push_back(render3d::ArrowInstance{
        .origin = {seg.points[idx][0], seg.points[idx][1], seg.points[idx][2]},
        .vector = {toFloat(delta.x()), toFloat(delta.y()), toFloat(delta.z())},
        .shaft_radius = tube_radius,
        .head_radius = 0.0F,
        .head_length_ratio = 0.0F,
        .color = {.r = to_byte(seg.color[0]),
                  .g = to_byte(seg.color[1]),
                  .b = to_byte(seg.color[2]),
                  .a = 255U},
    });
  }
}

void buildJunctions(const SkeletonGraph &skel, const std::vector<ExtractedChain> &chains,
                    const std::vector<std::size_t> &chain_to_seg,
                    const std::vector<DislocationSegment> &segments,
                    std::vector<DislocationJunction> &junctions) {
  constexpr std::size_t K_NONE = std::numeric_limits<std::size_t>::max();
  for (std::size_t node_id = 0U; node_id < skel.nodes.size(); ++node_id) {
    if (skel.adj[node_id].size() < 3U) {
      continue;
    }
    DislocationJunction junc;
    junc.position = {toFloat(skel.nodes[node_id].x()), toFloat(skel.nodes[node_id].y()),
                     toFloat(skel.nodes[node_id].z())};
    for (std::size_t c_idx = 0U; c_idx < chains.size(); ++c_idx) {
      const std::size_t seg_idx = chain_to_seg[c_idx];
      if (seg_idx == K_NONE || chains[c_idx].is_closed || chains[c_idx].node_ids.size() < 2U) {
        continue;
      }
      const double sign = chainEndpointSign(chains[c_idx], node_id);
      if (sign == 0.0) {
        continue;
      }
      junc.incident_segment_ids.push_back(segments[seg_idx].id);
      junc.net_burgers_crystal[0] += sign * segments[seg_idx].burgers_vector_crystal[0];
      junc.net_burgers_crystal[1] += sign * segments[seg_idx].burgers_vector_crystal[1];
      junc.net_burgers_crystal[2] += sign * segments[seg_idx].burgers_vector_crystal[2];
    }
    if (junc.incident_segment_ids.size() >= 2U) {
      junctions.push_back(std::move(junc));
    }
  }
}

} // namespace correlation::calculators::dxa_detail
