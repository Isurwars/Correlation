/**
 * @file DxaSkeletonExtractor.cpp
 * @brief Defect core clustering, skeletonization, chain decomposition, and periodic polyline
 * smoothing for DXA.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/detail/DxaInternal.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <queue>
#include <utility>
#include <vector>

namespace correlation::calculators::dxa_detail {

namespace {

void removeTriangleLongEdges(const core::Cell &cell, SkeletonGraph &skel) {
  const std::size_t n_nodes = skel.nodes.size();
  const auto has_edge = [&](std::size_t first, std::size_t second) {
    return std::ranges::find(skel.adj[first], second) != skel.adj[first].end();
  };
  const auto erase_edge = [&](std::size_t first, std::size_t second) {
    std::erase(skel.adj[first], second);
    std::erase(skel.adj[second], first);
  };
  const auto dist_sq = [&](std::size_t first, std::size_t second) {
    const auto delta = cell.minimumImage(skel.nodes[second] - skel.nodes[first]);
    return static_cast<double>(math::dot(delta, delta));
  };

  for (std::size_t node_a = 0U; node_a < n_nodes; ++node_a) {
    const auto nbs = skel.adj[node_a];
    for (std::size_t i_idx = 0U; i_idx < nbs.size(); ++i_idx) {
      for (std::size_t j_idx = i_idx + 1U; j_idx < nbs.size(); ++j_idx) {
        const std::size_t node_b = nbs[i_idx];
        const std::size_t node_c = nbs[j_idx];
        if (!has_edge(node_a, node_b) || !has_edge(node_a, node_c) || !has_edge(node_b, node_c)) {
          continue;
        }
        const double d_ab = dist_sq(node_a, node_b);
        const double d_ac = dist_sq(node_a, node_c);
        const double d_bc = dist_sq(node_b, node_c);
        if (d_bc >= d_ab && d_bc >= d_ac) {
          erase_edge(node_b, node_c);
        } else if (d_ab >= d_ac) {
          erase_edge(node_a, node_b);
        } else {
          erase_edge(node_a, node_c);
        }
      }
    }
  }
}

void markSkeletonEdge(const SkeletonGraph &skel, std::vector<std::vector<std::uint8_t>> &used_edge,
                      std::size_t first, std::size_t second) {
  for (std::size_t idx = 0U; idx < skel.adj[first].size(); ++idx) {
    if (skel.adj[first][idx] == second) {
      used_edge[first][idx] = 1U;
    }
  }
  for (std::size_t idx = 0U; idx < skel.adj[second].size(); ++idx) {
    if (skel.adj[second][idx] == first) {
      used_edge[second][idx] = 1U;
    }
  }
}

[[nodiscard]] ExtractedChain traceSkeletonChain(const SkeletonGraph &skel,
                                                std::vector<std::vector<std::uint8_t>> &used_edge,
                                                std::size_t start_node, std::size_t next_node,
                                                bool allow_loop) {
  ExtractedChain chain;
  chain.node_ids.push_back(start_node);
  markSkeletonEdge(skel, used_edge, start_node, next_node);
  std::size_t prev = start_node;
  std::size_t cur = next_node;
  while (true) {
    chain.node_ids.push_back(cur);
    if (cur == start_node) {
      chain.is_closed = true;
      break;
    }
    if (skel.adj[cur].size() != 2U) {
      break;
    }
    const std::size_t next = (skel.adj[cur][0] == prev) ? skel.adj[cur][1] : skel.adj[cur][0];
    if (!allow_loop && next == start_node) {
      markSkeletonEdge(skel, used_edge, cur, next);
      chain.node_ids.push_back(next);
      chain.is_closed = true;
      break;
    }
    markSkeletonEdge(skel, used_edge, cur, next);
    prev = cur;
    cur = next;
  }
  return chain;
}

} // namespace

std::vector<std::vector<std::size_t>>
collectCoreComponents(const std::vector<std::uint8_t> &defect_mask,
                      const std::vector<std::vector<std::size_t>> &adj) {
  const std::size_t n_atoms = defect_mask.size();
  std::vector<std::uint8_t> comp_vis(n_atoms, 0U);
  std::vector<std::vector<std::size_t>> components;

  for (std::size_t seed = 0U; seed < n_atoms; ++seed) {
    if (defect_mask[seed] != 1U || comp_vis[seed] != 0U) {
      continue;
    }
    std::vector<std::size_t> comp_atoms;
    std::queue<std::size_t> bfs;
    comp_vis[seed] = 1U;
    bfs.push(seed);
    while (!bfs.empty()) {
      const std::size_t cur = bfs.front();
      bfs.pop();
      comp_atoms.push_back(cur);
      for (const std::size_t nb_idx : adj[cur]) {
        if (defect_mask[nb_idx] == 1U && comp_vis[nb_idx] == 0U) {
          comp_vis[nb_idx] = 1U;
          bfs.push(nb_idx);
        }
      }
    }
    if (comp_atoms.size() >= 4U) {
      components.push_back(std::move(comp_atoms));
    }
  }
  return components;
}

SkeletonGraph skeletonizeDefectComponent(const core::Cell &cell,
                                         const std::vector<std::size_t> &comp_atoms, double d_nn) {
  SkeletonGraph skel;
  const auto &atoms = cell.atoms();
  const std::size_t n_comp = comp_atoms.size();
  const double cluster_rad_sq = (1.35 * d_nn) * (1.35 * d_nn);
  const double edge_rad_sq = (2.35 * d_nn) * (2.35 * d_nn);

  std::vector<std::uint8_t> assigned(n_comp, 0U);
  for (std::size_t idx = 0U; idx < n_comp; ++idx) {
    if (assigned[idx] != 0U) {
      continue;
    }
    const auto seed_pos = atoms[comp_atoms[idx]].position();
    double sum_x = 0.0;
    double sum_y = 0.0;
    double sum_z = 0.0;
    std::size_t count = 0U;
    for (std::size_t jdx = idx; jdx < n_comp; ++jdx) {
      if (assigned[jdx] != 0U) {
        continue;
      }
      const auto diff = cell.minimumImage(atoms[comp_atoms[jdx]].position() - seed_pos);
      if (static_cast<double>(math::dot(diff, diff)) <= cluster_rad_sq) {
        assigned[jdx] = 1U;
        sum_x += static_cast<double>(diff.x());
        sum_y += static_cast<double>(diff.y());
        sum_z += static_cast<double>(diff.z());
        ++count;
      }
    }
    const double inv_cnt = 1.0 / static_cast<double>(count);
    const math::Vector3<real_t> centroid{
        seed_pos.x() + static_cast<real_t>(sum_x * inv_cnt),
        seed_pos.y() + static_cast<real_t>(sum_y * inv_cnt),
        seed_pos.z() + static_cast<real_t>(sum_z * inv_cnt),
    };
    skel.nodes.push_back(centroid);
  }

  const std::size_t n_nodes = skel.nodes.size();
  skel.adj.resize(n_nodes);
  for (std::size_t u_id = 0U; u_id < n_nodes; ++u_id) {
    for (std::size_t v_id = u_id + 1U; v_id < n_nodes; ++v_id) {
      const auto delta = cell.minimumImage(skel.nodes[v_id] - skel.nodes[u_id]);
      if (static_cast<double>(math::dot(delta, delta)) <= edge_rad_sq) {
        skel.adj[u_id].push_back(v_id);
        skel.adj[v_id].push_back(u_id);
      }
    }
  }
  removeTriangleLongEdges(cell, skel);
  return skel;
}

std::vector<ExtractedChain> decomposeSkeletonChains(const SkeletonGraph &skel) {
  const std::size_t n_nodes = skel.nodes.size();
  std::vector<ExtractedChain> chains;
  std::vector<std::vector<std::uint8_t>> used_edge(n_nodes);
  for (std::size_t node_id = 0U; node_id < n_nodes; ++node_id) {
    used_edge[node_id].assign(skel.adj[node_id].size(), 0U);
  }

  for (std::size_t node_id = 0U; node_id < n_nodes; ++node_id) {
    if (skel.adj[node_id].size() == 2U || skel.adj[node_id].empty()) {
      continue;
    }
    for (std::size_t idx = 0U; idx < skel.adj[node_id].size(); ++idx) {
      if (used_edge[node_id][idx] == 0U) {
        chains.push_back(
            traceSkeletonChain(skel, used_edge, node_id, skel.adj[node_id][idx], false));
      }
    }
  }

  for (std::size_t node_id = 0U; node_id < n_nodes; ++node_id) {
    if (skel.adj[node_id].size() != 2U) {
      continue;
    }
    for (std::size_t idx = 0U; idx < skel.adj[node_id].size(); ++idx) {
      if (used_edge[node_id][idx] == 0U) {
        chains.push_back(
            traceSkeletonChain(skel, used_edge, node_id, skel.adj[node_id][idx], true));
      }
    }
  }
  return chains;
}

void smoothPolylinePeriodic(const core::Cell &cell, std::vector<math::Vector3<real_t>> &pts,
                            bool is_closed, float factor, std::size_t iterations) {
  if (pts.size() < 3U || factor <= 1e-4F || iterations == 0U) {
    return;
  }
  const std::size_t count = is_closed ? (pts.size() - 1U) : pts.size();
  if (count < 3U) {
    return;
  }
  const double alpha = std::clamp(static_cast<double>(factor), 0.0, 0.5);
  std::vector<math::Vector3<real_t>> next_pts = pts;

  for (std::size_t iter = 0U; iter < iterations; ++iter) {
    for (std::size_t idx = 0U; idx < count; ++idx) {
      if (!is_closed && (idx == 0U || idx + 1U == count)) {
        continue;
      }
      const std::size_t prev_i = (idx + count - 1U) % count;
      const std::size_t next_i = (idx + 1U) % count;
      const auto d_prev = cell.minimumImage(pts[prev_i] - pts[idx]);
      const auto d_next = cell.minimumImage(pts[next_i] - pts[idx]);
      const auto avg = (d_prev + d_next) * static_cast<real_t>(0.5 * alpha);
      next_pts[idx] = pts[idx] + avg;
    }
    if (is_closed) {
      next_pts[count] = next_pts[0];
    }
    pts.swap(next_pts);
  }
}

} // namespace correlation::calculators::dxa_detail
