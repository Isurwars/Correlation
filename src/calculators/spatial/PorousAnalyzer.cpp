/**
 * @file PorousAnalyzer.cpp
 * @brief Implementation of LCD/PLD critical pore diameters, Gelb-Gubbins geometric PSD, periodic
 * homology channel dimensionality (0D-3D), and directional Dijkstra tortuosity.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/PorousAnalyzer.hpp"
#include "calculators/CalculatorFactory.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <queue>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace {

const bool POROUS_REGISTERED =
    CalculatorFactory::registerTypeSafe<PorousAnalyzer>("PorousAnalyzer");

struct PoreGrid {
  std::size_t nx{1U};
  std::size_t ny{1U};
  std::size_t nz{1U};
  double step_a{1.0};
  double step_b{1.0};
  double step_c{1.0};

  [[nodiscard]] std::size_t total() const noexcept { return nx * ny * nz; }
  [[nodiscard]] std::size_t index(std::size_t x_idx, std::size_t y_idx,
                                  std::size_t z_idx) const noexcept {
    return (((z_idx * ny) + y_idx) * nx) + x_idx;
  }
};

[[nodiscard]] std::size_t wrapCoord(int val, std::size_t dim) noexcept {
  const auto dim_i = static_cast<int>(dim);
  return static_cast<std::size_t>(((val % dim_i) + dim_i) % dim_i);
}

[[nodiscard]] PoreGrid buildPoreGrid(const core::Cell &cell,
                                     const PorousAnalysisParams &params) noexcept {
  const auto &lat = cell.latticeVectors();
  const auto len_a = static_cast<double>(math::norm(lat[0]));
  const auto len_b = static_cast<double>(math::norm(lat[1]));
  const auto len_c = static_cast<double>(math::norm(lat[2]));
  const double spacing = std::max(static_cast<double>(params.grid_spacing), 0.10);
  const std::size_t max_dim = std::clamp<std::size_t>(params.max_grid_dim, 8U, 160U);
  const auto dim_for = [spacing, max_dim](double length) noexcept -> std::size_t {
    return std::clamp<std::size_t>(static_cast<std::size_t>(std::ceil(length / spacing)), 8U,
                                   max_dim);
  };
  PoreGrid grid;
  grid.nx = dim_for(len_a);
  grid.ny = dim_for(len_b);
  grid.nz = dim_for(len_c);
  grid.step_a = len_a / static_cast<double>(grid.nx);
  grid.step_b = len_b / static_cast<double>(grid.ny);
  grid.step_c = len_c / static_cast<double>(grid.nz);
  return grid;
}

[[nodiscard]] math::Vector3<float> gridToWorld(const core::Cell &cell, const PoreGrid &grid,
                                               std::size_t x_idx, std::size_t y_idx,
                                               std::size_t z_idx) noexcept {
  const auto &lat = cell.latticeVectors();
  const auto frac_a =
      static_cast<real_t>((static_cast<double>(x_idx) + 0.5) / static_cast<double>(grid.nx));
  const auto frac_b =
      static_cast<real_t>((static_cast<double>(y_idx) + 0.5) / static_cast<double>(grid.ny));
  const auto frac_c =
      static_cast<real_t>((static_cast<double>(z_idx) + 0.5) / static_cast<double>(grid.nz));
  return math::Vector3<float>((lat[0] * frac_a) + (lat[1] * frac_b) + (lat[2] * frac_c));
}

/// Computes exact clearance distance c(x) = min_i (||x - r_i||_pbc - R_i) for every voxel.
void computeClearanceField(const core::Cell &cell, const PoreGrid &grid,
                           const std::vector<float> &radii, std::vector<float> &clearance) {
  const std::size_t total = grid.total();
  clearance.assign(total, 0.0F);
  const auto &atoms = cell.atoms();
  const std::size_t n_atoms = atoms.size();

  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, grid.nz),
                    [&](const tbb::blocked_range<std::size_t> &z_range) {
                      for (std::size_t z_idx = z_range.begin(); z_idx < z_range.end(); ++z_idx) {
                        for (std::size_t y_idx = 0U; y_idx < grid.ny; ++y_idx) {
                          for (std::size_t x_idx = 0U; x_idx < grid.nx; ++x_idx) {
                            const math::Vector3<float> world_pt =
                                gridToWorld(cell, grid, x_idx, y_idx, z_idx);
                            const math::Vector3<real_t> pos_r(world_pt.x(), world_pt.y(),
                                                              world_pt.z());
                            double min_clear = std::numeric_limits<double>::max();
                            for (std::size_t atom_idx = 0U; atom_idx < n_atoms; ++atom_idx) {
                              const math::Vector3<real_t> diff =
                                  cell.minimumImage(pos_r - atoms[atom_idx].position());
                              const double dist =
                                  std::sqrt(static_cast<double>(math::dot(diff, diff)));
                              const double clr = dist - static_cast<double>(radii[atom_idx]);
                              min_clear = std::min(clr, min_clear);
                            }
                            clearance[grid.index(x_idx, y_idx, z_idx)] =
                                static_cast<float>(min_clear);
                          }
                        }
                      }
                    });
}

[[nodiscard]] int computeWindingRank(const std::vector<std::array<int, 3>> &windings) noexcept {
  if (windings.empty()) {
    return 0;
  }
  std::array<std::array<double, 3>, 3> basis{};
  int rank = 0;
  for (const auto &vec_i : windings) {
    std::array<double, 3> vec{static_cast<double>(vec_i[0]), static_cast<double>(vec_i[1]),
                              static_cast<double>(vec_i[2])};
    for (int row = 0; row < rank; ++row) {
      const auto &b_vec = basis.at(static_cast<std::size_t>(row));
      const double proj = (vec[0] * b_vec[0]) + (vec[1] * b_vec[1]) + (vec[2] * b_vec[2]);
      vec[0] -= proj * b_vec[0];
      vec[1] -= proj * b_vec[1];
      vec[2] -= proj * b_vec[2];
    }
    const double len = std::sqrt((vec[0] * vec[0]) + (vec[1] * vec[1]) + (vec[2] * vec[2]));
    if (len > 1e-6) {
      basis.at(static_cast<std::size_t>(rank)) = {vec[0] / len, vec[1] / len, vec[2] / len};
      ++rank;
      if (rank == 3) {
        return 3;
      }
    }
  }
  return rank;
}

struct PercolationSummary {
  bool percolates{false};
  int max_dimensionality{0};
  std::array<bool, 3> axis_percolates{false, false, false};
  double max_included_free_diam{0.0};
};

void recordWindingVector(const PoreGrid &grid, const std::array<int, 3> &cand,
                         const std::array<int, 3> &existing,
                         std::vector<std::array<int, 3>> &windings, PercolationSummary &summary) {
  const std::array<int, 3> winding{
      (cand[0] - existing[0]) / static_cast<int>(grid.nx),
      (cand[1] - existing[1]) / static_cast<int>(grid.ny),
      (cand[2] - existing[2]) / static_cast<int>(grid.nz),
  };
  if (winding[0] == 0 && winding[1] == 0 && winding[2] == 0) {
    return;
  }
  windings.push_back(winding);
  for (std::size_t axis = 0U; axis < 3U; ++axis) {
    if (winding.at(axis) != 0) {
      summary.axis_percolates.at(axis) = true;
    }
  }
}

void explorePercolationComponent(const PoreGrid &grid, const std::vector<float> &clearance,
                                 float threshold_r, std::array<std::size_t, 3> start,
                                 std::int32_t cid, std::vector<std::int32_t> &comp_id,
                                 std::vector<std::array<int, 3>> &unwrap,
                                 PercolationSummary &summary) {
  constexpr std::array<std::array<int, 3>, 6> K_DIRS{
      {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}};
  const std::size_t start_flat = grid.index(start[0], start[1], start[2]);
  comp_id[start_flat] = cid;
  unwrap[start_flat] = {0, 0, 0};

  std::queue<std::array<std::size_t, 3>> bfs;
  bfs.push(start);
  std::vector<std::array<int, 3>> windings;
  auto comp_max_clear = static_cast<double>(clearance[start_flat]);

  while (!bfs.empty()) {
    const auto cur = bfs.front();
    bfs.pop();
    const std::size_t cur_flat = grid.index(cur[0], cur[1], cur[2]);
    comp_max_clear = std::max(comp_max_clear, static_cast<double>(clearance[cur_flat]));

    for (const auto &dir : K_DIRS) {
      const std::size_t nx_i = wrapCoord(static_cast<int>(cur[0]) + dir[0], grid.nx);
      const std::size_t ny_i = wrapCoord(static_cast<int>(cur[1]) + dir[1], grid.ny);
      const std::size_t nz_i = wrapCoord(static_cast<int>(cur[2]) + dir[2], grid.nz);
      const std::size_t nb_flat = grid.index(nx_i, ny_i, nz_i);
      if (clearance[nb_flat] < threshold_r) {
        continue;
      }
      const std::array<int, 3> cand{unwrap[cur_flat][0] + dir[0], unwrap[cur_flat][1] + dir[1],
                                    unwrap[cur_flat][2] + dir[2]};
      if (comp_id[nb_flat] < 0) {
        comp_id[nb_flat] = cid;
        unwrap[nb_flat] = cand;
        bfs.push({nx_i, ny_i, nz_i});
      } else if (unwrap[nb_flat] != cand) {
        recordWindingVector(grid, cand, unwrap[nb_flat], windings, summary);
      }
    }
  }

  if (!windings.empty()) {
    summary.percolates = true;
    summary.max_dimensionality = std::max(summary.max_dimensionality, computeWindingRank(windings));
    summary.max_included_free_diam = std::max(summary.max_included_free_diam, 2.0 * comp_max_clear);
  }
}

[[nodiscard]] PercolationSummary analyzePercolationAtRadius(const PoreGrid &grid,
                                                            const std::vector<float> &clearance,
                                                            float threshold_r) {
  const std::size_t total = grid.total();
  std::vector<std::int32_t> comp_id(total, -1);
  std::vector<std::array<int, 3>> unwrap(total, {0, 0, 0});
  PercolationSummary summary;
  std::int32_t next_cid = 0;

  for (std::size_t z_idx = 0U; z_idx < grid.nz; ++z_idx) {
    for (std::size_t y_idx = 0U; y_idx < grid.ny; ++y_idx) {
      for (std::size_t x_idx = 0U; x_idx < grid.nx; ++x_idx) {
        const std::size_t flat = grid.index(x_idx, y_idx, z_idx);
        if (clearance[flat] < threshold_r || comp_id[flat] >= 0) {
          continue;
        }
        explorePercolationComponent(grid, clearance, threshold_r, {x_idx, y_idx, z_idx}, next_cid++,
                                    comp_id, unwrap, summary);
      }
    }
  }
  return summary;
}

[[nodiscard]] bool findBestAxisSeed(const PoreGrid &grid, const std::vector<float> &clearance,
                                    float probe_r, std::size_t axis,
                                    std::array<std::size_t, 3> &out_seed) noexcept {
  float best_clear = -1.0F;
  for (std::size_t z_idx = 0U; z_idx < ((axis == 2U) ? 1U : grid.nz); ++z_idx) {
    for (std::size_t y_idx = 0U; y_idx < ((axis == 1U) ? 1U : grid.ny); ++y_idx) {
      for (std::size_t x_idx = 0U; x_idx < ((axis == 0U) ? 1U : grid.nx); ++x_idx) {
        const float clr = clearance[grid.index(x_idx, y_idx, z_idx)];
        if (clr >= probe_r && clr > best_clear) {
          best_clear = clr;
          out_seed = {x_idx, y_idx, z_idx};
        }
      }
    }
  }
  return best_clear >= probe_r;
}

void emitPathSkeleton(const core::Cell &cell, const PoreGrid &grid,
                      const std::vector<float> &clearance, const std::vector<std::size_t> &parent,
                      std::size_t goal_state, double max_seg_len,
                      std::vector<render3d::ArrowInstance> &skeleton) {
  const std::size_t total = grid.total();
  const render3d::RgbaColor skel_color{.r = 255, .g = 170, .b = 40, .a = 255};
  std::size_t trace = goal_state;
  while (parent[trace] != std::numeric_limits<std::size_t>::max()) {
    const std::size_t prev = parent[trace];
    const std::size_t f_cur = trace % total;
    const std::size_t f_prev = prev % total;
    const math::Vector3<float> p_cur =
        gridToWorld(cell, grid, f_cur % grid.nx, (f_cur / grid.nx) % grid.ny,
                    f_cur / (grid.nx * grid.ny));
    const math::Vector3<float> p_prev =
        gridToWorld(cell, grid, f_prev % grid.nx, (f_prev / grid.nx) % grid.ny,
                    f_prev / (grid.nx * grid.ny));
    const math::Vector3<float> delta = p_cur - p_prev;
    if (math::norm(delta) < static_cast<float>(max_seg_len)) {
      const float tube_r = std::clamp(clearance[f_cur] * 0.18F, 0.05F, 0.35F);
      skeleton.push_back(render3d::ArrowInstance{
          .origin = p_prev,
          .vector = delta,
          .shaft_radius = tube_r,
          .head_radius = 0.0F,
          .head_length_ratio = 0.0F,
          .color = skel_color,
      });
    }
    trace = prev;
  }
}

struct DijkstraContext {
  const PoreGrid *grid{nullptr};
  const std::vector<float> *clearance{nullptr};
  float probe_r{0.0F};
  std::size_t axis{0U};
  std::size_t dim_len{0U};
  std::size_t total{0U};
  std::array<double, 3> steps{0.0, 0.0, 0.0};
};

[[nodiscard]] int computeLayerDelta(int raw_axis, std::size_t dim_len) noexcept {
  if (raw_axis < 0) {
    return -1;
  }
  if (std::cmp_greater_equal(raw_axis, dim_len)) {
    return 1;
  }
  return 0;
}

[[nodiscard]] std::size_t axisDimLength(const PoreGrid &grid, std::size_t axis) noexcept {
  if (axis == 0U) {
    return grid.nx;
  }
  if (axis == 1U) {
    return grid.ny;
  }
  return grid.nz;
}

using DijkstraQueueItem = std::pair<double, std::size_t>;
using DijkstraMinHeap =
    std::priority_queue<DijkstraQueueItem, std::vector<DijkstraQueueItem>, std::greater<>>;

void relaxDijkstraNeighbors(const DijkstraContext &ctx, double cur_d, std::size_t cur_state,
                            std::vector<double> &dist, std::vector<std::size_t> &parent,
                            DijkstraMinHeap &open_pq) {
  constexpr std::array<std::array<int, 3>, 6> K_DIRS{
      {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}};

  const PoreGrid &grid = *ctx.grid;
  const std::vector<float> &clearance = *ctx.clearance;
  const std::size_t layer = cur_state / ctx.total;
  const std::size_t flat = cur_state % ctx.total;
  const std::array<std::size_t, 3> cur_c{flat % grid.nx, (flat / grid.nx) % grid.ny,
                                         flat / (grid.nx * grid.ny)};

  for (std::size_t dir_idx = 0U; dir_idx < 6U; ++dir_idx) {
    const auto &dir = K_DIRS.at(dir_idx);
    const int raw_axis = static_cast<int>(cur_c.at(ctx.axis)) + dir.at(ctx.axis);
    const int next_layer = static_cast<int>(layer) + computeLayerDelta(raw_axis, ctx.dim_len);
    if (next_layer < 0 || next_layer > 1) {
      continue;
    }
    const std::size_t nb_flat =
        grid.index(wrapCoord(static_cast<int>(cur_c[0]) + dir[0], grid.nx),
                   wrapCoord(static_cast<int>(cur_c[1]) + dir[1], grid.ny),
                   wrapCoord(static_cast<int>(cur_c[2]) + dir[2], grid.nz));
    if (clearance[nb_flat] < ctx.probe_r) {
      continue;
    }
    const std::size_t nb_state = (static_cast<std::size_t>(next_layer) * ctx.total) + nb_flat;
    const double cand_d = cur_d + ctx.steps.at(dir_idx / 2U);
    if (cand_d < dist[nb_state]) {
      dist[nb_state] = cand_d;
      parent[nb_state] = cur_state;
      open_pq.emplace(cand_d, nb_state);
    }
  }
}

[[nodiscard]] double computeAxisTortuosityAndSkeleton(
    const core::Cell &cell, const PoreGrid &grid, const std::vector<float> &clearance,
    float probe_r, std::size_t axis, std::vector<render3d::ArrowInstance> &skeleton) {
  std::array<std::size_t, 3> seed{0U, 0U, 0U};
  if (!findBestAxisSeed(grid, clearance, probe_r, axis, seed)) {
    return 0.0;
  }

  const std::size_t dim_len = axisDimLength(grid, axis);
  const std::size_t total = grid.total();
  const std::size_t states = total * 2U;
  std::vector<double> dist(states, std::numeric_limits<double>::infinity());
  std::vector<std::size_t> parent(states, std::numeric_limits<std::size_t>::max());

  DijkstraMinHeap open_pq;
  const std::size_t start_state = grid.index(seed[0], seed[1], seed[2]);
  dist[start_state] = 0.0;
  open_pq.emplace(0.0, start_state);

  const DijkstraContext ctx{
      .grid = &grid,
      .clearance = &clearance,
      .probe_r = probe_r,
      .axis = axis,
      .dim_len = dim_len,
      .total = total,
      .steps = {grid.step_a, grid.step_b, grid.step_c},
  };

  std::size_t goal_state = std::numeric_limits<std::size_t>::max();
  while (!open_pq.empty()) {
    const auto [cur_d, cur_state] = open_pq.top();
    open_pq.pop();
    if (cur_d > dist[cur_state]) {
      continue;
    }
    if ((cur_state / total) == 1U && (cur_state % total) == start_state) {
      goal_state = cur_state;
      break;
    }
    relaxDijkstraNeighbors(ctx, cur_d, cur_state, dist, parent, open_pq);
  }

  if (goal_state == std::numeric_limits<std::size_t>::max()) {
    return 0.0;
  }

  emitPathSkeleton(cell, grid, clearance, parent, goal_state, ctx.steps.at(axis) * 2.5, skeleton);
  const auto box_len = static_cast<double>(math::norm(cell.latticeVectors()[axis]));
  return (box_len > 1e-9) ? (dist[goal_state] / box_len) : 0.0;
}

void paintEnclosingSphere(const PoreGrid &grid, const std::vector<float> &clearance,
                          std::size_t center_flat, float rad, std::vector<float> &max_pore_r) {
  const std::size_t cx_i = center_flat % grid.nx;
  const std::size_t cy_i = (center_flat / grid.nx) % grid.ny;
  const std::size_t cz_i = center_flat / (grid.nx * grid.ny);
  const auto span_x = static_cast<int>(std::floor(static_cast<double>(rad) / grid.step_a));
  const auto span_y = static_cast<int>(std::floor(static_cast<double>(rad) / grid.step_b));
  const auto span_z = static_cast<int>(std::floor(static_cast<double>(rad) / grid.step_c));
  const double rad_sq = static_cast<double>(rad) * static_cast<double>(rad);

  for (int dz_off = -span_z; dz_off <= span_z; ++dz_off) {
    const double dz_a = static_cast<double>(dz_off) * grid.step_c;
    const double dz_sq = dz_a * dz_a;
    if (dz_sq > rad_sq) {
      continue;
    }
    const std::size_t z_idx = wrapCoord(static_cast<int>(cz_i) + dz_off, grid.nz);
    for (int dy_off = -span_y; dy_off <= span_y; ++dy_off) {
      const double dy_a = static_cast<double>(dy_off) * grid.step_b;
      const double dyz_sq = dz_sq + (dy_a * dy_a);
      if (dyz_sq > rad_sq) {
        continue;
      }
      const std::size_t y_idx = wrapCoord(static_cast<int>(cy_i) + dy_off, grid.ny);
      for (int dx_off = -span_x; dx_off <= span_x; ++dx_off) {
        const double dx_a = static_cast<double>(dx_off) * grid.step_a;
        if (dyz_sq + (dx_a * dx_a) <= rad_sq) {
          const std::size_t x_idx = wrapCoord(static_cast<int>(cx_i) + dx_off, grid.nx);
          const std::size_t flat = grid.index(x_idx, y_idx, z_idx);
          if (clearance[flat] > 0.0F && rad > max_pore_r[flat]) {
            max_pore_r[flat] = rad;
          }
        }
      }
    }
  }
}

void computeGelbGubbinsPsd(const PoreGrid &grid, const std::vector<float> &clearance, double lcd_ang,
                           std::size_t num_bins, analysis::Histogram &diff_psd,
                           analysis::Histogram &cum_psd) {
  const std::size_t total = grid.total();
  const std::size_t bins = std::max<std::size_t>(num_bins, 4U);
  const double max_diam = std::max(lcd_ang * 1.05, 1.0);
  const double bin_w = max_diam / static_cast<double>(bins);

  diff_psd.title = "Pore Size Distribution (Gelb-Gubbins)";
  diff_psd.x_label = "Pore Diameter d";
  diff_psd.x_unit = "A";
  diff_psd.y_label = "dV/dd";
  diff_psd.y_unit = "A^-1";
  diff_psd.bins.resize(bins);

  cum_psd.title = "Cumulative Pore Volume";
  cum_psd.x_label = "Pore Diameter d";
  cum_psd.x_unit = "A";
  cum_psd.y_label = "Cumulative Fraction V(>= d)";
  cum_psd.y_unit = "";
  cum_psd.bins.resize(bins);

  for (std::size_t bin = 0U; bin < bins; ++bin) {
    const auto center = static_cast<real_t>((static_cast<double>(bin) + 0.5) * bin_w);
    diff_psd.bins[bin] = center;
    cum_psd.bins[bin] = center;
  }

  std::vector<float> max_pore_r(total, 0.0F);
  std::vector<std::size_t> void_voxels;
  void_voxels.reserve(total / 2U);
  for (std::size_t idx = 0U; idx < total; ++idx) {
    if (clearance[idx] > 0.0F) {
      void_voxels.push_back(idx);
      max_pore_r[idx] = clearance[idx];
    }
  }
  if (void_voxels.empty()) {
    diff_psd.partials["Total"].assign(bins, static_cast<real_t>(0.0));
    cum_psd.partials["Total"].assign(bins, static_cast<real_t>(0.0));
    return;
  }

  std::ranges::sort(void_voxels, [&](std::size_t lhs, std::size_t rhs) noexcept {
    return clearance[lhs] > clearance[rhs];
  });

  for (const std::size_t center_flat : void_voxels) {
    const float rad = clearance[center_flat];
    if (max_pore_r[center_flat] > rad * 1.02F) {
      continue;
    }
    paintEnclosingSphere(grid, clearance, center_flat, rad, max_pore_r);
  }

  std::vector<double> counts(bins, 0.0);
  for (const std::size_t idx : void_voxels) {
    const double diam = 2.0 * static_cast<double>(max_pore_r[idx]);
    const auto bin = static_cast<std::size_t>(
        std::clamp(std::floor(diam / bin_w), 0.0, static_cast<double>(bins - 1U)));
    counts[bin] += 1.0;
  }

  const auto n_void = static_cast<double>(void_voxels.size());
  std::vector<real_t> diff_vals(bins, static_cast<real_t>(0.0));
  std::vector<real_t> cum_vals(bins, static_cast<real_t>(0.0));
  double running = 0.0;
  for (std::size_t rev = 0U; rev < bins; ++rev) {
    const std::size_t bin = (bins - 1U) - rev;
    const double frac = counts[bin] / n_void;
    running += frac;
    diff_vals[bin] = static_cast<real_t>(frac / bin_w);
    cum_vals[bin] = static_cast<real_t>(running);
  }
  diff_psd.partials["Total"] = std::move(diff_vals);
  cum_psd.partials["Total"] = std::move(cum_vals);
}

} // namespace

void PorousAnalyzer::calculateFrame(analysis::DistributionFunctions &dists,
                                    const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("PSD", calculate(dists.cell()));
}

PorousAnalysisResult PorousAnalyzer::analyze(const core::Cell &cell,
                                             const PorousAnalysisParams &params) {
  PorousAnalysisResult result;
  if (cell.isEmpty() || cell.volume() <= static_cast<real_t>(1e-9)) {
    return result;
  }

  const PoreGrid grid = buildPoreGrid(cell, params);
  std::vector<float> radii(cell.atomCount(), 1.70F);
  for (std::size_t idx = 0U; idx < cell.atomCount(); ++idx) {
    const auto &sym = cell.atoms()[idx].element().symbol;
    const auto iter = params.custom_radii.find(sym);
    const float base_r =
        (iter != params.custom_radii.end()) ? iter->second : SurfaceMeshCalculator::getVdwRadius(sym);
    radii[idx] = std::max(base_r * params.radius_scale, 0.05F);
  }

  std::vector<float> clearance;
  computeClearanceField(cell, grid, radii, clearance);

  // 1. Largest Cavity Diameter (LCD / D_i)
  std::size_t best_lcd_flat = 0U;
  float max_clear = 0.0F;
  for (std::size_t idx = 0U; idx < clearance.size(); ++idx) {
    if (clearance[idx] > max_clear) {
      max_clear = clearance[idx];
      best_lcd_flat = idx;
    }
  }
  result.lcd_ang = 2.0 * static_cast<double>(max_clear);
  const math::Vector3<float> lcd_world =
      gridToWorld(cell, grid, best_lcd_flat % grid.nx, (best_lcd_flat / grid.nx) % grid.ny,
                  best_lcd_flat / (grid.nx * grid.ny));
  result.lcd_center = {lcd_world.x(), lcd_world.y(), lcd_world.z()};

  // 2. Pore Limiting Diameter (PLD / D_f) via binary search + D_if
  double low_r = 0.0;
  auto high_r = static_cast<double>(max_clear);
  PercolationSummary best_perc;
  if (high_r > 1e-4 && analyzePercolationAtRadius(grid, clearance, 1e-4F).percolates) {
    for (int iter = 0; iter < 18; ++iter) {
      const double mid_r = 0.5 * (low_r + high_r);
      const auto perc = analyzePercolationAtRadius(grid, clearance, static_cast<float>(mid_r));
      if (perc.percolates) {
        low_r = mid_r;
        best_perc = perc;
      } else {
        high_r = mid_r;
      }
    }
    result.pld_ang = 2.0 * low_r;
    result.dif_ang = best_perc.max_included_free_diam;
  }

  // 3. Percolation dimensionality & directional tortuosity at target probe radius
  const float probe_r = SurfaceMeshCalculator::probeRadiusForGas(params.probe_gas, params.probe_radius);
  const auto probe_perc = analyzePercolationAtRadius(grid, clearance, probe_r);
  result.channel_dimensionality = probe_perc.max_dimensionality;
  result.percolates_axis = probe_perc.axis_percolates;

  if (params.compute_tortuosity) {
    for (std::size_t axis = 0U; axis < 3U; ++axis) {
      if (result.percolates_axis.at(axis)) {
        result.tortuosity.at(axis) = computeAxisTortuosityAndSkeleton(
            cell, grid, clearance, probe_r, axis, result.channel_skeleton);
      }
    }
  }

  // 4. Gelb-Gubbins geometric PSD
  if (params.compute_psd) {
    computeGelbGubbinsPsd(grid, clearance, result.lcd_ang, params.psd_bins, result.psd_histogram,
                          result.cumulative_psd_histogram);
  }

  return result;
}

analysis::Histogram PorousAnalyzer::calculate(const core::Cell &cell,
                                              const PorousAnalysisParams &params) {
  PorousAnalysisParams psd_params = params;
  psd_params.compute_tortuosity = false;
  return analyze(cell, psd_params).psd_histogram;
}

} // namespace correlation::calculators
