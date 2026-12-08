/**
 * @file SurfaceMeshCalculator.cpp
 * @brief Implementation of Connolly SES/SAS, Gaussian density surface meshes, 3D periodic exact
 * EDT, open/closed percolation BFS, Marching Tetrahedra, and porous metrics.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/SurfaceMeshCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "physics/PhysicalData.hpp"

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

const bool SURFACE_MESH_REGISTERED =
    CalculatorFactory::registerTypeSafe<SurfaceMeshCalculator>("SurfaceMeshCalculator");

constexpr double K_AVOGADRO_ANG3_TO_CM3 = 0.602214076; // N_A * 1e-24 (g/mol / A^3 -> g/cm^3)
constexpr double K_ANG2_TO_M2_PER_MOL = 6022.14076;    // (1e-20 m^2) * N_A -> m^2/g when / mass_Da
constexpr double K_ANG2_PER_ANG3_TO_M2_CM3 = 1e4;      // (1e-20 m^2) / (1e-24 cm^3) = 1e4

constexpr std::array<std::pair<std::string_view, float>, 36> K_VDW_RADII{{
    {"H", 1.20F},  {"He", 1.40F}, {"Li", 1.82F}, {"Be", 1.53F}, {"B", 1.92F},  {"C", 1.70F},
    {"N", 1.55F},  {"O", 1.52F},  {"F", 1.47F},  {"Ne", 1.54F}, {"Na", 2.27F}, {"Mg", 1.73F},
    {"Al", 1.84F}, {"Si", 2.10F}, {"P", 1.80F},  {"S", 1.80F},  {"Cl", 1.75F}, {"Ar", 1.88F},
    {"K", 2.75F},  {"Ca", 2.31F}, {"Ti", 2.00F}, {"V", 2.00F},  {"Cr", 2.00F}, {"Mn", 2.00F},
    {"Fe", 2.00F}, {"Co", 2.00F}, {"Ni", 1.63F}, {"Cu", 1.40F}, {"Zn", 1.39F}, {"Ga", 1.87F},
    {"Ge", 2.11F}, {"Br", 1.85F}, {"Zr", 2.16F}, {"Ag", 1.72F}, {"I", 1.98F},  {"Au", 1.66F},
}};

struct GridSpec {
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

[[nodiscard]] GridSpec computeGridSpec(const core::Cell &cell,
                                       const SurfaceMeshParams &params) noexcept {
  const auto &lat = cell.latticeVectors();
  const auto len_a = static_cast<double>(math::norm(lat[0]));
  const auto len_b = static_cast<double>(math::norm(lat[1]));
  const auto len_c = static_cast<double>(math::norm(lat[2]));
  const double spacing = std::max(static_cast<double>(params.grid_spacing), 0.08);
  const std::size_t max_dim = std::clamp<std::size_t>(params.max_grid_dim, 8U, 192U);

  const auto dim_for = [spacing, max_dim](double length) noexcept -> std::size_t {
    const auto raw = static_cast<std::size_t>(std::ceil(length / spacing));
    return std::clamp<std::size_t>(raw, 8U, max_dim);
  };

  GridSpec spec;
  spec.nx = dim_for(len_a);
  spec.ny = dim_for(len_b);
  spec.nz = dim_for(len_c);
  spec.step_a = len_a / static_cast<double>(spec.nx);
  spec.step_b = len_b / static_cast<double>(spec.ny);
  spec.step_c = len_c / static_cast<double>(spec.nz);
  return spec;
}

[[nodiscard]] math::Vector3<float> voxelToWorld(const core::Cell &cell, const GridSpec &spec,
                                                std::size_t x_idx, std::size_t y_idx,
                                                std::size_t z_idx) noexcept {
  const auto &lat = cell.latticeVectors();
  const auto frac_a = static_cast<real_t>((static_cast<double>(x_idx) + 0.5) /
                                          static_cast<double>(spec.nx));
  const auto frac_b = static_cast<real_t>((static_cast<double>(y_idx) + 0.5) /
                                          static_cast<double>(spec.ny));
  const auto frac_c = static_cast<real_t>((static_cast<double>(z_idx) + 0.5) /
                                          static_cast<double>(spec.nz));
  return math::Vector3<float>((lat[0] * frac_a) + (lat[1] * frac_b) + (lat[2] * frac_c));
}

/// 1D Felzenszwalb-Huttenlocher exact squared Euclidean Distance Transform on a periodic ring.
void edt1DPeriodic(const std::vector<double> &input, double step_sq, std::vector<double> &output) {
  const std::size_t n_len = input.size();
  const std::size_t ext = n_len * 3U;
  std::vector<int> v_idx(ext, 0);
  std::vector<double> z_bound(ext + 1U, 0.0);
  int k_parab = 0;
  v_idx[0] = 0;
  z_bound[0] = -std::numeric_limits<double>::infinity();
  z_bound[1] = std::numeric_limits<double>::infinity();

  const auto val_at = [&](int pos) noexcept -> double {
    const auto wrapped = static_cast<std::size_t>(pos) % n_len;
    return input[wrapped];
  };

  for (int q_pos = 1; std::cmp_less(q_pos, ext); ++q_pos) {
    const double f_q = val_at(q_pos);
    if (f_q >= 1e29) {
      continue;
    }
    double s_inter = 0.0;
    while (true) {
      const int r_pos = v_idx[static_cast<std::size_t>(k_parab)];
      const double f_r = val_at(r_pos);
      if (f_r >= 1e29) {
        if (k_parab == 0) {
          v_idx[0] = q_pos;
          z_bound[1] = std::numeric_limits<double>::infinity();
          break;
        }
        --k_parab;
        continue;
      }
      const auto q_d = static_cast<double>(q_pos);
      const auto r_d = static_cast<double>(r_pos);
      s_inter = ((f_q + (step_sq * q_d * q_d)) - (f_r + (step_sq * r_d * r_d))) /
                (2.0 * step_sq * (q_d - r_d));
      if (s_inter <= z_bound[static_cast<std::size_t>(k_parab)]) {
        --k_parab;
      } else {
        ++k_parab;
        v_idx[static_cast<std::size_t>(k_parab)] = q_pos;
        z_bound[static_cast<std::size_t>(k_parab)] = s_inter;
        z_bound[static_cast<std::size_t>(k_parab) + 1U] = std::numeric_limits<double>::infinity();
        break;
      }
    }
  }

  int k_scan = 0;
  output.resize(n_len);
  for (std::size_t idx = 0U; idx < n_len; ++idx) {
    const int q_pos = static_cast<int>(idx + n_len);
    while (z_bound[static_cast<std::size_t>(k_scan) + 1U] < static_cast<double>(q_pos)) {
      ++k_scan;
    }
    const int r_pos = v_idx[static_cast<std::size_t>(k_scan)];
    const double f_r = val_at(r_pos);
    if (f_r >= 1e29) {
      output[idx] = 1e30;
    } else {
      const auto diff = static_cast<double>(q_pos - r_pos);
      output[idx] = (step_sq * diff * diff) + f_r;
    }
  }
}

void edtPassX(const GridSpec &spec, std::vector<double> &field) {
  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, spec.nz),
                    [&](const tbb::blocked_range<std::size_t> &z_range) {
                      std::vector<double> line(spec.nx);
                      std::vector<double> out(spec.nx);
                      for (std::size_t iz = z_range.begin(); iz < z_range.end(); ++iz) {
                        for (std::size_t iy = 0U; iy < spec.ny; ++iy) {
                          const std::size_t base = spec.index(0U, iy, iz);
                          std::copy_n(field.data() + base, spec.nx, line.data());
                          edt1DPeriodic(line, spec.step_a * spec.step_a, out);
                          std::copy_n(out.data(), spec.nx, field.data() + base);
                        }
                      }
                    });
}

void edtPassY(const GridSpec &spec, std::vector<double> &field) {
  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, spec.nz),
                    [&](const tbb::blocked_range<std::size_t> &z_range) {
                      std::vector<double> line(spec.ny);
                      std::vector<double> out(spec.ny);
                      for (std::size_t iz = z_range.begin(); iz < z_range.end(); ++iz) {
                        for (std::size_t ix = 0U; ix < spec.nx; ++ix) {
                          for (std::size_t iy = 0U; iy < spec.ny; ++iy) {
                            line[iy] = field[spec.index(ix, iy, iz)];
                          }
                          edt1DPeriodic(line, spec.step_b * spec.step_b, out);
                          for (std::size_t iy = 0U; iy < spec.ny; ++iy) {
                            field[spec.index(ix, iy, iz)] = out[iy];
                          }
                        }
                      }
                    });
}

void edtPassZ(const GridSpec &spec, std::vector<double> &field) {
  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, spec.ny),
                    [&](const tbb::blocked_range<std::size_t> &y_range) {
                      std::vector<double> line(spec.nz);
                      std::vector<double> out(spec.nz);
                      for (std::size_t iy = y_range.begin(); iy < y_range.end(); ++iy) {
                        for (std::size_t ix = 0U; ix < spec.nx; ++ix) {
                          for (std::size_t iz = 0U; iz < spec.nz; ++iz) {
                            line[iz] = field[spec.index(ix, iy, iz)];
                          }
                          edt1DPeriodic(line, spec.step_c * spec.step_c, out);
                          for (std::size_t iz = 0U; iz < spec.nz; ++iz) {
                            field[spec.index(ix, iy, iz)] = out[iz];
                          }
                        }
                      }
                    });
}

/// 3D separable periodic exact squared Euclidean Distance Transform from a binary seed mask.
void computePeriodicEdt3D(const GridSpec &spec, const std::vector<std::uint8_t> &seed_mask,
                          std::vector<double> &dist_sq_field) {
  const std::size_t total = spec.total();
  dist_sq_field.resize(total);
  for (std::size_t idx = 0U; idx < total; ++idx) {
    dist_sq_field[idx] = (seed_mask[idx] != 0U) ? 0.0 : 1e30;
  }
  edtPassX(spec, dist_sq_field);
  edtPassY(spec, dist_sq_field);
  edtPassZ(spec, dist_sq_field);
}

[[nodiscard]] std::size_t wrapIndex(int val, std::size_t dim) noexcept {
  const auto dim_i = static_cast<int>(dim);
  return static_cast<std::size_t>(((val % dim_i) + dim_i) % dim_i);
}

void splatSingleAtom(const core::Cell &cell, const GridSpec &spec,
                     const math::Vector3<real_t> &atom_pos, float atom_radius, float probe_radius,
                     bool gaussian_mode, std::vector<float> &field) {
  const double eff_r = static_cast<double>(atom_radius) +
                       (gaussian_mode ? 0.0 : static_cast<double>(probe_radius));
  const double max_step = std::max({spec.step_a, spec.step_b, spec.step_c});
  const double cutoff = gaussian_mode ? (3.0 * eff_r) : (eff_r + (max_step * 2.0));
  const auto span_x = static_cast<int>(std::ceil(cutoff / spec.step_a));
  const auto span_y = static_cast<int>(std::ceil(cutoff / spec.step_b));
  const auto span_z = static_cast<int>(std::ceil(cutoff / spec.step_c));

  const math::Vector3<real_t> frac = cell.inverseLatticeVectors() * atom_pos;
  const auto wrap_center = [](double f_val, std::size_t dim) noexcept -> int {
    const double wrapped = f_val - std::floor(f_val);
    return static_cast<int>(std::floor(wrapped * static_cast<double>(dim)));
  };
  const int center_x = wrap_center(static_cast<double>(frac.x()), spec.nx);
  const int center_y = wrap_center(static_cast<double>(frac.y()), spec.ny);
  const int center_z = wrap_center(static_cast<double>(frac.z()), spec.nz);
  const double inv_two_sig2 =
      gaussian_mode ? (1.0 / std::max(0.5 * eff_r * eff_r, 1e-6)) : 0.0;

  for (int dz_off = -span_z; dz_off <= span_z; ++dz_off) {
    const std::size_t iz_idx = wrapIndex(center_z + dz_off, spec.nz);
    for (int dy_off = -span_y; dy_off <= span_y; ++dy_off) {
      const std::size_t iy_idx = wrapIndex(center_y + dy_off, spec.ny);
      for (int dx_off = -span_x; dx_off <= span_x; ++dx_off) {
        const std::size_t ix_idx = wrapIndex(center_x + dx_off, spec.nx);
        const math::Vector3<float> world_pt = voxelToWorld(cell, spec, ix_idx, iy_idx, iz_idx);
        const math::Vector3<real_t> diff = cell.minimumImage(
            math::Vector3<real_t>(world_pt.x(), world_pt.y(), world_pt.z()) - atom_pos);
        const auto dist_sq = static_cast<double>(math::dot(diff, diff));
        const std::size_t flat = spec.index(ix_idx, iy_idx, iz_idx);
        if (gaussian_mode) {
          if (dist_sq <= cutoff * cutoff) {
            field[flat] += static_cast<float>(std::exp(-dist_sq * inv_two_sig2));
          }
        } else {
          const auto signed_d = static_cast<float>(std::sqrt(dist_sq) - eff_r);
          field[flat] = std::min(field[flat], signed_d);
        }
      }
    }
  }
}

void buildAtomField(const core::Cell &cell, const GridSpec &spec, const std::vector<float> &radii,
                    float probe_radius, bool gaussian_mode, std::vector<float> &field) {
  field.assign(spec.total(), gaussian_mode ? 0.0F : 1e6F);
  const auto &atoms = cell.atoms();
  for (std::size_t atom_idx = 0U; atom_idx < atoms.size(); ++atom_idx) {
    splatSingleAtom(cell, spec, atoms[atom_idx].position(), radii[atom_idx], probe_radius,
                    gaussian_mode, field);
  }
}

struct PorePercolationResult {
  std::vector<std::uint8_t> open_mask;
  std::vector<std::uint8_t> closed_mask;
  std::size_t open_components{0U};
  std::size_t closed_components{0U};
};

[[nodiscard]] bool floodFillPoreComponent(const GridSpec &spec,
                                          const std::vector<std::uint8_t> &free_mask,
                                          std::array<std::size_t, 3> start, std::int32_t cid,
                                          std::vector<std::int32_t> &comp_id,
                                          std::vector<std::array<int, 3>> &unwrap,
                                          std::vector<std::size_t> &members) {
  constexpr std::array<std::array<int, 3>, 6> K_DIRS{
      {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}}};
  const std::size_t start_flat = spec.index(start[0], start[1], start[2]);
  comp_id[start_flat] = cid;
  unwrap[start_flat] = {0, 0, 0};
  members.clear();

  std::queue<std::array<std::size_t, 3>> bfs;
  bfs.push(start);
  bool percolates = false;

  while (!bfs.empty()) {
    const auto cur = bfs.front();
    bfs.pop();
    const std::size_t cur_flat = spec.index(cur[0], cur[1], cur[2]);
    members.push_back(cur_flat);

    for (const auto &dir : K_DIRS) {
      const std::size_t nx_i = wrapIndex(static_cast<int>(cur[0]) + dir[0], spec.nx);
      const std::size_t ny_i = wrapIndex(static_cast<int>(cur[1]) + dir[1], spec.ny);
      const std::size_t nz_i = wrapIndex(static_cast<int>(cur[2]) + dir[2], spec.nz);
      const std::size_t nb_flat = spec.index(nx_i, ny_i, nz_i);
      if (free_mask[nb_flat] == 0U) {
        continue;
      }
      const std::array<int, 3> cand_unwrap{
          unwrap[cur_flat][0] + dir[0],
          unwrap[cur_flat][1] + dir[1],
          unwrap[cur_flat][2] + dir[2],
      };
      if (comp_id[nb_flat] < 0) {
        comp_id[nb_flat] = cid;
        unwrap[nb_flat] = cand_unwrap;
        bfs.push({nx_i, ny_i, nz_i});
      } else if (unwrap[nb_flat] != cand_unwrap) {
        percolates = true;
      }
    }
  }
  return percolates;
}

[[nodiscard]] PorePercolationResult
classifyOpenClosedPores(const GridSpec &spec, const std::vector<std::uint8_t> &free_mask) {
  const std::size_t total = spec.total();
  PorePercolationResult out;
  out.open_mask.assign(total, 0U);
  out.closed_mask.assign(total, 0U);

  std::vector<std::int32_t> comp_id(total, -1);
  std::vector<std::array<int, 3>> unwrap(total, {0, 0, 0});
  std::vector<std::size_t> members;
  std::int32_t next_comp = 0;

  for (std::size_t iz = 0U; iz < spec.nz; ++iz) {
    for (std::size_t iy = 0U; iy < spec.ny; ++iy) {
      for (std::size_t ix = 0U; ix < spec.nx; ++ix) {
        const std::size_t start_flat = spec.index(ix, iy, iz);
        if (free_mask[start_flat] == 0U || comp_id[start_flat] >= 0) {
          continue;
        }
        const bool percolates = floodFillPoreComponent(spec, free_mask, {ix, iy, iz}, next_comp++,
                                                       comp_id, unwrap, members);
        auto &target_mask = percolates ? out.open_mask : out.closed_mask;
        if (percolates) {
          ++out.open_components;
        } else {
          ++out.closed_components;
        }
        for (const std::size_t flat : members) {
          target_mask[flat] = 1U;
        }
      }
    }
  }
  return out;
}

/// Watertight Marching Tetrahedra on a single tetrahedron (4 corners with scalar values).
void polygonizeTetrahedron(const std::array<math::Vector3<float>, 4> &pts,
                           const std::array<float, 4> &vals, float isolevel,
                           render3d::RgbaColor color, render3d::MeshInstance &mesh,
                           double &area_accum) {
  std::array<std::size_t, 4> inside{};
  std::array<std::size_t, 4> outside{};
  std::size_t n_in = 0U;
  std::size_t n_out = 0U;
  for (std::size_t idx = 0U; idx < 4U; ++idx) {
    if (vals.at(idx) < isolevel) {
      inside.at(n_in++) = idx;
    } else {
      outside.at(n_out++) = idx;
    }
  }
  if (n_in == 0U || n_in == 4U) {
    return;
  }

  const auto interp = [&](std::size_t idx_a, std::size_t idx_b) noexcept -> math::Vector3<float> {
    const float val_a = vals.at(idx_a);
    const float val_b = vals.at(idx_b);
    const float denom = val_b - val_a;
    const float frac =
        (std::abs(denom) > 1e-8F) ? std::clamp((isolevel - val_a) / denom, 0.0F, 1.0F) : 0.5F;
    return pts.at(idx_a) + ((pts.at(idx_b) - pts.at(idx_a)) * frac);
  };

  const auto emit_tri = [&](const math::Vector3<float> &vert0, const math::Vector3<float> &vert1,
                            const math::Vector3<float> &vert2) {
    const math::Vector3<float> cross = math::cross(vert1 - vert0, vert2 - vert0);
    area_accum += 0.5 * static_cast<double>(math::norm(cross));
    const auto base = static_cast<std::uint32_t>(mesh.vertices.size());
    mesh.vertices.push_back(
        render3d::MeshVertex{.position = vert0, .normal = {0, 1, 0}, .color = color});
    mesh.vertices.push_back(
        render3d::MeshVertex{.position = vert1, .normal = {0, 1, 0}, .color = color});
    mesh.vertices.push_back(
        render3d::MeshVertex{.position = vert2, .normal = {0, 1, 0}, .color = color});
    mesh.indices.insert(mesh.indices.end(), {base, base + 1U, base + 2U});
  };

  if (n_in == 1U || n_in == 3U) {
    const std::size_t single = (n_in == 1U) ? inside[0] : outside[0];
    const auto &others = (n_in == 1U) ? outside : inside;
    emit_tri(interp(single, others[0]), interp(single, others[1]), interp(single, others[2]));
  } else {
    const math::Vector3<float> p00 = interp(inside[0], outside[0]);
    const math::Vector3<float> p01 = interp(inside[0], outside[1]);
    const math::Vector3<float> p10 = interp(inside[1], outside[0]);
    const math::Vector3<float> p11 = interp(inside[1], outside[1]);
    emit_tri(p00, p01, p11);
    emit_tri(p00, p11, p10);
  }
}

void extractPeriodicIsosurface(const core::Cell &cell, const GridSpec &spec,
                               const std::vector<float> &scalar_field, float isolevel,
                               float opacity, render3d::MeshInstance &mesh, double &out_area) {
  out_area = 0.0;
  mesh.vertices.clear();
  mesh.indices.clear();
  mesh.opacity = opacity;
  mesh.visible = true;
  mesh.double_sided = true;

  constexpr std::array<std::array<std::size_t, 4>, 6> K_CUBE_TETS{{
      {0, 5, 1, 6},
      {0, 1, 2, 6},
      {0, 2, 3, 6},
      {0, 3, 7, 6},
      {0, 7, 4, 6},
      {0, 4, 5, 6},
  }};
  const render3d::RgbaColor surf_color{.r = 72, .g = 190, .b = 225, .a = 255};
  const auto &lat = cell.latticeVectors();

  for (std::size_t iz = 0U; iz < spec.nz; ++iz) {
    const std::size_t iz1 = (iz + 1U) % spec.nz;
    for (std::size_t iy = 0U; iy < spec.ny; ++iy) {
      const std::size_t iy1 = (iy + 1U) % spec.ny;
      for (std::size_t ix = 0U; ix < spec.nx; ++ix) {
        const std::size_t ix1 = (ix + 1U) % spec.nx;
        const std::array<float, 8> c_vals{
            scalar_field[spec.index(ix, iy, iz)],   scalar_field[spec.index(ix1, iy, iz)],
            scalar_field[spec.index(ix1, iy1, iz)], scalar_field[spec.index(ix, iy1, iz)],
            scalar_field[spec.index(ix, iy, iz1)],  scalar_field[spec.index(ix1, iy, iz1)],
            scalar_field[spec.index(ix1, iy1, iz1)], scalar_field[spec.index(ix, iy1, iz1)],
        };

        bool any_in = false;
        bool any_out = false;
        for (const float val : c_vals) {
          any_in = any_in || (val < isolevel);
          any_out = any_out || (val >= isolevel);
        }
        if (!any_in || !any_out) {
          continue;
        }

        const auto corner_pos = [&](std::size_t off_x, std::size_t off_y,
                                    std::size_t off_z) noexcept -> math::Vector3<float> {
          const auto frac_a = static_cast<real_t>((static_cast<double>(ix + off_x) + 0.5) /
                                                  static_cast<double>(spec.nx));
          const auto frac_b = static_cast<real_t>((static_cast<double>(iy + off_y) + 0.5) /
                                                  static_cast<double>(spec.ny));
          const auto frac_c = static_cast<real_t>((static_cast<double>(iz + off_z) + 0.5) /
                                                  static_cast<double>(spec.nz));
          return math::Vector3<float>((lat[0] * frac_a) + (lat[1] * frac_b) + (lat[2] * frac_c));
        };

        const std::array<math::Vector3<float>, 8> c_pts{
            corner_pos(0, 0, 0), corner_pos(1, 0, 0), corner_pos(1, 1, 0), corner_pos(0, 1, 0),
            corner_pos(0, 0, 1), corner_pos(1, 0, 1), corner_pos(1, 1, 1), corner_pos(0, 1, 1),
        };

        for (const auto &tet : K_CUBE_TETS) {
          polygonizeTetrahedron(
              {c_pts.at(tet[0]), c_pts.at(tet[1]), c_pts.at(tet[2]), c_pts.at(tet[3])},
              {c_vals.at(tet[0]), c_vals.at(tet[1]), c_vals.at(tet[2]), c_vals.at(tet[3])},
              isolevel, surf_color, mesh, out_area);
        }
      }
    }
  }
  mesh.computeSmoothNormals();
}

[[nodiscard]] double computeFrameworkMassDa(const core::Cell &cell) noexcept {
  double total_mass = 0.0;
  for (const auto &atom : cell.atoms()) {
    const auto mass_opt = physics::findAtomicMass(atom.element().symbol);
    total_mass += mass_opt.has_value() ? static_cast<double>(*mass_opt) : 12.011;
  }
  return total_mass;
}

void evaluateConnollyOrSas(const core::Cell &cell, const GridSpec &spec,
                           const std::vector<float> &radii, float probe_r, SurfaceMeshMode mode,
                           double voxel_vol, std::vector<float> &scalar_field,
                           SurfaceMeshResult &result) {
  const std::size_t total_voxels = spec.total();
  buildAtomField(cell, spec, radii, probe_r, false, scalar_field);
  std::vector<std::uint8_t> free_mask(total_voxels, 0U);
  for (std::size_t idx = 0U; idx < total_voxels; ++idx) {
    if (scalar_field[idx] >= 0.0F) {
      free_mask[idx] = 1U;
    }
  }

  const auto perc = classifyOpenClosedPores(spec, free_mask);
  result.open_pore_channels = perc.open_components;
  result.closed_pore_cavities = perc.closed_components;

  std::size_t open_av_vox = 0U;
  std::size_t closed_av_vox = 0U;
  for (std::size_t idx = 0U; idx < total_voxels; ++idx) {
    open_av_vox += perc.open_mask[idx];
    closed_av_vox += perc.closed_mask[idx];
  }
  result.accessible_volume_ang3 = static_cast<double>(open_av_vox) * voxel_vol;
  result.inaccessible_volume_ang3 = static_cast<double>(closed_av_vox) * voxel_vol;

  if (mode == SurfaceMeshMode::ConnollySES) {
    std::vector<double> dist_sq_all;
    std::vector<double> dist_sq_open;
    computePeriodicEdt3D(spec, free_mask, dist_sq_all);
    computePeriodicEdt3D(spec, perc.open_mask, dist_sq_open);

    const double probe_r_sq = static_cast<double>(probe_r) * static_cast<double>(probe_r);
    std::size_t pov_all_vox = 0U;
    std::size_t pov_open_vox = 0U;
    scalar_field.resize(total_voxels);
    for (std::size_t idx = 0U; idx < total_voxels; ++idx) {
      scalar_field[idx] = static_cast<float>(static_cast<double>(probe_r) - std::sqrt(dist_sq_all[idx]));
      if (dist_sq_all[idx] <= probe_r_sq) {
        ++pov_all_vox;
      }
      if (dist_sq_open[idx] <= probe_r_sq) {
        ++pov_open_vox;
      }
    }
    result.void_volume_ang3 = static_cast<double>(pov_all_vox) * voxel_vol;
    result.connolly_open_volume_ang3 = static_cast<double>(pov_open_vox) * voxel_vol;
    result.connolly_closed_volume_ang3 =
        std::max(result.void_volume_ang3 - result.connolly_open_volume_ang3, 0.0);
    result.solid_volume_ang3 = std::max(result.cell_volume_ang3 - result.void_volume_ang3, 0.0);
    result.mesh.name = "connolly_ses";
  } else {
    result.void_volume_ang3 = result.accessible_volume_ang3 + result.inaccessible_volume_ang3;
    result.connolly_open_volume_ang3 = result.accessible_volume_ang3;
    result.connolly_closed_volume_ang3 = result.inaccessible_volume_ang3;
    result.solid_volume_ang3 = std::max(result.cell_volume_ang3 - result.void_volume_ang3, 0.0);
    result.mesh.name = "solvent_accessible_sas";
  }
}

} // namespace

float SurfaceMeshCalculator::probeRadiusForGas(ProbeGas gas, float custom_radius) noexcept {
  switch (gas) {
  case ProbeGas::Helium:
    return 1.28F;
  case ProbeGas::Hydrogen:
    return 1.45F;
  case ProbeGas::CO2:
    return 1.65F;
  case ProbeGas::Argon:
    return 1.70F;
  case ProbeGas::Nitrogen:
    return 1.86F;
  case ProbeGas::Custom:
    return std::max(custom_radius, 0.0F);
  }
  return std::max(custom_radius, 0.0F);
}

float SurfaceMeshCalculator::getVdwRadius(std::string_view symbol) noexcept {
  for (const auto &[elem_sym, elem_rad] : K_VDW_RADII) {
    if (elem_sym == symbol) {
      return elem_rad;
    }
  }
  return 1.70F;
}

void SurfaceMeshCalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                           const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("SurfaceMesh", calculate(dists.cell()));
}

SurfaceMeshResult SurfaceMeshCalculator::analyze(const core::Cell &cell,
                                                 const SurfaceMeshParams &params) {
  SurfaceMeshResult result;
  result.cell_volume_ang3 = static_cast<double>(cell.volume());
  if (cell.isEmpty() || result.cell_volume_ang3 <= 1e-9) {
    return result;
  }

  const float probe_r = probeRadiusForGas(params.probe_gas, params.probe_radius);
  const GridSpec spec = computeGridSpec(cell, params);
  const std::size_t total_voxels = spec.total();
  const double voxel_vol = result.cell_volume_ang3 / static_cast<double>(total_voxels);

  std::vector<float> radii(cell.atomCount(), 1.70F);
  for (std::size_t idx = 0U; idx < cell.atomCount(); ++idx) {
    const auto &sym = cell.atoms()[idx].element().symbol;
    const auto iter = params.custom_radii.find(sym);
    const float base_r = (iter != params.custom_radii.end()) ? iter->second : getVdwRadius(sym);
    radii[idx] = std::max(base_r * params.radius_scale, 0.05F);
  }

  std::vector<float> scalar_field;
  float isolevel = 0.0F;

  if (params.mode == SurfaceMeshMode::GaussianDensity) {
    buildAtomField(cell, spec, radii, 0.0F, true, scalar_field);
    isolevel = params.gaussian_isolevel;
    std::size_t solid_voxels = 0U;
    for (const float val : scalar_field) {
      if (val >= isolevel) {
        ++solid_voxels;
      }
    }
    result.solid_volume_ang3 = static_cast<double>(solid_voxels) * voxel_vol;
    result.void_volume_ang3 = result.cell_volume_ang3 - result.solid_volume_ang3;
    result.connolly_open_volume_ang3 = result.void_volume_ang3;
    result.mesh.name = "gaussian_surface";
  } else {
    evaluateConnollyOrSas(cell, spec, radii, probe_r, params.mode, voxel_vol, scalar_field, result);
  }

  if (params.extract_mesh) {
    extractPeriodicIsosurface(cell, spec, scalar_field, isolevel, params.mesh_opacity, result.mesh,
                              result.surface_area_ang2);
  }

  result.total_porosity = result.void_volume_ang3 / result.cell_volume_ang3;
  result.open_porosity = result.connolly_open_volume_ang3 / result.cell_volume_ang3;
  result.closed_porosity = result.connolly_closed_volume_ang3 / result.cell_volume_ang3;

  const double mass_da = computeFrameworkMassDa(cell);
  if (mass_da > 1e-9) {
    result.bulk_density_gcm3 = mass_da / (K_AVOGADRO_ANG3_TO_CM3 * result.cell_volume_ang3);
    if (result.solid_volume_ang3 > 1e-9) {
      result.skeletal_density_gcm3 = mass_da / (K_AVOGADRO_ANG3_TO_CM3 * result.solid_volume_ang3);
    }
    result.gravimetric_surface_area_m2g =
        (result.surface_area_ang2 * K_ANG2_TO_M2_PER_MOL) / mass_da;
  }
  result.volumetric_surface_area_m2cm3 =
      (result.surface_area_ang2 / result.cell_volume_ang3) * K_ANG2_PER_ANG3_TO_M2_CM3;

  return result;
}

analysis::Histogram SurfaceMeshCalculator::calculate(const core::Cell &cell,
                                                     const SurfaceMeshParams &params) {
  SurfaceMeshParams fast_params = params;
  fast_params.extract_mesh = false;
  const auto res = analyze(cell, fast_params);
  analysis::Histogram hist;
  hist.title = "Porosity Breakdown";
  hist.x_label = "Region (0=Solid,1=OpenVoid,2=ClosedVoid)";
  hist.x_unit = "region";
  hist.y_label = "Volume Fraction";
  hist.y_unit = "";
  hist.bins = {static_cast<real_t>(0), static_cast<real_t>(1), static_cast<real_t>(2)};
  hist.partials["Total"] = {static_cast<real_t>(1.0 - res.total_porosity),
                            static_cast<real_t>(res.open_porosity),
                            static_cast<real_t>(res.closed_porosity)};
  return hist;
}

} // namespace correlation::calculators
