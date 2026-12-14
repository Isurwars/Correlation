/**
 * @file PTMCalculator.cpp
 * @brief Native C++23 implementation of Polyhedral Template Matching (PTM) with Horn's optimal
 * quaternion Kabsch solver and IPF orientation coloring.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/PTMCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace correlation::calculators {

namespace {

const bool PTM_REGISTERED = CalculatorFactory::registerTypeSafe<PTMCalculator>("PTMCalculator");

using Vec3d = std::array<double, 3>;
using Mat3d = std::array<std::array<double, 3>, 3>;
using Mat4d = std::array<std::array<double, 4>, 4>;
using Quat4d = std::array<double, 4>;

struct PtmNeighbor {
  Vec3d vec{};
  double dist_sq{0.0};
};

[[nodiscard]] double dot3(const Vec3d &lhs, const Vec3d &rhs) noexcept {
  return (lhs[0] * rhs[0]) + (lhs[1] * rhs[1]) + (lhs[2] * rhs[2]);
}

[[nodiscard]] Vec3d cross3(const Vec3d &lhs, const Vec3d &rhs) noexcept {
  return {(lhs[1] * rhs[2]) - (lhs[2] * rhs[1]), (lhs[2] * rhs[0]) - (lhs[0] * rhs[2]),
          (lhs[0] * rhs[1]) - (lhs[1] * rhs[0])};
}

[[nodiscard]] double norm3(const Vec3d &vec) noexcept { return std::sqrt(dot3(vec, vec)); }

[[nodiscard]] Vec3d normalize3(const Vec3d &vec) noexcept {
  const double len = norm3(vec);
  if (len <= 1e-12) {
    return {0.0, 0.0, 1.0};
  }
  const double inv = 1.0 / len;
  return {vec[0] * inv, vec[1] * inv, vec[2] * inv};
}

[[nodiscard]] Mat3d quatToRotMat(const Quat4d &quat) noexcept {
  const double q_w = quat[0];
  const double q_x = quat[1];
  const double q_y = quat[2];
  const double q_z = quat[3];
  return {{
      {1.0 - (2.0 * ((q_y * q_y) + (q_z * q_z))), 2.0 * ((q_x * q_y) - (q_z * q_w)),
       2.0 * ((q_x * q_z) + (q_y * q_w))},
      {2.0 * ((q_x * q_y) + (q_z * q_w)), 1.0 - (2.0 * ((q_x * q_x) + (q_z * q_z))),
       2.0 * ((q_y * q_z) - (q_x * q_w))},
      {2.0 * ((q_x * q_z) - (q_y * q_w)), 2.0 * ((q_y * q_z) + (q_x * q_w)),
       1.0 - (2.0 * ((q_x * q_x) + (q_y * q_y)))},
  }};
}

[[nodiscard]] Vec3d mulMatVec(const Mat3d &mat, const Vec3d &vec) noexcept {
  return {
      (mat[0][0] * vec[0]) + (mat[0][1] * vec[1]) + (mat[0][2] * vec[2]),
      (mat[1][0] * vec[0]) + (mat[1][1] * vec[1]) + (mat[1][2] * vec[2]),
      (mat[2][0] * vec[0]) + (mat[2][1] * vec[1]) + (mat[2][2] * vec[2]),
  };
}

[[nodiscard]] Vec3d mulMatTVec(const Mat3d &mat, const Vec3d &vec) noexcept {
  return {
      (mat[0][0] * vec[0]) + (mat[1][0] * vec[1]) + (mat[2][0] * vec[2]),
      (mat[0][1] * vec[0]) + (mat[1][1] * vec[1]) + (mat[2][1] * vec[2]),
      (mat[0][2] * vec[0]) + (mat[1][2] * vec[1]) + (mat[2][2] * vec[2]),
  };
}

void applyJacobiRotation4x4(Mat4d &mat, Mat4d &vecs, std::size_t row, std::size_t col) noexcept {
  const double off = mat.at(row).at(col);
  if (std::abs(off) < 1e-13) {
    return;
  }
  const double diff = mat.at(col).at(col) - mat.at(row).at(row);
  const double tau = diff / (2.0 * off);
  const double tan_t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + (tau * tau))))
                                    : (-1.0 / (-tau + std::sqrt(1.0 + (tau * tau))));
  const double cos_t = 1.0 / std::sqrt(1.0 + (tan_t * tan_t));
  const double sin_t = tan_t * cos_t;

  mat.at(row).at(row) -= tan_t * off;
  mat.at(col).at(col) += tan_t * off;
  mat.at(row).at(col) = 0.0;
  mat.at(col).at(row) = 0.0;

  for (std::size_t idx = 0U; idx < 4U; ++idx) {
    if (idx != row && idx != col) {
      const double m_ir = mat.at(idx).at(row);
      const double m_ic = mat.at(idx).at(col);
      mat.at(idx).at(row) = (cos_t * m_ir) - (sin_t * m_ic);
      mat.at(row).at(idx) = mat.at(idx).at(row);
      mat.at(idx).at(col) = (sin_t * m_ir) + (cos_t * m_ic);
      mat.at(col).at(idx) = mat.at(idx).at(col);
    }
    const double v_ir = vecs.at(idx).at(row);
    const double v_ic = vecs.at(idx).at(col);
    vecs.at(idx).at(row) = (cos_t * v_ir) - (sin_t * v_ic);
    vecs.at(idx).at(col) = (sin_t * v_ir) + (cos_t * v_ic);
  }
}

/**
 * @brief Computes dominant eigenvector of a 4x4 symmetric matrix via cyclic Jacobi rotations.
 * Used for Horn's (1987) closed-form optimal rotation quaternion.
 */
[[nodiscard]] Quat4d dominantEigenvector4x4(Mat4d mat) noexcept {
  Mat4d vecs{
      {{1.0, 0.0, 0.0, 0.0}, {0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 1.0}}};

  for (int sweep = 0; sweep < 18; ++sweep) {
    for (std::size_t row = 0U; row < 4U; ++row) {
      for (std::size_t col = row + 1U; col < 4U; ++col) {
        applyJacobiRotation4x4(mat, vecs, row, col);
      }
    }
  }

  std::size_t best_col = 0U;
  double best_val = mat[0][0];
  for (std::size_t col = 1U; col < 4U; ++col) {
    if (mat.at(col).at(col) > best_val) {
      best_val = mat.at(col).at(col);
      best_col = col;
    }
  }

  Quat4d quat{vecs[0].at(best_col), vecs[1].at(best_col), vecs[2].at(best_col),
              vecs[3].at(best_col)};
  if (quat[0] < 0.0) {
    for (double &comp : quat) {
      comp = -comp;
    }
  }
  const double len = std::sqrt((quat[0] * quat[0]) + (quat[1] * quat[1]) + (quat[2] * quat[2]) +
                               (quat[3] * quat[3]));
  if (len > 1e-12) {
    for (double &comp : quat) {
      comp /= len;
    }
  }
  return quat;
}

/**
 * @brief Horn's (1987) optimal rotation R(q) minimizing sum_k ||p_k - s * R(q) * t_k||^2.
 */
[[nodiscard]] Quat4d solveHornQuaternion(const std::vector<Vec3d> &observed,
                                         const std::vector<Vec3d> &matched_template) noexcept {
  Mat3d cov{};
  for (std::size_t idx = 0U; idx < observed.size(); ++idx) {
    for (std::size_t row = 0U; row < 3U; ++row) {
      for (std::size_t col = 0U; col < 3U; ++col) {
        cov.at(row).at(col) += matched_template[idx].at(row) * observed[idx].at(col);
      }
    }
  }

  const double sxx = cov[0][0];
  const double sxy = cov[0][1];
  const double sxz = cov[0][2];
  const double syx = cov[1][0];
  const double syy = cov[1][1];
  const double syz = cov[1][2];
  const double szx = cov[2][0];
  const double szy = cov[2][1];
  const double szz = cov[2][2];

  const Mat4d k_mat{{
      {sxx + syy + szz, syz - szy, szx - sxz, sxy - syx},
      {syz - szy, sxx - syy - szz, sxy + syx, szx + sxz},
      {szx - sxz, sxy + syx, -sxx + syy - szz, syz + szy},
      {sxy - syx, szx + sxz, syz + szy, -sxx - syy + szz},
  }};
  return dominantEigenvector4x4(k_mat);
}

struct CrystalTemplate {
  PTMStructureType type{PTMStructureType::Other};
  std::vector<Vec3d> points;
  std::size_t primary_shell_count{0U};
};

[[nodiscard]] CrystalTemplate normalizeTemplate(PTMStructureType type, std::vector<Vec3d> pts,
                                                std::size_t primary_shell) {
  double sum_r = 0.0;
  for (const auto &point : pts) {
    sum_r += norm3(point);
  }
  const double inv_mean = (sum_r > 1e-12) ? (static_cast<double>(pts.size()) / sum_r) : 1.0;
  for (auto &point : pts) {
    point[0] *= inv_mean;
    point[1] *= inv_mean;
    point[2] *= inv_mean;
  }
  return CrystalTemplate{
      .type = type, .points = std::move(pts), .primary_shell_count = primary_shell};
}

[[nodiscard]] const std::vector<CrystalTemplate> &canonicalTemplates() {
  static const std::vector<CrystalTemplate> K_TEMPLATES = [] {
    std::vector<CrystalTemplate> templates;

    // 1. SC (6 neighbors)
    templates.push_back(normalizeTemplate(
        PTMStructureType::SC, {{1, 0, 0}, {-1, 0, 0}, {0, 1, 0}, {0, -1, 0}, {0, 0, 1}, {0, 0, -1}},
        6U));

    // 2. FCC (12 neighbors)
    templates.push_back(normalizeTemplate(PTMStructureType::FCC,
                                          {{1, 1, 0},
                                           {1, -1, 0},
                                           {-1, 1, 0},
                                           {-1, -1, 0},
                                           {1, 0, 1},
                                           {1, 0, -1},
                                           {-1, 0, 1},
                                           {-1, 0, -1},
                                           {0, 1, 1},
                                           {0, 1, -1},
                                           {0, -1, 1},
                                           {0, -1, -1}},
                                          12U));

    // 3. HCP (12 neighbors, ideal c/a = sqrt(8/3))
    const double sqrt3 = std::sqrt(3.0);
    const double c_half = std::sqrt(2.0 / 3.0);
    templates.push_back(normalizeTemplate(PTMStructureType::HCP,
                                          {{1.0, 0.0, 0.0},
                                           {-1.0, 0.0, 0.0},
                                           {0.5, 0.5 * sqrt3, 0.0},
                                           {-0.5, 0.5 * sqrt3, 0.0},
                                           {0.5, -0.5 * sqrt3, 0.0},
                                           {-0.5, -0.5 * sqrt3, 0.0},
                                           {0.5, sqrt3 / 6.0, c_half},
                                           {-0.5, sqrt3 / 6.0, c_half},
                                           {0.0, -sqrt3 / 3.0, c_half},
                                           {0.5, sqrt3 / 6.0, -c_half},
                                           {-0.5, sqrt3 / 6.0, -c_half},
                                           {0.0, -sqrt3 / 3.0, -c_half}},
                                          12U));

    // 4. BCC (14 neighbors: 8 at 1/2<111> + 6 at <100>)
    templates.push_back(normalizeTemplate(PTMStructureType::BCC,
                                          {{0.5, 0.5, 0.5},
                                           {0.5, 0.5, -0.5},
                                           {0.5, -0.5, 0.5},
                                           {0.5, -0.5, -0.5},
                                           {-0.5, 0.5, 0.5},
                                           {-0.5, 0.5, -0.5},
                                           {-0.5, -0.5, 0.5},
                                           {-0.5, -0.5, -0.5},
                                           {1, 0, 0},
                                           {-1, 0, 0},
                                           {0, 1, 0},
                                           {0, -1, 0},
                                           {0, 0, 1},
                                           {0, 0, -1}},
                                          8U));

    // 5. ICO (12 icosahedral vertices)
    const double phi = 0.5 * (1.0 + std::sqrt(5.0));
    templates.push_back(normalizeTemplate(PTMStructureType::ICO,
                                          {{0, 1, phi},
                                           {0, -1, phi},
                                           {0, 1, -phi},
                                           {0, -1, -phi},
                                           {1, phi, 0},
                                           {-1, phi, 0},
                                           {1, -phi, 0},
                                           {-1, -phi, 0},
                                           {phi, 0, 1},
                                           {-phi, 0, 1},
                                           {phi, 0, -1},
                                           {-phi, 0, -1}},
                                          12U));

    // 6. Cubic Diamond (4 first + 12 second = 16 neighbors)
    templates.push_back(normalizeTemplate(PTMStructureType::CubicDiamond,
                                          {{0.25, 0.25, 0.25},
                                           {0.25, -0.25, -0.25},
                                           {-0.25, 0.25, -0.25},
                                           {-0.25, -0.25, 0.25},
                                           {0.5, 0.5, 0.0},
                                           {0.5, -0.5, 0.0},
                                           {-0.5, 0.5, 0.0},
                                           {-0.5, -0.5, 0.0},
                                           {0.5, 0.0, 0.5},
                                           {0.5, 0.0, -0.5},
                                           {-0.5, 0.0, 0.5},
                                           {-0.5, 0.0, -0.5},
                                           {0.0, 0.5, 0.5},
                                           {0.0, 0.5, -0.5},
                                           {0.0, -0.5, 0.5},
                                           {0.0, -0.5, -0.5}},
                                          4U));

    // 7. Hexagonal Diamond (4 first + 12 second = 16 neighbors)
    const double bond_a = std::sqrt(8.0 / 3.0);
    const double hex_c = bond_a * std::sqrt(8.0 / 3.0);
    const double s3_6 = sqrt3 / 6.0;
    const double s3_3 = sqrt3 / 3.0;
    templates.push_back(normalizeTemplate(PTMStructureType::HexDiamond,
                                          {{0.0, 0.0, 0.375 * hex_c},
                                           {0.5 * bond_a, s3_6 * bond_a, -0.125 * hex_c},
                                           {-0.5 * bond_a, s3_6 * bond_a, -0.125 * hex_c},
                                           {0.0, -s3_3 * bond_a, -0.125 * hex_c},
                                           {bond_a, 0.0, 0.0},
                                           {-bond_a, 0.0, 0.0},
                                           {0.5 * bond_a, 0.5 * sqrt3 * bond_a, 0.0},
                                           {-0.5 * bond_a, 0.5 * sqrt3 * bond_a, 0.0},
                                           {0.5 * bond_a, -0.5 * sqrt3 * bond_a, 0.0},
                                           {-0.5 * bond_a, -0.5 * sqrt3 * bond_a, 0.0},
                                           {0.5 * bond_a, s3_6 * bond_a, 0.5 * hex_c},
                                           {-0.5 * bond_a, s3_6 * bond_a, 0.5 * hex_c},
                                           {0.0, -s3_3 * bond_a, 0.5 * hex_c},
                                           {0.5 * bond_a, s3_6 * bond_a, -0.5 * hex_c},
                                           {-0.5 * bond_a, s3_6 * bond_a, -0.5 * hex_c},
                                           {0.0, -s3_3 * bond_a, -0.5 * hex_c}},
                                          4U));

    return templates;
  }();
  return K_TEMPLATES;
}

[[nodiscard]] bool isTemplateEnabled(PTMStructureType type, const PTMParams &params) noexcept {
  switch (type) {
  case PTMStructureType::FCC:
    return params.enable_fcc;
  case PTMStructureType::HCP:
    return params.enable_hcp;
  case PTMStructureType::BCC:
    return params.enable_bcc;
  case PTMStructureType::ICO:
    return params.enable_ico;
  case PTMStructureType::SC:
    return params.enable_sc;
  case PTMStructureType::CubicDiamond:
    return params.enable_cubic_diamond;
  case PTMStructureType::HexDiamond:
    return params.enable_hex_diamond;
  case PTMStructureType::Other:
    return false;
  }
  return false;
}

[[nodiscard]] Mat3d buildFrameFromPair(const Vec3d &vec_a, const Vec3d &vec_b) noexcept {
  const Vec3d axis_x = normalize3(vec_a);
  const Vec3d axis_z = normalize3(cross3(axis_x, vec_b));
  const Vec3d axis_y = cross3(axis_z, axis_x);
  return {{
      {axis_x[0], axis_y[0], axis_z[0]},
      {axis_x[1], axis_y[1], axis_z[1]},
      {axis_x[2], axis_y[2], axis_z[2]},
  }};
}

[[nodiscard]] Mat3d mulMat3Mat3T(const Mat3d &lhs, const Mat3d &rhs) noexcept {
  Mat3d out{};
  for (std::size_t row = 0U; row < 3U; ++row) {
    for (std::size_t col = 0U; col < 3U; ++col) {
      out.at(row).at(col) = (lhs.at(row)[0] * rhs.at(col)[0]) + (lhs.at(row)[1] * rhs.at(col)[1]) +
                            (lhs.at(row)[2] * rhs.at(col)[2]);
    }
  }
  return out;
}

struct TemplateFit {
  double rmsd{std::numeric_limits<double>::max()};
  double scale{1.0};
  Quat4d quat{1.0, 0.0, 0.0, 0.0};
};

[[nodiscard]] bool evaluateCandidateRotation(const std::vector<Vec3d> &obs_norm,
                                             const CrystalTemplate &tmpl, const Mat3d &rot_init,
                                             double obs_mean_r, TemplateFit &best_fit) {
  const std::size_t count = tmpl.points.size();
  std::vector<std::uint8_t> used(count, 0U);
  std::vector<Vec3d> matched_t(count);

  for (std::size_t idx = 0U; idx < count; ++idx) {
    const Vec3d inv_rot_p = mulMatTVec(rot_init, obs_norm[idx]);
    std::size_t best_t = count;
    double best_d2 = std::numeric_limits<double>::max();
    for (std::size_t t_idx = 0U; t_idx < count; ++t_idx) {
      if (used[t_idx] != 0U) {
        continue;
      }
      const double diff_x = inv_rot_p[0] - tmpl.points[t_idx][0];
      const double diff_y = inv_rot_p[1] - tmpl.points[t_idx][1];
      const double diff_z = inv_rot_p[2] - tmpl.points[t_idx][2];
      const double dist_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z);
      if (dist_sq < best_d2) {
        best_d2 = dist_sq;
        best_t = t_idx;
      }
    }
    if (best_t == count || best_d2 > 0.45) {
      return false;
    }
    used[best_t] = 1U;
    matched_t[idx] = tmpl.points[best_t];
  }

  const Quat4d quat = solveHornQuaternion(obs_norm, matched_t);
  const Mat3d rot = quatToRotMat(quat);

  double num = 0.0;
  double den = 0.0;
  for (std::size_t idx = 0U; idx < count; ++idx) {
    const Vec3d rot_t = mulMatVec(rot, matched_t[idx]);
    num += dot3(obs_norm[idx], rot_t);
    den += dot3(rot_t, rot_t);
  }
  if (den <= 1e-12 || num <= 1e-12) {
    return false;
  }
  const double rel_scale = num / den;
  const double inv_scale = 1.0 / rel_scale;

  double err_sq = 0.0;
  for (std::size_t idx = 0U; idx < count; ++idx) {
    const Vec3d rot_t = mulMatVec(rot, matched_t[idx]);
    const double diff_x = (obs_norm[idx][0] * inv_scale) - rot_t[0];
    const double diff_y = (obs_norm[idx][1] * inv_scale) - rot_t[1];
    const double diff_z = (obs_norm[idx][2] * inv_scale) - rot_t[2];
    err_sq += (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z);
  }
  const double rmsd = std::sqrt(err_sq / static_cast<double>(count));
  if (rmsd < best_fit.rmsd) {
    best_fit.rmsd = rmsd;
    best_fit.scale = obs_mean_r * rel_scale;
    best_fit.quat = quat;
    return true;
  }
  return false;
}

void tryTemplatePairSeeds(const std::vector<Vec3d> &obs_norm, const CrystalTemplate &tmpl,
                          std::size_t primary_n, std::size_t tmpl_a, std::size_t tmpl_b,
                          double mean_r, TemplateFit &best_fit) {
  const Vec3d tmpl_ua = normalize3(tmpl.points[tmpl_a]);
  const double cos_t = dot3(tmpl_ua, normalize3(tmpl.points[tmpl_b]));
  if (std::abs(cos_t) > 0.96) {
    return;
  }
  const Mat3d frame_t = buildFrameFromPair(tmpl.points[tmpl_a], tmpl.points[tmpl_b]);
  const Vec3d obs_u0 = normalize3(obs_norm[0]);
  for (std::size_t obs_j = 1U; obs_j < primary_n; ++obs_j) {
    const double cos_o = dot3(obs_u0, normalize3(obs_norm[obs_j]));
    if (std::abs(cos_o - cos_t) > 0.25) {
      continue;
    }
    const Mat3d frame_o = buildFrameFromPair(obs_norm[0], obs_norm[obs_j]);
    const Mat3d rot_init = mulMat3Mat3T(frame_o, frame_t);
    (void)evaluateCandidateRotation(obs_norm, tmpl, rot_init, mean_r, best_fit);
    if (best_fit.rmsd < 0.015) {
      return;
    }
  }
}

[[nodiscard]] TemplateFit fitTemplate(const std::vector<PtmNeighbor> &neighbors,
                                      const CrystalTemplate &tmpl, double rmsd_cutoff) {
  TemplateFit best_fit;
  const std::size_t count = tmpl.points.size();
  if (neighbors.size() < count) {
    return best_fit;
  }

  std::vector<Vec3d> obs_norm(count);
  double sum_r = 0.0;
  for (std::size_t idx = 0U; idx < count; ++idx) {
    sum_r += std::sqrt(neighbors[idx].dist_sq);
  }
  const double mean_r = sum_r / static_cast<double>(count);
  if (mean_r <= 1e-9) {
    return best_fit;
  }
  const double inv_mean = 1.0 / mean_r;
  for (std::size_t idx = 0U; idx < count; ++idx) {
    obs_norm[idx] = {neighbors[idx].vec[0] * inv_mean, neighbors[idx].vec[1] * inv_mean,
                     neighbors[idx].vec[2] * inv_mean};
  }

  const std::size_t primary_n = std::min(tmpl.primary_shell_count, count);
  std::vector<std::size_t> anchors{0U};
  if (tmpl.type == PTMStructureType::HCP) {
    anchors.push_back(6U); // Cover both basal in-plane (0) and out-of-plane (6) orbits
  } else if (tmpl.type == PTMStructureType::HexDiamond) {
    anchors.push_back(1U); // Cover both axial (0) and basal (1) tetrahedral orbits
  }

  for (const std::size_t tmpl_a : anchors) {
    for (std::size_t tmpl_b = 0U; tmpl_b < primary_n; ++tmpl_b) {
      if (tmpl_b == tmpl_a) {
        continue;
      }
      tryTemplatePairSeeds(obs_norm, tmpl, primary_n, tmpl_a, tmpl_b, mean_r, best_fit);
      if (best_fit.rmsd < 0.015) {
        return best_fit;
      }
    }
  }
  if (best_fit.rmsd > rmsd_cutoff) {
    best_fit.rmsd = std::numeric_limits<double>::max();
  }
  return best_fit;
}

[[nodiscard]] std::array<int, 3> computePtmImageRange(const core::Cell &cell) noexcept {
  if (cell.volume() <= static_cast<real_t>(1e-9)) {
    return {0, 0, 0};
  }
  const std::size_t n_atoms = cell.atomCount();
  if (n_atoms >= 128U) {
    return {0, 0, 0};
  }
  const int reps = (n_atoms < 20U) ? 2 : 1;
  return {reps, reps, reps};
}

void appendPtmImages(const math::Vector3<real_t> &base, const math::Matrix3<real_t> &lat,
                     const std::array<int, 3> &image_range, bool skip_origin,
                     std::vector<PtmNeighbor> &out) {
  for (int sh_a = -image_range[0]; sh_a <= image_range[0]; ++sh_a) {
    for (int sh_b = -image_range[1]; sh_b <= image_range[1]; ++sh_b) {
      for (int sh_c = -image_range[2]; sh_c <= image_range[2]; ++sh_c) {
        if (skip_origin && sh_a == 0 && sh_b == 0 && sh_c == 0) {
          continue;
        }
        const math::Vector3<real_t> shift = (lat[0] * static_cast<real_t>(sh_a)) +
                                            (lat[1] * static_cast<real_t>(sh_b)) +
                                            (lat[2] * static_cast<real_t>(sh_c));
        const math::Vector3<real_t> diff = base + shift;
        const auto diff_x = static_cast<double>(diff.x());
        const auto diff_y = static_cast<double>(diff.y());
        const auto diff_z = static_cast<double>(diff.z());
        out.push_back(
            PtmNeighbor{.vec = {diff_x, diff_y, diff_z},
                        .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z)});
      }
    }
  }
}

void findNearest16(const core::Cell &cell, std::size_t atom_idx,
                   const std::array<int, 3> &image_range, std::vector<PtmNeighbor> &out) {
  out.clear();
  const auto &atoms = cell.atoms();
  const auto &pos_i = atoms[atom_idx].position();
  const auto &lat = cell.latticeVectors();
  const bool has_pbc = cell.volume() > static_cast<real_t>(1e-9);
  const bool use_images =
      has_pbc && (image_range[0] > 0 || image_range[1] > 0 || image_range[2] > 0);

  for (std::size_t idx_j = 0U; idx_j < atoms.size(); ++idx_j) {
    const math::Vector3<real_t> raw = atoms[idx_j].position() - pos_i;
    if (use_images) {
      appendPtmImages(cell.minimumImage(raw), lat, image_range, idx_j == atom_idx, out);
      continue;
    }
    if (idx_j == atom_idx) {
      continue;
    }
    const math::Vector3<real_t> diff = has_pbc ? cell.minimumImage(raw) : raw;
    const auto diff_x = static_cast<double>(diff.x());
    const auto diff_y = static_cast<double>(diff.y());
    const auto diff_z = static_cast<double>(diff.z());
    out.push_back(
        PtmNeighbor{.vec = {diff_x, diff_y, diff_z},
                    .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z)});
  }

  constexpr std::size_t K_MAX = 16U;
  if (out.size() > K_MAX) {
    const auto mid = out.begin() + static_cast<std::ptrdiff_t>(K_MAX);
    std::nth_element(out.begin(), mid, out.end(),
                     [](const PtmNeighbor &lhs, const PtmNeighbor &rhs) noexcept {
                       return lhs.dist_sq < rhs.dist_sq;
                     });
    out.resize(K_MAX);
  }
  std::ranges::sort(out, [](const PtmNeighbor &lhs, const PtmNeighbor &rhs) noexcept {
    return lhs.dist_sq < rhs.dist_sq;
  });
}

} // namespace

std::array<float, 3>
PTMCalculator::computeIpfColor(const std::array<float, 4> &quat_wxyz,
                               const std::array<float, 3> &sample_axis) noexcept {
  const Quat4d quat{quat_wxyz[0], quat_wxyz[1], quat_wxyz[2], quat_wxyz[3]};
  const Mat3d rot = quatToRotMat(quat);
  const Vec3d axis = normalize3({sample_axis[0], sample_axis[1], sample_axis[2]});
  // Transform sample axis into crystal frame: h = R^T * axis
  Vec3d crys = mulMatTVec(rot, axis);
  // Fold into cubic fundamental stereographic triangle: 0 <= x <= y <= z
  std::array<double, 3> sorted{std::abs(crys[0]), std::abs(crys[1]), std::abs(crys[2])};
  std::ranges::sort(sorted);
  const double red = std::max(sorted[2] - sorted[1], 0.0);   // [001] -> Red
  const double green = std::max(sorted[1] - sorted[0], 0.0); // [101] -> Green
  const double blue = std::max(sorted[0], 0.0);              // [111] -> Blue
  const double peak = std::max({red, green, blue, 1e-6});
  return {static_cast<float>(red / peak), static_cast<float>(green / peak),
          static_cast<float>(blue / peak)};
}

void PTMCalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                   const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("PTM", calculate(dists.cell()));
}

PTMResult PTMCalculator::calculatePerAtom(const core::Cell &cell, PTMParams params) {
  const std::size_t n_atoms = cell.atomCount();
  PTMResult result;
  result.structure_types.assign(n_atoms, PTMStructureType::Other);
  result.rmsd.assign(n_atoms, std::numeric_limits<float>::infinity());
  result.orientations.assign(n_atoms, {1.0F, 0.0F, 0.0F, 0.0F});
  result.scales.assign(n_atoms, 1.0F);
  result.ipf_colors.assign(n_atoms, {0.5F, 0.5F, 0.5F});

  if (n_atoms == 0U) {
    return result;
  }

  const auto &templates = canonicalTemplates();
  const std::array<int, 3> image_range = computePtmImageRange(cell);

  tbb::parallel_for(
      tbb::blocked_range<std::size_t>(0U, n_atoms),
      [&](const tbb::blocked_range<std::size_t> &range) {
        std::vector<PtmNeighbor> scratch;
        scratch.reserve(32U);
        for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
          findNearest16(cell, idx, image_range, scratch);
          PTMStructureType best_type = PTMStructureType::Other;
          TemplateFit best_fit;
          for (const auto &tmpl : templates) {
            if (!isTemplateEnabled(tmpl.type, params)) {
              continue;
            }
            const TemplateFit fit =
                fitTemplate(scratch, tmpl, static_cast<double>(params.rmsd_cutoff));
            if (fit.rmsd < best_fit.rmsd) {
              best_fit = fit;
              best_type = tmpl.type;
            }
          }
          if (best_type != PTMStructureType::Other && best_fit.rmsd <= params.rmsd_cutoff) {
            result.structure_types[idx] = best_type;
            result.rmsd[idx] = static_cast<float>(best_fit.rmsd);
            result.scales[idx] = static_cast<float>(best_fit.scale);
            result.orientations[idx] = {
                static_cast<float>(best_fit.quat[0]), static_cast<float>(best_fit.quat[1]),
                static_cast<float>(best_fit.quat[2]), static_cast<float>(best_fit.quat[3])};
            result.ipf_colors[idx] = computeIpfColor(result.orientations[idx], params.ipf_axis);
          }
        }
      });

  return result;
}

PTMResult PTMCalculator::writeToPropertyTable(core::Cell &cell, PTMParams params) {
  auto result = calculatePerAtom(cell, params);
  const std::size_t n_atoms = cell.atomCount();
  auto &props = cell.properties();

  auto &type_col = props.addColumn("ptm.structure_type", core::PropertyType::UInt8, n_atoms);
  auto &rmsd_col = props.addColumn("ptm.rmsd", core::PropertyType::Float32, n_atoms);
  auto &quat_col = props.addColumn("ptm.orientation", core::PropertyType::Quat4f, n_atoms);
  auto &scale_col = props.addColumn("ptm.scale", core::PropertyType::Float32, n_atoms);
  auto &ipf_col = props.addColumn("ptm.ipf_color", core::PropertyType::Vec3f, n_atoms);

  const auto type_dst = type_col.asUInt8();
  const auto rmsd_dst = rmsd_col.asFloat32();
  const auto quat_dst = quat_col.asFloat32();
  const auto scale_dst = scale_col.asFloat32();
  const auto ipf_dst = ipf_col.asFloat32();

  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    type_dst[idx] = static_cast<std::uint8_t>(result.structure_types[idx]);
    rmsd_dst[idx] = result.rmsd[idx];
    scale_dst[idx] = result.scales[idx];
    for (std::size_t comp = 0U; comp < 4U; ++comp) {
      quat_dst[(idx * 4U) + comp] = result.orientations[idx].at(comp);
    }
    for (std::size_t comp = 0U; comp < 3U; ++comp) {
      ipf_dst[(idx * 3U) + comp] = result.ipf_colors[idx].at(comp);
    }
  }
  return result;
}

analysis::Histogram PTMCalculator::calculate(const core::Cell &cell, PTMParams params) {
  const auto result = calculatePerAtom(cell, params);
  analysis::Histogram hist;
  hist.title = "PTM Structure Types";
  hist.x_label = "PTMType (0=Other,1=FCC,2=HCP,3=BCC,4=ICO,5=SC,6=CubDia,7=HexDia)";
  hist.x_unit = "id";
  hist.y_label = "Count";
  hist.y_unit = "atoms";
  hist.bins.resize(8U);
  std::vector<real_t> counts(8U, static_cast<real_t>(0.0));
  for (std::size_t bin = 0U; bin < 8U; ++bin) {
    hist.bins[bin] = static_cast<real_t>(bin);
  }
  for (const auto type : result.structure_types) {
    const auto idx = static_cast<std::size_t>(type);
    if (idx < counts.size()) {
      counts[idx] += static_cast<real_t>(1.0);
    }
  }
  hist.partials["Total"] = std::move(counts);
  return hist;
}

} // namespace correlation::calculators
