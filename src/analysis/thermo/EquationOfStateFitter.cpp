/**
 * @file EquationOfStateFitter.cpp
 * @brief Implementation of Birch-Murnaghan, Vinet, and Murnaghan EOS fitting via
 * Levenberg-Marquardt.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/EquationOfStateFitter.hpp"

#include <algorithm>
#include <array>
#include <cmath>

namespace correlation::analysis::thermo {

namespace {

constexpr double K_EV_A3_TO_GPA = 160.21766208;
constexpr double K_GPA_TO_EV_A3 = 1.0 / K_EV_A3_TO_GPA;

using Vec4 = std::array<double, 4>;
using Mat4 = std::array<std::array<double, 4>, 4>;

[[nodiscard]] double evalEos(EosModel model, double vol, const Vec4 &params) noexcept {
  const double eq_energy = params[0];
  const double eq_vol = params[1];
  const double bulk_mod = params[2]; // eV / A^3
  const double bulk_deriv = params[3];
  if (vol <= 0.0 || eq_vol <= 0.0) {
    return eq_energy;
  }
  switch (model) {
  case EosModel::BirchMurnaghan3: {
    const double eta = std::cbrt(eq_vol / vol);
    const double eta2 = eta * eta;
    const double strain = eta2 - 1.0;
    return eq_energy + (9.0 * eq_vol * bulk_mod / 16.0) * (strain * strain * strain * bulk_deriv +
                                                           strain * strain * (6.0 - 4.0 * eta2));
  }
  case EosModel::Vinet: {
    const double eta = std::cbrt(vol / eq_vol);
    const double coeff = 1.5 * (bulk_deriv - 1.0);
    if (std::abs(coeff) < 1e-8) {
      return eq_energy + 4.5 * bulk_mod * eq_vol * (eta - 1.0) * (eta - 1.0);
    }
    const double arg = coeff * (1.0 - eta);
    const double bracket = arg * std::exp(arg) - std::expm1(arg);
    return eq_energy +
           (4.0 * bulk_mod * eq_vol / ((bulk_deriv - 1.0) * (bulk_deriv - 1.0))) * bracket;
  }
  case EosModel::Murnaghan: {
    const double ratio = eq_vol / vol;
    if (std::abs(bulk_deriv) < 1e-8) {
      return eq_energy + 0.5 * bulk_mod * (vol - eq_vol) * (vol - eq_vol) / eq_vol;
    }
    if (std::abs(bulk_deriv - 1.0) < 1e-5) {
      return eq_energy + bulk_mod * (vol - eq_vol - eq_vol * std::log(vol / eq_vol));
    }
    return eq_energy +
           (bulk_mod * vol / bulk_deriv) *
               (std::pow(ratio, bulk_deriv) / (bulk_deriv - 1.0) + 1.0) -
           (bulk_mod * eq_vol / (bulk_deriv - 1.0));
  }
  }
  return eq_energy;
}

[[nodiscard]] bool solveLinear4(Mat4 mat, Vec4 rhs, Vec4 &sol) noexcept {
  for (size_t col = 0U; col < 4U; ++col) {
    size_t pivot = col;
    double best = std::abs(mat.at(col).at(col));
    for (size_t row = col + 1U; row < 4U; ++row) {
      if (std::abs(mat.at(row).at(col)) > best) {
        best = std::abs(mat.at(row).at(col));
        pivot = row;
      }
    }
    if (best < 1e-18) {
      return false;
    }
    if (pivot != col) {
      std::swap(mat.at(col), mat.at(pivot));
      std::swap(rhs.at(col), rhs.at(pivot));
    }
    const double inv_diag = 1.0 / mat.at(col).at(col);
    for (size_t row = col + 1U; row < 4U; ++row) {
      const double factor = mat.at(row).at(col) * inv_diag;
      for (size_t idx = col; idx < 4U; ++idx) {
        mat.at(row).at(idx) -= factor * mat.at(col).at(idx);
      }
      rhs.at(row) -= factor * rhs.at(col);
    }
  }
  for (int row = 3; row >= 0; --row) {
    const auto r_idx = static_cast<size_t>(row);
    double sum = rhs.at(r_idx);
    for (size_t idx = r_idx + 1U; idx < 4U; ++idx) {
      sum -= mat.at(r_idx).at(idx) * sol.at(idx);
    }
    sol.at(r_idx) = sum / mat.at(r_idx).at(r_idx);
  }
  return true;
}

[[nodiscard]] bool invertMatrix4(const Mat4 &src, Mat4 &inv) noexcept {
  for (size_t col = 0U; col < 4U; ++col) {
    Vec4 rhs{};
    rhs.at(col) = 1.0;
    Vec4 sol{};
    if (!solveLinear4(src, rhs, sol)) {
      return false;
    }
    for (size_t row = 0U; row < 4U; ++row) {
      inv.at(row).at(col) = sol.at(row);
    }
  }
  return true;
}

[[nodiscard]] Vec4 initialGuess(std::span<const VolumeEnergyPoint> pts) noexcept {
  const auto min_it = std::ranges::min_element(
      pts, [](const auto &lhs, const auto &rhs) { return lhs.energy_ev < rhs.energy_ev; });
  const double v_ref = min_it->volume_a3;
  const double e_ref = min_it->energy_ev;

  double sum2 = 0.0;
  double sum4 = 0.0;
  double sy1 = 0.0;
  double sy2 = 0.0;
  for (const auto &point : pts) {
    const double dvol = point.volume_a3 - v_ref;
    const double dener = point.energy_ev - e_ref;
    const double dvol2 = dvol * dvol;
    sum2 += dvol2;
    sum4 += dvol2 * dvol2;
    sy1 += dvol * dener;
    sy2 += dvol2 * dener;
  }
  double quad = 0.5 * (sum4 > 1e-18 ? sy2 / sum4 : 0.01);
  if (quad <= 1e-9) {
    quad = 0.01;
  }
  double eq_vol = v_ref - (sum2 > 1e-18 ? sy1 / (2.0 * quad * sum2) : 0.0);
  if (eq_vol <= 0.1 * v_ref || eq_vol >= 3.0 * v_ref) {
    eq_vol = v_ref;
  }
  const double bulk_mod = std::clamp(2.0 * quad * eq_vol, 0.02, 5.0);
  return {e_ref, eq_vol, bulk_mod, 4.0};
}

void computeJacobianNormalEq(EosModel model, std::span<const VolumeEnergyPoint> pts,
                             const Vec4 &params, Mat4 &jtj, Vec4 &jtr, double &cost) noexcept {
  jtj = {};
  jtr = {};
  cost = 0.0;
  const Vec4 eps = {1e-6, std::max(1e-6 * params[1], 1e-7), std::max(1e-6 * params[2], 1e-7), 1e-5};

  for (const auto &point : pts) {
    const double res = evalEos(model, point.volume_a3, params) - point.energy_ev;
    cost += 0.5 * res * res;
    Vec4 jac{};
    jac.at(0) = 1.0;
    for (size_t col = 1U; col < 4U; ++col) {
      Vec4 p_plus = params;
      Vec4 p_minus = params;
      p_plus.at(col) += eps.at(col);
      p_minus.at(col) -= eps.at(col);
      jac.at(col) =
          (evalEos(model, point.volume_a3, p_plus) - evalEos(model, point.volume_a3, p_minus)) /
          (2.0 * eps.at(col));
    }
    for (size_t row = 0U; row < 4U; ++row) {
      jtr.at(row) -= jac.at(row) * res;
      for (size_t col = 0U; col < 4U; ++col) {
        jtj.at(row).at(col) += jac.at(row) * jac.at(col);
      }
    }
  }
}

[[nodiscard]] double computeCost(EosModel model, std::span<const VolumeEnergyPoint> pts,
                                 const Vec4 &params) noexcept {
  double cost = 0.0;
  for (const auto &point : pts) {
    const double res = evalEos(model, point.volume_a3, params) - point.energy_ev;
    cost += 0.5 * res * res;
  }
  return cost;
}

} // namespace

double EosFitResult::evaluate(double volume_a3) const noexcept {
  return EquationOfStateFitter::evaluateModel(model, volume_a3, e0_ev, v0_a3, b0_gpa, b0_prime);
}

double EquationOfStateFitter::evaluateModel(EosModel model, double volume_a3, double e0_ev,
                                            double v0_a3, double b0_gpa, double b0_prime) noexcept {
  return evalEos(model, volume_a3, {e0_ev, v0_a3, b0_gpa * K_GPA_TO_EV_A3, b0_prime});
}

std::expected<EosFitResult, std::string>
EquationOfStateFitter::fit(std::span<const VolumeEnergyPoint> points, EosModel model) {
  if (points.size() < 5U) {
    return std::unexpected("EquationOfStateFitter: at least 5 (V, E) points are required.");
  }
  for (const auto &point : points) {
    if (!std::isfinite(point.volume_a3) || point.volume_a3 <= 0.0 ||
        !std::isfinite(point.energy_ev)) {
      return std::unexpected("EquationOfStateFitter: invalid non-finite or non-positive point.");
    }
  }

  // Shift energies by reference minimum to avoid catastrophic cancellation on large-|E0|
  // supercells.
  const auto min_e_it = std::ranges::min_element(
      points, [](const auto &lhs, const auto &rhs) { return lhs.energy_ev < rhs.energy_ev; });
  const double e_shift = min_e_it->energy_ev;
  std::vector<VolumeEnergyPoint> shifted_pts(points.begin(), points.end());
  for (auto &point : shifted_pts) {
    point.energy_ev -= e_shift;
  }

  Vec4 params = initialGuess(shifted_pts);
  double lambda = 1e-3;
  int iter = 0;
  Mat4 jtj{};
  Vec4 jtr{};
  double cost = 0.0;

  for (; iter < 200; ++iter) {
    computeJacobianNormalEq(model, shifted_pts, params, jtj, jtr, cost);
    Mat4 damped = jtj;
    for (size_t idx = 0U; idx < 4U; ++idx) {
      damped.at(idx).at(idx) += lambda * std::max(jtj.at(idx).at(idx), 1e-6);
    }
    Vec4 delta{};
    if (!solveLinear4(damped, jtr, delta)) {
      lambda *= 10.0;
      continue;
    }
    const Vec4 cand = {params[0] + delta[0], params[1] + delta[1], params[2] + delta[2],
                       params[3] + delta[3]};
    if (cand[1] <= 0.0 || cand[2] <= 0.0 || cand[3] < 0.1 || cand[3] > 20.0) {
      lambda *= 10.0;
      continue;
    }
    const double cand_cost = computeCost(model, shifted_pts, cand);
    if (cand_cost < cost) {
      const double rel_step = std::abs(delta[1]) / std::max(params[1], 1e-9) +
                              std::abs(delta[2]) / std::max(params[2], 1e-9) + std::abs(delta[3]);
      params = cand;
      cost = cand_cost;
      lambda = std::max(lambda * 0.3, 1e-12);
      if (rel_step < 1e-10) {
        break;
      }
    } else {
      lambda = std::min(lambda * 5.0, 1e12);
    }
  }

  computeJacobianNormalEq(model, shifted_pts, params, jtj, jtr, cost);
  const auto dof = static_cast<double>(shifted_pts.size() - 4U);
  const double variance = (2.0 * cost) / dof;

  EosFitResult res{};
  res.model = model;
  res.e0_ev = params[0] + e_shift;
  res.v0_a3 = params[1];
  res.b0_gpa = params[2] * K_EV_A3_TO_GPA;
  res.b0_prime = params[3];
  res.residual_rms_ev = std::sqrt((2.0 * cost) / static_cast<double>(points.size()));
  res.iterations = iter;

  Mat4 cov{};
  if (invertMatrix4(jtj, cov)) {
    res.e0_stderr_ev = std::sqrt(std::max(0.0, cov[0][0] * variance));
    res.v0_stderr_a3 = std::sqrt(std::max(0.0, cov[1][1] * variance));
    res.b0_stderr_gpa = std::sqrt(std::max(0.0, cov[2][2] * variance)) * K_EV_A3_TO_GPA;
    res.b0p_stderr = std::sqrt(std::max(0.0, cov[3][3] * variance));
    res.ill_conditioned = (res.b0p_stderr > 2.0 || res.b0_stderr_gpa > 0.25 * res.b0_gpa);
  } else {
    res.ill_conditioned = true;
  }
  return res;
}

} // namespace correlation::analysis::thermo
