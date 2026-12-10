/**
 * @file PeriodicGraphBasis.cpp
 * @brief Radial Bessel/Gaussian basis functions, cutoff envelopes, and spherical harmonics.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "math/LinearAlgebra.hpp"
#include "mlip/PeriodicGraphBuilder.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <numbers>
#include <vector>

namespace correlation::mlip {

namespace {

constexpr real_t PI_VAL = std::numbers::pi_v<real_t>;
constexpr real_t Y00 = static_cast<real_t>(0.5) * std::numbers::inv_sqrtpi_v<real_t>;

[[nodiscard]] constexpr real_t computeY0() noexcept { return Y00; }

[[nodiscard]] std::array<real_t, 3> computeY1(real_t dir_x, real_t dir_y, real_t dir_z,
                                              real_t inv_r) noexcept {
  const real_t factor_y1 =
      std::sqrt(static_cast<real_t>(3.0) / (static_cast<real_t>(4.0) * PI_VAL));
  return {
      factor_y1 * dir_y * inv_r,
      factor_y1 * dir_z * inv_r,
      factor_y1 * dir_x * inv_r,
  };
}

[[nodiscard]] std::array<real_t, 5> computeY2(real_t dir_x, real_t dir_y, real_t dir_z,
                                              real_t inv_r2) noexcept {
  const real_t factor_m21 =
      static_cast<real_t>(0.5) * std::sqrt(static_cast<real_t>(15.0) / PI_VAL);
  const real_t factor_0 = static_cast<real_t>(0.25) * std::sqrt(static_cast<real_t>(5.0) / PI_VAL);
  const real_t factor_2 = static_cast<real_t>(0.25) * std::sqrt(static_cast<real_t>(15.0) / PI_VAL);
  const real_t sq_x = dir_x * dir_x;
  const real_t sq_y = dir_y * dir_y;
  const real_t sq_z = dir_z * dir_z;
  return {
      factor_m21 * dir_x * dir_y * inv_r2,
      factor_m21 * dir_y * dir_z * inv_r2,
      factor_0 * (static_cast<real_t>(2.0) * sq_z - sq_x - sq_y) * inv_r2,
      factor_m21 * dir_x * dir_z * inv_r2,
      factor_2 * (sq_x - sq_y) * inv_r2,
  };
}

[[nodiscard]] std::array<real_t, 7> computeY3(real_t dir_x, real_t dir_y, real_t dir_z,
                                              real_t inv_r3) noexcept {
  const real_t factor_3 =
      static_cast<real_t>(0.25) *
      std::sqrt(static_cast<real_t>(35.0) / (static_cast<real_t>(2.0) * PI_VAL));
  const real_t factor_m2 =
      static_cast<real_t>(0.5) * std::sqrt(static_cast<real_t>(105.0) / PI_VAL);
  const real_t factor_1 =
      static_cast<real_t>(0.25) *
      std::sqrt(static_cast<real_t>(21.0) / (static_cast<real_t>(2.0) * PI_VAL));
  const real_t factor_0 = static_cast<real_t>(0.25) * std::sqrt(static_cast<real_t>(7.0) / PI_VAL);
  const real_t factor_2 =
      static_cast<real_t>(0.25) * std::sqrt(static_cast<real_t>(105.0) / PI_VAL);

  const real_t sq_x = dir_x * dir_x;
  const real_t sq_y = dir_y * dir_y;
  const real_t sq_z = dir_z * dir_z;
  return {
      factor_3 * dir_y * (static_cast<real_t>(3.0) * sq_x - sq_y) * inv_r3,
      factor_m2 * dir_x * dir_y * dir_z * inv_r3,
      factor_1 * dir_y * (static_cast<real_t>(4.0) * sq_z - sq_x - sq_y) * inv_r3,
      factor_0 * dir_z *
          (static_cast<real_t>(2.0) * sq_z - static_cast<real_t>(3.0) * sq_x -
           static_cast<real_t>(3.0) * sq_y) *
          inv_r3,
      factor_1 * dir_x * (static_cast<real_t>(4.0) * sq_z - sq_x - sq_y) * inv_r3,
      factor_2 * dir_z * (sq_x - sq_y) * inv_r3,
      factor_3 * dir_x * (sq_x - static_cast<real_t>(3.0) * sq_y) * inv_r3,
  };
}

[[nodiscard]] constexpr real_t computeOrbY0() noexcept { return static_cast<real_t>(1.0); }

[[nodiscard]] std::array<real_t, 3> computeOrbY1(real_t dir_x, real_t dir_y,
                                                 real_t dir_z) noexcept {
  const real_t factor_y1 = std::numbers::sqrt3_v<real_t>;
  return {factor_y1 * dir_x, factor_y1 * dir_y, factor_y1 * dir_z};
}

[[nodiscard]] std::array<real_t, 5> computeOrbY2(real_t dir_x, real_t dir_y,
                                                 real_t dir_z) noexcept {
  const real_t sqrt3 = std::numbers::sqrt3_v<real_t>;
  const real_t sqrt5 = std::sqrt(static_cast<real_t>(5.0));

  const real_t sh_2_0 = sqrt3 * dir_x * dir_z;
  const real_t sh_2_1 = sqrt3 * dir_x * dir_y;
  const real_t sq_y = dir_y * dir_y;
  const real_t sq_xz = dir_x * dir_x + dir_z * dir_z;
  const real_t sh_2_2 = sq_y - static_cast<real_t>(0.5) * sq_xz;
  const real_t sh_2_3 = sqrt3 * dir_y * dir_z;
  const real_t sh_2_4 = sqrt3 * static_cast<real_t>(0.5) * (dir_z * dir_z - dir_x * dir_x);

  return {
      sqrt5 * sh_2_0, sqrt5 * sh_2_1, sqrt5 * sh_2_2, sqrt5 * sh_2_3, sqrt5 * sh_2_4,
  };
}

[[nodiscard]] std::array<real_t, 7> computeOrbY3(real_t dir_x, real_t dir_y,
                                                 real_t dir_z) noexcept {
  const real_t sqrt3 = std::numbers::sqrt3_v<real_t>;
  const real_t sqrt7 = std::sqrt(static_cast<real_t>(7.0));

  const real_t sh_2_0 = sqrt3 * dir_x * dir_z;
  const real_t sq_y = dir_y * dir_y;
  const real_t sq_xz = dir_x * dir_x + dir_z * dir_z;
  const real_t sh_2_4 = sqrt3 * static_cast<real_t>(0.5) * (dir_z * dir_z - dir_x * dir_x);

  const real_t factor_30_36 = std::sqrt(static_cast<real_t>(5.0) / static_cast<real_t>(6.0));
  const real_t factor_31_35 = std::sqrt(static_cast<real_t>(5.0));
  const real_t factor_32_34 = std::sqrt(static_cast<real_t>(3.0) / static_cast<real_t>(8.0));

  const real_t sh_3_0 = factor_30_36 * (sh_2_0 * dir_z + sh_2_4 * dir_x);
  const real_t sh_3_1 = factor_31_35 * sh_2_0 * dir_y;
  const real_t sh_3_2 = factor_32_34 * (static_cast<real_t>(4.0) * sq_y - sq_xz) * dir_x;
  const real_t sh_3_3 = static_cast<real_t>(0.5) * dir_y *
                        (static_cast<real_t>(2.0) * sq_y - static_cast<real_t>(3.0) * sq_xz);
  const real_t sh_3_4 = factor_32_34 * (static_cast<real_t>(4.0) * sq_y - sq_xz) * dir_z;
  const real_t sh_3_5 = factor_31_35 * sh_2_4 * dir_y;
  const real_t sh_3_6 = factor_30_36 * (sh_2_4 * dir_z - sh_2_0 * dir_x);

  return {
      sqrt7 * sh_3_0, sqrt7 * sh_3_1, sqrt7 * sh_3_2, sqrt7 * sh_3_3,
      sqrt7 * sh_3_4, sqrt7 * sh_3_5, sqrt7 * sh_3_6,
  };
}

} // namespace

real_t PeriodicGraphBuilder::computeCutoffEnvelope(real_t distance, real_t cutoff_radius) noexcept {
  if (cutoff_radius <= static_cast<real_t>(0.0)) {
    return static_cast<real_t>(0.0);
  }
  const real_t scaled_distance = distance / cutoff_radius;
  if (scaled_distance >= static_cast<real_t>(1.0)) {
    return static_cast<real_t>(0.0);
  }
  if (scaled_distance <= static_cast<real_t>(0.0)) {
    return static_cast<real_t>(1.0);
  }
  // Smooth 5th-order polynomial cutoff envelope:
  // 1 - 6u^5 + 15u^4 - 10u^3
  const real_t dist_cubed = scaled_distance * scaled_distance * scaled_distance;
  const real_t dist_fourth = dist_cubed * scaled_distance;
  const real_t dist_fifth = dist_fourth * scaled_distance;
  return static_cast<real_t>(1.0) - static_cast<real_t>(6.0) * dist_fifth +
         static_cast<real_t>(15.0) * dist_fourth - static_cast<real_t>(10.0) * dist_cubed;
}

std::vector<real_t> PeriodicGraphBuilder::computeBesselBasis(real_t distance, real_t cutoff_radius,
                                                             size_t num_basis) {
  std::vector<real_t> basis(num_basis, static_cast<real_t>(0.0));
  if (num_basis == 0 || cutoff_radius <= static_cast<real_t>(0.0)) {
    return basis;
  }

  const real_t env = computeCutoffEnvelope(distance, cutoff_radius);
  if (env <= static_cast<real_t>(0.0)) {
    return basis;
  }

  const real_t norm_factor = std::sqrt(static_cast<real_t>(2.0) / cutoff_radius);

  for (size_t idx_basis = 0; idx_basis < num_basis; ++idx_basis) {
    const auto n_val = static_cast<real_t>(idx_basis + 1);
    const real_t k_n = n_val * PI_VAL / cutoff_radius;
    auto bessel_val = static_cast<real_t>(0.0);
    if (distance < static_cast<real_t>(1e-8)) {
      bessel_val = k_n;
    } else {
      bessel_val = std::sin(k_n * distance) / distance;
    }
    basis[idx_basis] = norm_factor * bessel_val * env;
  }

  return basis;
}

std::vector<real_t> PeriodicGraphBuilder::computeGaussianRBF(real_t distance,
                                                             const GaussianRBFConfig &config) {
  std::vector<real_t> basis(config.num_basis, static_cast<real_t>(0.0));
  if (config.num_basis == 0) {
    return basis;
  }
  if (config.num_basis == 1) {
    const real_t center = (config.start + config.stop) * static_cast<real_t>(0.5);
    const real_t diff = distance - center;
    basis[0] = std::exp(-diff * diff);
    return basis;
  }

  const real_t step = (config.stop - config.start) / static_cast<real_t>(config.num_basis - 1);
  const real_t gamma = static_cast<real_t>(0.5) / (step * step);

  for (size_t idx_basis = 0; idx_basis < config.num_basis; ++idx_basis) {
    const real_t center = config.start + static_cast<real_t>(idx_basis) * step;
    const real_t diff = distance - center;
    basis[idx_basis] = std::exp(-gamma * diff * diff);
  }

  return basis;
}

void PeriodicGraphBuilder::computeSphericalHarmonics(const correlation::math::Vector3<real_t> &vec,
                                                     size_t l_max, std::span<real_t> out) noexcept {
  const size_t effective_l_max = std::min(l_max, size_t{3});
  const size_t required_size = (effective_l_max + 1) * (effective_l_max + 1);
  if (out.size() < required_size) {
    return;
  }

  const real_t pos_x = vec.x();
  const real_t pos_y = vec.y();
  const real_t pos_z = vec.z();
  const real_t rad_sq = pos_x * pos_x + pos_y * pos_y + pos_z * pos_z;
  const real_t rad_dist = std::sqrt(rad_sq);

  out[0] = computeY0();

  if (rad_dist < static_cast<real_t>(1e-12)) {
    for (size_t out_idx = 1; out_idx < required_size; ++out_idx) {
      out[out_idx] = static_cast<real_t>(0.0);
    }
    return;
  }

  const real_t inv_r = static_cast<real_t>(1.0) / rad_dist;
  const real_t inv_r2 = inv_r * inv_r;

  if (effective_l_max >= 1) {
    const auto y1_vals = computeY1(pos_x, pos_y, pos_z, inv_r);
    out[1] = y1_vals[0];
    out[2] = y1_vals[1];
    out[3] = y1_vals[2];
  }

  if (effective_l_max >= 2) {
    const auto y2_vals = computeY2(pos_x, pos_y, pos_z, inv_r2);
    out[4] = y2_vals[0];
    out[5] = y2_vals[1];
    out[6] = y2_vals[2];
    out[7] = y2_vals[3];
    out[8] = y2_vals[4];
  }

  if (effective_l_max >= 3) {
    const real_t inv_r3 = inv_r2 * inv_r;
    const auto y3_vals = computeY3(pos_x, pos_y, pos_z, inv_r3);
    out[9] = y3_vals[0];
    out[10] = y3_vals[1];
    out[11] = y3_vals[2];
    out[12] = y3_vals[3];
    out[13] = y3_vals[4];
    out[14] = y3_vals[5];
    out[15] = y3_vals[6];
  }
}

std::vector<real_t>
PeriodicGraphBuilder::computeSphericalHarmonics(const correlation::math::Vector3<real_t> &vec,
                                                size_t l_max) {
  const size_t effective_l_max = std::min(l_max, size_t{3});
  const size_t required_size = (effective_l_max + 1) * (effective_l_max + 1);
  std::vector<real_t> out(required_size, static_cast<real_t>(0.0));
  computeSphericalHarmonics(vec, effective_l_max, out);
  return out;
}

void PeriodicGraphBuilder::computeOrbSphericalHarmonics(
    const correlation::math::Vector3<real_t> &unit_vec, size_t l_max,
    std::span<real_t> out) noexcept {
  const size_t effective_l_max = std::min(l_max, size_t{3});
  const size_t required_size = (effective_l_max + 1) * (effective_l_max + 1);
  if (out.size() < required_size) {
    return;
  }

  const real_t pos_x = unit_vec.x();
  const real_t pos_y = unit_vec.y();
  const real_t pos_z = unit_vec.z();
  const real_t rad_sq = pos_x * pos_x + pos_y * pos_y + pos_z * pos_z;

  out[0] = computeOrbY0();

  if (rad_sq < static_cast<real_t>(1e-12)) {
    for (size_t out_idx = 1; out_idx < required_size; ++out_idx) {
      out[out_idx] = static_cast<real_t>(0.0);
    }
    return;
  }

  const real_t inv_r = static_cast<real_t>(1.0) / std::sqrt(rad_sq);
  const real_t norm_x = pos_x * inv_r;
  const real_t norm_y = pos_y * inv_r;
  const real_t norm_z = pos_z * inv_r;

  if (effective_l_max >= 1) {
    const auto y1_vals = computeOrbY1(norm_x, norm_y, norm_z);
    out[1] = y1_vals[0];
    out[2] = y1_vals[1];
    out[3] = y1_vals[2];
  }

  if (effective_l_max >= 2) {
    const auto y2_vals = computeOrbY2(norm_x, norm_y, norm_z);
    out[4] = y2_vals[0];
    out[5] = y2_vals[1];
    out[6] = y2_vals[2];
    out[7] = y2_vals[3];
    out[8] = y2_vals[4];
  }

  if (effective_l_max >= 3) {
    const auto y3_vals = computeOrbY3(norm_x, norm_y, norm_z);
    out[9] = y3_vals[0];
    out[10] = y3_vals[1];
    out[11] = y3_vals[2];
    out[12] = y3_vals[3];
    out[13] = y3_vals[4];
    out[14] = y3_vals[5];
    out[15] = y3_vals[6];
  }
}

std::vector<real_t> PeriodicGraphBuilder::computeOrbSphericalHarmonics(
    const correlation::math::Vector3<real_t> &unit_vec, size_t l_max) {
  const size_t effective_l_max = std::min(l_max, size_t{3});
  const size_t required_size = (effective_l_max + 1) * (effective_l_max + 1);
  std::vector<real_t> out(required_size, static_cast<real_t>(0.0));
  computeOrbSphericalHarmonics(unit_vec, effective_l_max, out);
  return out;
}

real_t PeriodicGraphBuilder::computeOrbCutoffEnvelope(real_t distance,
                                                      real_t cutoff_radius) noexcept {
  if (cutoff_radius <= static_cast<real_t>(0.0) || distance >= cutoff_radius) {
    return static_cast<real_t>(0.0);
  }
  if (distance <= static_cast<real_t>(0.0)) {
    return static_cast<real_t>(1.0);
  }
  const real_t ratio_u = distance / cutoff_radius;
  const real_t ratio_u2 = ratio_u * ratio_u;
  const real_t ratio_u4 = ratio_u2 * ratio_u2;
  const real_t ratio_u5 = ratio_u4 * ratio_u;
  const real_t ratio_u6 = ratio_u5 * ratio_u;
  return static_cast<real_t>(1.0) - static_cast<real_t>(15.0) * ratio_u4 +
         static_cast<real_t>(24.0) * ratio_u5 - static_cast<real_t>(10.0) * ratio_u6;
}

std::vector<real_t> PeriodicGraphBuilder::computeOrbBesselBasis(real_t distance,
                                                                const OrbDescriptorConfig &config) {
  const size_t num_basis = config.num_rbf;
  const real_t cutoff_radius = config.r_max;
  std::vector<real_t> basis(num_basis, static_cast<real_t>(0.0));
  if (num_basis == 0 || cutoff_radius <= static_cast<real_t>(0.0)) {
    return basis;
  }

  const real_t prefactor = std::sqrt(static_cast<real_t>(2.0) / cutoff_radius);

  for (size_t idx_basis = 0; idx_basis < num_basis; ++idx_basis) {
    const auto n_val = static_cast<real_t>(idx_basis + 1);
    const real_t weight_n = n_val * PI_VAL / cutoff_radius;
    if (distance < static_cast<real_t>(1e-8)) {
      basis[idx_basis] = prefactor * weight_n;
    } else {
      basis[idx_basis] = prefactor * std::sin(weight_n * distance) / distance;
    }
  }

  return basis;
}

} // namespace correlation::mlip
