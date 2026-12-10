/**
 * @file SteinhardtHarmonics.cpp
 * @brief Cartesian spherical harmonics (Y_4^m, Y_6^m), Wigner 3j contraction tables, and
 * Lechner-Dellago averaged invariants for SteinhardtCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/detail/SteinhardtInternal.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/SpecialFunctions.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace steinhardt_detail {

namespace {

struct WignerEntry {
  uint8_t idx_one;
  uint8_t idx_two;
  uint8_t idx_three;
  real_t w3j;
};

struct Wigner4Table {
  std::vector<WignerEntry> entries;
  Wigner4Table() {
    for (int m_one = -4; m_one <= 4; ++m_one) {
      for (int m_two = -4; m_two <= 4; ++m_two) {
        int const m_three = -(m_one + m_two);
        if (m_three >= -4 && m_three <= 4) {
          const real_t val = SteinhardtCalculator::wigner3j({
              .j_one = 4,
              .j_two = 4,
              .j_three = 4,
              .m_one = m_one,
              .m_two = m_two,
              .m_three = m_three,
          });
          if (val != static_cast<real_t>(0.0)) {
            entries.push_back(WignerEntry{
                .idx_one = static_cast<uint8_t>(m_one + 4),
                .idx_two = static_cast<uint8_t>(m_two + 4),
                .idx_three = static_cast<uint8_t>(m_three + 4),
                .w3j = val,
            });
          }
        }
      }
    }
  }
};

struct Wigner6Table {
  std::vector<WignerEntry> entries;
  Wigner6Table() {
    for (int m_one = -6; m_one <= 6; ++m_one) {
      for (int m_two = -6; m_two <= 6; ++m_two) {
        int const m_three = -(m_one + m_two);
        if (m_three >= -6 && m_three <= 6) {
          const real_t val = SteinhardtCalculator::wigner3j({
              .j_one = 6,
              .j_two = 6,
              .j_three = 6,
              .m_one = m_one,
              .m_two = m_two,
              .m_three = m_three,
          });
          if (val != static_cast<real_t>(0.0)) {
            entries.push_back(WignerEntry{
                .idx_one = static_cast<uint8_t>(m_one + 6),
                .idx_two = static_cast<uint8_t>(m_two + 6),
                .idx_three = static_cast<uint8_t>(m_three + 6),
                .w3j = val,
            });
          }
        }
      }
    }
  }
};

real_t computeW4(const std::array<std::complex<real_t>, 9> &q4m) {
  static const Wigner4Table WIGNER4;
  auto w4_val = static_cast<real_t>(0.0);
  for (const auto &entry : WIGNER4.entries) {
    const auto prod = q4m.at(entry.idx_one) * q4m.at(entry.idx_two) * q4m.at(entry.idx_three);
    w4_val += entry.w3j * prod.real();
  }
  return w4_val;
}

real_t computeW6(const std::array<std::complex<real_t>, 13> &q6m) {
  static const Wigner6Table WIGNER6;
  auto w6_val = static_cast<real_t>(0.0);
  for (const auto &entry : WIGNER6.entries) {
    const auto prod = q6m.at(entry.idx_one) * q6m.at(entry.idx_two) * q6m.at(entry.idx_three);
    w6_val += entry.w3j * prod.real();
  }
  return w6_val;
}

} // namespace

AtomHarmonicVectors computeHarmonicVectors(size_t atom_idx,
                                           const correlation::core::NeighborGraph &neighbor_graph) {
  const auto &atom_neighbors = neighbor_graph.getNeighbors(atom_idx);
  size_t const num_neighbors = atom_neighbors.size();
  if (num_neighbors < 2) {
    return {};
  }

  AtomHarmonicVectors vecs;
  size_t valid_neighbors = 0;

  for (const auto &neighbor : atom_neighbors) {
    correlation::math::Vector3<real_t> const r_ij = neighbor.r_ij;
    real_t const distance = neighbor.distance;
    if (distance <= static_cast<real_t>(1e-12)) {
      continue;
    }
    ++valid_neighbors;

    // Pure Cartesian Y_4^m and Y_6^m evaluation via unit vector (unit_x, unit_y, unit_z) and powers
    // of xy1 = (unit_x + i*unit_y) = sin(theta)*exp(i*phi) — eliminates all trig/polar calls.
    const real_t inv_dist = static_cast<real_t>(1.0) / distance;
    const real_t unit_x = r_ij.x() * inv_dist;
    const real_t unit_y = r_ij.y() * inv_dist;
    const real_t unit_z = r_ij.z() * inv_dist;
    const real_t uz2 = unit_z * unit_z;
    const real_t uz4 = uz2 * uz2;
    const real_t uz6 = uz4 * uz2;

    const std::complex<real_t> xy1(unit_x, unit_y);
    const std::complex<real_t> xy2 = xy1 * xy1;
    const std::complex<real_t> xy3 = xy2 * xy1;
    const std::complex<real_t> xy4 = xy2 * xy2;
    const std::complex<real_t> xy5 = xy4 * xy1;
    const std::complex<real_t> xy6 = xy3 * xy3;

    // l = 4 Cartesian spherical harmonics (positive sphLegendre convention)
    constexpr auto C40 = static_cast<real_t>(0.10578554691520431);
    constexpr auto C41 = static_cast<real_t>(0.47308734787878004);
    constexpr auto C42 = static_cast<real_t>(0.33452327177864455);
    constexpr auto C43 = static_cast<real_t>(1.2516714708983523);
    constexpr auto C44 = static_cast<real_t>(0.44253269244498267);

    vecs.q4m[4] += C40 * (static_cast<real_t>(35.0) * uz4 - static_cast<real_t>(30.0) * uz2 +
                          static_cast<real_t>(3.0));
    const auto y41 =
        (C41 * unit_z * (static_cast<real_t>(7.0) * uz2 - static_cast<real_t>(3.0))) * xy1;
    const auto y42 = (C42 * (static_cast<real_t>(7.0) * uz2 - static_cast<real_t>(1.0))) * xy2;
    const auto y43 = (C43 * unit_z) * xy3;
    const auto y44 = C44 * xy4;
    vecs.q4m[5] += y41;
    vecs.q4m[3] -= std::conj(y41);
    vecs.q4m[6] += y42;
    vecs.q4m[2] += std::conj(y42);
    vecs.q4m[7] += y43;
    vecs.q4m[1] -= std::conj(y43);
    vecs.q4m[8] += y44;
    vecs.q4m[0] += std::conj(y44);

    // l = 6 Cartesian spherical harmonics
    constexpr auto C60 = static_cast<real_t>(0.063569202267628425);
    constexpr auto C61 = static_cast<real_t>(0.41197551630114077);
    constexpr auto C62 = static_cast<real_t>(0.32569524293385782);
    constexpr auto C63 = static_cast<real_t>(0.65139048586771575);
    constexpr auto C64 = static_cast<real_t>(0.35678126285399797);
    constexpr auto C65 = static_cast<real_t>(1.6734524581000978);
    constexpr auto C66 = static_cast<real_t>(0.48308411358006625);

    vecs.q6m[6] += C60 * (static_cast<real_t>(231.0) * uz6 - static_cast<real_t>(315.0) * uz4 +
                          static_cast<real_t>(105.0) * uz2 - static_cast<real_t>(5.0));
    const auto y61 = (C61 * unit_z *
                      (static_cast<real_t>(33.0) * uz4 - static_cast<real_t>(30.0) * uz2 +
                       static_cast<real_t>(5.0))) *
                     xy1;
    const auto y62 = (C62 * (static_cast<real_t>(33.0) * uz4 - static_cast<real_t>(18.0) * uz2 +
                             static_cast<real_t>(1.0))) *
                     xy2;
    const auto y63 =
        (C63 * unit_z * (static_cast<real_t>(11.0) * uz2 - static_cast<real_t>(3.0))) * xy3;
    const auto y64 = (C64 * (static_cast<real_t>(11.0) * uz2 - static_cast<real_t>(1.0))) * xy4;
    const auto y65 = (C65 * unit_z) * xy5;
    const auto y66 = C66 * xy6;
    vecs.q6m[7] += y61;
    vecs.q6m[5] -= std::conj(y61);
    vecs.q6m[8] += y62;
    vecs.q6m[4] += std::conj(y62);
    vecs.q6m[9] += y63;
    vecs.q6m[3] -= std::conj(y63);
    vecs.q6m[10] += y64;
    vecs.q6m[2] += std::conj(y64);
    vecs.q6m[11] += y65;
    vecs.q6m[1] -= std::conj(y65);
    vecs.q6m[12] += y66;
    vecs.q6m[0] += std::conj(y66);
  }

  if (valid_neighbors < 2) {
    return {};
  }
  vecs.has_neighbors = true;

  const auto inv_valid = static_cast<real_t>(1.0) / static_cast<real_t>(valid_neighbors);
  for (auto &val : vecs.q4m) {
    val *= inv_valid;
  }
  for (auto &val : vecs.q6m) {
    val *= inv_valid;
  }
  return vecs;
}

SteinhardtCalculator::SingleAtomSteinhardt
computeSingleAtomInvariants(const AtomHarmonicVectors &vecs, GlobalSteinhardtFactors factors) {
  if (!vecs.has_neighbors) {
    return {};
  }

  auto sum_sq_4 = static_cast<real_t>(0.0);
  for (const auto &val : vecs.q4m) {
    sum_sq_4 += std::norm(val);
  }
  const real_t sqrt_sq_4 = std::sqrt(sum_sq_4);
  real_t const q4_val = factors.global_q4_factor * sqrt_sq_4;

  auto sum_sq_6 = static_cast<real_t>(0.0);
  for (const auto &val : vecs.q6m) {
    sum_sq_6 += std::norm(val);
  }
  const real_t sqrt_sq_6 = std::sqrt(sum_sq_6);
  real_t const q6_val = factors.global_q6_factor * sqrt_sq_6;

  real_t const w4_val = computeW4(vecs.q4m);
  auto w4_hat_val = static_cast<real_t>(0.0);
  if (sum_sq_4 > static_cast<real_t>(1e-12)) {
    w4_hat_val = w4_val / (sum_sq_4 * sqrt_sq_4);
  }

  real_t const w6_val = computeW6(vecs.q6m);
  auto w6_hat_val = static_cast<real_t>(0.0);
  if (sum_sq_6 > static_cast<real_t>(1e-12)) {
    w6_hat_val = w6_val / (sum_sq_6 * sqrt_sq_6);
  }

  return {
      .Q4 = q4_val,
      .Q6 = q6_val,
      .W4_hat = w4_hat_val,
      .W6_hat = w6_hat_val,
      .Q4_bar = static_cast<real_t>(0.0),
      .Q6_bar = static_cast<real_t>(0.0),
  };
}

std::pair<real_t, real_t> computeLechnerDellagoAveraged(
    size_t atom_idx, const correlation::core::NeighborGraph &neighbor_graph,
    const std::vector<AtomHarmonicVectors> &all_vecs, GlobalSteinhardtFactors factors) {
  const auto &atom_neighbors = neighbor_graph.getNeighbors(atom_idx);
  if (atom_neighbors.size() < 2 || !all_vecs[atom_idx].has_neighbors) {
    return {static_cast<real_t>(0.0), static_cast<real_t>(0.0)};
  }

  std::array<std::complex<real_t>, 9> q4m_bar{};
  std::array<std::complex<real_t>, 13> q6m_bar{};

  for (size_t m_idx = 0; m_idx < 9; ++m_idx) {
    q4m_bar.at(m_idx) = all_vecs[atom_idx].q4m.at(m_idx);
  }
  for (size_t m_idx = 0; m_idx < 13; ++m_idx) {
    q6m_bar.at(m_idx) = all_vecs[atom_idx].q6m.at(m_idx);
  }

  size_t valid_count = 1;
  for (const auto &neighbor : atom_neighbors) {
    size_t const neighbor_idx = neighbor.index;
    if (neighbor_idx >= all_vecs.size() || !all_vecs[neighbor_idx].has_neighbors) {
      continue;
    }
    ++valid_count;
    for (size_t m_idx = 0; m_idx < 9; ++m_idx) {
      q4m_bar.at(m_idx) += all_vecs[neighbor_idx].q4m.at(m_idx);
    }
    for (size_t m_idx = 0; m_idx < 13; ++m_idx) {
      q6m_bar.at(m_idx) += all_vecs[neighbor_idx].q6m.at(m_idx);
    }
  }

  real_t const inv_count = static_cast<real_t>(1.0) / static_cast<real_t>(valid_count);

  auto sum_sq_4_bar = static_cast<real_t>(0.0);
  for (size_t m_idx = 0; m_idx < 9; ++m_idx) {
    q4m_bar.at(m_idx) *= inv_count;
    sum_sq_4_bar += std::norm(q4m_bar.at(m_idx));
  }
  real_t const q4_bar = factors.global_q4_factor * std::sqrt(sum_sq_4_bar);

  auto sum_sq_6_bar = static_cast<real_t>(0.0);
  for (size_t m_idx = 0; m_idx < 13; ++m_idx) {
    q6m_bar.at(m_idx) *= inv_count;
    sum_sq_6_bar += std::norm(q6m_bar.at(m_idx));
  }
  real_t const q6_bar = factors.global_q6_factor * std::sqrt(sum_sq_6_bar);

  return {q4_bar, q6_bar};
}

} // namespace steinhardt_detail

std::complex<real_t> SteinhardtCalculator::sphericalHarmonic(int degree, int order,
                                                             SphericalAngles angles) {
  if (order >= 0) {
    real_t const p_lm = correlation::math::sphLegendre(
        {
            .degree = degree,
            .order = order,
        },
        angles.theta);
    return p_lm * std::polar(static_cast<real_t>(1.0), static_cast<real_t>(order) * angles.phi);
  } // For negative m: Y_l^{-m} = (-1)^m (Y_l^m)*
  int const abs_m = -order;
  real_t const p_lm = correlation::math::sphLegendre(
      {
          .degree = degree,
          .order = abs_m,
      },
      angles.theta);
  std::complex<real_t> const y_l_m =
      p_lm * std::polar(static_cast<real_t>(1.0), static_cast<real_t>(abs_m) * angles.phi);
  std::complex<real_t> y_l_minus_m = std::conj(y_l_m);
  if (abs_m % 2 != 0) {
    y_l_minus_m = -y_l_minus_m;
  }
  return y_l_minus_m;
}

real_t SteinhardtCalculator::wigner3j(Wigner3jParams params) {
  int const j_one = params.j_one;
  int const j_two = params.j_two;
  int const j_three = params.j_three;
  int const m_one = params.m_one;
  int const m_two = params.m_two;
  int const m_three = params.m_three;

  if (m_one + m_two + m_three != 0) {
    return 0.0;
  }
  if (j_three < std::abs(j_one - j_two) || j_three > j_one + j_two) {
    return 0.0;
  }
  if (j_one < 0 || j_two < 0 || j_three < 0 || std::abs(m_one) > j_one || std::abs(m_two) > j_two ||
      std::abs(m_three) > j_three) {
    return 0.0;
  }

  const auto fact_d = [](int n_val) noexcept -> double {
    return std::tgamma(static_cast<double>(n_val + 1));
  };

  const double delta =
      std::sqrt(fact_d(j_one + j_two - j_three) * fact_d(j_one - j_two + j_three) *
                fact_d(-j_one + j_two + j_three) / fact_d(j_one + j_two + j_three + 1));

  const double comp =
      std::sqrt(fact_d(j_one - m_one) * fact_d(j_one + m_one) * fact_d(j_two - m_two) *
                fact_d(j_two + m_two) * fact_d(j_three - m_three) * fact_d(j_three + m_three));

  const double phase1 = ((j_one - j_two - m_three) % 2 != 0) ? -1.0 : 1.0;

  int const k_min = std::max({0, j_two - j_three - m_one, j_one - j_three + m_two});
  int const k_max = std::min({j_one + j_two - j_three, j_one - m_one, j_two + m_two});

  double sum = 0.0;
  for (int k = k_min; k <= k_max; ++k) {
    const double k_phase = (k % 2 != 0) ? -1.0 : 1.0;
    const double denom = fact_d(k) * fact_d(j_one + j_two - j_three - k) *
                         fact_d(j_one - m_one - k) * fact_d(j_two + m_two - k) *
                         fact_d(j_three - j_two + m_one + k) * fact_d(j_three - j_one - m_two + k);
    sum += k_phase / denom;
  }

  return static_cast<real_t>(phase1 * delta * comp * sum);
}

} // namespace correlation::calculators
