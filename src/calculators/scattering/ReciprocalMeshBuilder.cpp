/**
 * @file ReciprocalMeshBuilder.cpp
 * @brief Reciprocal lattice basis, Friedel-reduced Q-vector meshes, Fibonacci shell stratification,
 * and species partial tables for StructureFactorCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/scattering/detail/StructureFactorInternal.hpp"
#include "math/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <string>
#include <unordered_set>
#include <vector>

namespace correlation::calculators::sq_detail {

namespace {

constexpr size_t K_STRATIFIED_QVECTORS_PER_BIN = 512;

[[nodiscard]] double computeDeterministicCellPhase(const correlation::core::Cell &cell) noexcept {
  const auto &atoms = cell.atoms();
  if (atoms.empty()) {
    return 0.0;
  }
  const auto &pos0 = atoms.front().position();
  const auto &pos_last = atoms.back().position();
  const double mix =
      static_cast<double>(pos0.x()) * 12.9898 + static_cast<double>(pos0.y()) * 78.233 +
      static_cast<double>(pos0.z()) * 37.719 + static_cast<double>(pos_last.x()) * 45.164;
  const double frac = std::abs(std::sin(mix) * 43758.5453);
  return (frac - std::floor(frac)) * correlation::math::TWO_PI;
}

[[nodiscard]] bool isFriedelHalfSpace(int h_idx, int k_idx, int l_idx) noexcept {
  return (h_idx > 0) || (h_idx == 0 && k_idx > 0) || (h_idx == 0 && k_idx == 0 && l_idx > 0);
}

[[nodiscard]] uint64_t packMillerKey(int h_idx, int k_idx, int l_idx) noexcept {
  constexpr int64_t BIAS = 1048576;
  const auto h_u = static_cast<uint64_t>(static_cast<int64_t>(h_idx) + BIAS) & 0x1FFFFFULL;
  const auto k_u = static_cast<uint64_t>(static_cast<int64_t>(k_idx) + BIAS) & 0x1FFFFFULL;
  const auto l_u = static_cast<uint64_t>(static_cast<int64_t>(l_idx) + BIAS) & 0x1FFFFFULL;
  return (h_u << 42U) | (k_u << 21U) | l_u;
}

struct FibonacciShellParams {
  double phi_offset;
  double q_lo;
  double q_hi;
  real_t q_exact_max;
  double q_max_d;
};

[[nodiscard]] bool trySampleFibonacciMiller(size_t sample_idx, const FibonacciShellParams &params,
                                            const correlation::math::Matrix3<real_t> &lattice,
                                            const ReciprocalBasis &full_basis,
                                            QVector &out_vec) noexcept {
  constexpr double GOLDEN_ANGLE = 2.39996322972865332; // pi * (3 - sqrt(5))
  constexpr double PLASTIC_INV = 0.75487766624669276;  // 1 / plastic constant (decouples q from θ)
  const double inv_two_pi = 1.0 / correlation::math::TWO_PI;
  const double frac =
      (static_cast<double>(sample_idx) + 0.5) / static_cast<double>(K_STRATIFIED_QVECTORS_PER_BIN);
  const double cos_theta = frac;
  const double sin_theta = std::sqrt(std::max(0.0, 1.0 - cos_theta * cos_theta));
  const double phi = params.phi_offset + static_cast<double>(sample_idx) * GOLDEN_ANGLE;
  const double q_frac = std::fmod(0.5 + static_cast<double>(sample_idx) * PLASTIC_INV, 1.0);
  const double q_target = params.q_lo + q_frac * (params.q_hi - params.q_lo);

  const double qx_t = q_target * sin_theta * std::cos(phi);
  const double qy_t = q_target * sin_theta * std::sin(phi);
  const double qz_t = q_target * cos_theta;

  int h_idx = static_cast<int>(std::llround((static_cast<double>(lattice[0].x()) * qx_t +
                                             static_cast<double>(lattice[0].y()) * qy_t +
                                             static_cast<double>(lattice[0].z()) * qz_t) *
                                            inv_two_pi));
  int k_idx = static_cast<int>(std::llround((static_cast<double>(lattice[1].x()) * qx_t +
                                             static_cast<double>(lattice[1].y()) * qy_t +
                                             static_cast<double>(lattice[1].z()) * qz_t) *
                                            inv_two_pi));
  int l_idx = static_cast<int>(std::llround((static_cast<double>(lattice[2].x()) * qx_t +
                                             static_cast<double>(lattice[2].y()) * qy_t +
                                             static_cast<double>(lattice[2].z()) * qz_t) *
                                            inv_two_pi));

  if (h_idx == 0 && k_idx == 0 && l_idx == 0) {
    return false;
  }
  if (!isFriedelHalfSpace(h_idx, k_idx, l_idx)) {
    h_idx = -h_idx;
    k_idx = -k_idx;
    l_idx = -l_idx;
  }
  if (std::abs(h_idx) > full_basis.hmax || std::abs(k_idx) > full_basis.kmax ||
      std::abs(l_idx) > full_basis.lmax) {
    return false;
  }

  const real_t q_x = static_cast<real_t>(h_idx) * full_basis.b1.x +
                     static_cast<real_t>(k_idx) * full_basis.b2.x +
                     static_cast<real_t>(l_idx) * full_basis.b3.x;
  const real_t q_y = static_cast<real_t>(h_idx) * full_basis.b1.y +
                     static_cast<real_t>(k_idx) * full_basis.b2.y +
                     static_cast<real_t>(l_idx) * full_basis.b3.y;
  const real_t q_z = static_cast<real_t>(h_idx) * full_basis.b1.z +
                     static_cast<real_t>(k_idx) * full_basis.b2.z +
                     static_cast<real_t>(l_idx) * full_basis.b3.z;
  const real_t qmag = std::sqrt(q_x * q_x + q_y * q_y + q_z * q_z);
  const auto qmag_d = static_cast<double>(qmag);
  if (qmag <= params.q_exact_max || qmag_d > params.q_max_d || qmag_d < params.q_lo ||
      qmag_d >= params.q_hi) {
    return false;
  }

  out_vec = {.h = h_idx, .k = k_idx, .l = l_idx, .qmag = qmag};
  return true;
}

} // namespace

ReciprocalBasis computeReciprocalBasis(const correlation::core::Cell &cell, real_t q_max) {
  const auto &inv = cell.inverseLatticeVectors();
  const auto two_pi_val = static_cast<real_t>(correlation::math::TWO_PI);
  const real_t bx_x = two_pi_val * inv(0, 0);
  const real_t bx_y = two_pi_val * inv(0, 1);
  const real_t bx_z = two_pi_val * inv(0, 2);
  const real_t by_x = two_pi_val * inv(1, 0);
  const real_t by_y = two_pi_val * inv(1, 1);
  const real_t by_z = two_pi_val * inv(1, 2);
  const real_t bz_x = two_pi_val * inv(2, 0);
  const real_t bz_y = two_pi_val * inv(2, 1);
  const real_t bz_z = two_pi_val * inv(2, 2);

  const auto &lattice = cell.latticeVectors();
  const real_t a_norm = correlation::math::norm(lattice[0]);
  const real_t b_norm = correlation::math::norm(lattice[1]);
  const real_t c_norm = correlation::math::norm(lattice[2]);

  // Exact Miller-index bounding box for arbitrary triclinic/hexagonal cells:
  // |h| = |a . q| / (2*pi) <= |a| * q_max / (2*pi)
  const int hmax = (a_norm > static_cast<real_t>(1e-10))
                       ? static_cast<int>(std::ceil(q_max * a_norm / two_pi_val))
                       : 0;
  const int kmax = (b_norm > static_cast<real_t>(1e-10))
                       ? static_cast<int>(std::ceil(q_max * b_norm / two_pi_val))
                       : 0;
  const int lmax = (c_norm > static_cast<real_t>(1e-10))
                       ? static_cast<int>(std::ceil(q_max * c_norm / two_pi_val))
                       : 0;

  return ReciprocalBasis{
      .b1 = {.x = bx_x, .y = bx_y, .z = bx_z},
      .b2 = {.x = by_x, .y = by_y, .z = by_z},
      .b3 = {.x = bz_x, .y = bz_y, .z = bz_z},
      .hmax = hmax,
      .kmax = kmax,
      .lmax = lmax,
  };
}

real_t computeDirectQCutoff(real_t cell_volume, real_t q_max, real_t q_bin_width) noexcept {
  const double vol = std::abs(static_cast<double>(cell_volume));
  const auto q_max_d = static_cast<double>(q_max);
  if (vol <= 1e-12 || q_max_d <= 0.0) {
    return q_max;
  }
  const double twelve_pi_sq = 12.0 * correlation::math::PI * correlation::math::PI;
  const double est_half_vectors = (vol * q_max_d * q_max_d * q_max_d) / twelve_pi_sq;
  if (est_half_vectors <= static_cast<double>(K_MAX_DIRECT_QVECTORS)) {
    return q_max;
  }
  const double q_switch =
      std::cbrt((twelve_pi_sq * static_cast<double>(K_MAX_DIRECT_QVECTORS)) / vol);
  return std::clamp(static_cast<real_t>(q_switch), q_bin_width, q_max);
}

std::vector<QVector> generateQVectors(const ReciprocalBasis &basis, real_t q_max) {
  std::vector<QVector> q_vectors;
  const size_t box_est = static_cast<size_t>(2 * basis.hmax + 1) *
                         static_cast<size_t>(2 * basis.kmax + 1) *
                         static_cast<size_t>(2 * basis.lmax + 1) / 2;
  q_vectors.reserve(std::min<size_t>(box_est, K_MAX_DIRECT_QVECTORS * 2 + 4096));

  const real_t q_max_sq = q_max * q_max;
  for (int h_idx = 0; h_idx <= basis.hmax; ++h_idx) {
    for (int k_idx = -basis.kmax; k_idx <= basis.kmax; ++k_idx) {
      for (int l_idx = -basis.lmax; l_idx <= basis.lmax; ++l_idx) {
        if (!isFriedelHalfSpace(h_idx, k_idx, l_idx)) {
          continue;
        }
        const real_t q_x = static_cast<real_t>(h_idx) * basis.b1.x +
                           static_cast<real_t>(k_idx) * basis.b2.x +
                           static_cast<real_t>(l_idx) * basis.b3.x;
        const real_t q_y = static_cast<real_t>(h_idx) * basis.b1.y +
                           static_cast<real_t>(k_idx) * basis.b2.y +
                           static_cast<real_t>(l_idx) * basis.b3.y;
        const real_t q_z = static_cast<real_t>(h_idx) * basis.b1.z +
                           static_cast<real_t>(k_idx) * basis.b2.z +
                           static_cast<real_t>(l_idx) * basis.b3.z;
        const real_t qmag_sq = q_x * q_x + q_y * q_y + q_z * q_z;
        if (qmag_sq <= q_max_sq) {
          q_vectors.push_back({
              .h = h_idx,
              .k = k_idx,
              .l = l_idx,
              .qmag = std::sqrt(qmag_sq),
          });
        }
      }
    }
  }
  return q_vectors;
}

std::vector<QVector> generateStratifiedQVectors(const correlation::core::Cell &cell,
                                                const ReciprocalBasis &full_basis,
                                                real_t q_exact_max, QBinning binning) {
  const ReciprocalBasis low_basis = computeReciprocalBasis(cell, q_exact_max);
  std::vector<QVector> q_vectors = generateQVectors(low_basis, q_exact_max);

  const auto start_bin = static_cast<size_t>(std::floor(q_exact_max / binning.width));
  if (start_bin >= binning.num_bins) {
    return q_vectors;
  }

  const double q_max_d = static_cast<double>(binning.num_bins) * static_cast<double>(binning.width);
  const double cell_phase = computeDeterministicCellPhase(cell);
  const auto &lattice = cell.latticeVectors();
  q_vectors.reserve(q_vectors.size() +
                    (binning.num_bins - start_bin) * K_STRATIFIED_QVECTORS_PER_BIN);

  std::unordered_set<uint64_t> seen_keys;
  seen_keys.reserve((binning.num_bins - start_bin) * K_STRATIFIED_QVECTORS_PER_BIN);

  for (size_t bin_idx = start_bin; bin_idx < binning.num_bins; ++bin_idx) {
    const double q_lo = static_cast<double>(bin_idx) * static_cast<double>(binning.width);
    const FibonacciShellParams shell_params{
        .phi_offset = cell_phase + static_cast<double>(bin_idx) * 1.6180339887498948,
        .q_lo = q_lo,
        .q_hi = q_lo + static_cast<double>(binning.width),
        .q_exact_max = q_exact_max,
        .q_max_d = q_max_d,
    };

    for (size_t s_idx = 0; s_idx < K_STRATIFIED_QVECTORS_PER_BIN; ++s_idx) {
      QVector cand{};
      if (!trySampleFibonacciMiller(s_idx, shell_params, lattice, full_basis, cand)) {
        continue;
      }
      const uint64_t key = packMillerKey(cand.h, cand.k, cand.l);
      if (!seen_keys.insert(key).second) {
        continue;
      }
      q_vectors.push_back(cand);
    }
  }
  return q_vectors;
}

void buildTypeBlocks(const std::vector<correlation::core::Atom> &atoms,
                     std::vector<TypeBlock> &type_blocks, std::vector<real_t> &x_s,
                     std::vector<real_t> &y_s, std::vector<real_t> &z_s) {
  std::map<std::string, std::vector<size_t>> indices_by_type;
  for (size_t j = 0; j < atoms.size(); ++j) {
    indices_by_type[atoms[j].element().symbol].push_back(j);
  }

  type_blocks.reserve(indices_by_type.size());
  const size_t num_atoms = atoms.size();
  x_s.resize(num_atoms);
  y_s.resize(num_atoms);
  z_s.resize(num_atoms);

  size_t flat_offset = 0;
  for (const auto &[sym, idxs] : indices_by_type) {
    TypeBlock t_b;
    t_b.symbol = sym;
    t_b.offset = flat_offset;
    t_b.count = idxs.size();
    for (size_t j = 0; j < idxs.size(); ++j) {
      const auto &pos = atoms[idxs[j]].position();
      x_s[flat_offset + j] = pos.x();
      y_s[flat_offset + j] = pos.y();
      z_s[flat_offset + j] = pos.z();
    }
    flat_offset += idxs.size();
    type_blocks.push_back(t_b);
  }
}

std::vector<PartialInfo> buildPartialsInfo(const std::vector<TypeBlock> &type_blocks,
                                           const std::map<std::string, real_t> &ashcroft_weights) {
  std::vector<PartialInfo> partials_info;
  for (size_t ti = 0; ti < type_blocks.size(); ++ti) {
    for (size_t tj = ti; tj < type_blocks.size(); ++tj) {
      const auto &tb_a = type_blocks[ti];
      const auto &tb_b = type_blocks[tj];
      bool const is_identical = (ti == tj);
      std::string const key = (tb_a.symbol < tb_b.symbol) ? (tb_a.symbol + "-" + tb_b.symbol)
                                                          : (tb_b.symbol + "-" + tb_a.symbol);
      auto weight = static_cast<real_t>(0.0);
      const auto wit = ashcroft_weights.find(key);
      if (wit != ashcroft_weights.end()) {
        weight = wit->second;
      }
      partials_info.push_back({
          .key = key,
          .typeA_idx = ti,
          .typeB_idx = tj,
          .N_A = tb_a.count,
          .N_B = tb_b.count,
          .is_identical = is_identical,
          .weight = weight,
      });
    }
  }
  return partials_info;
}

} // namespace correlation::calculators::sq_detail
