/**
 * @file StructureFactorInternal.hpp
 * @brief Shared reciprocal-space, NUFFT, and partial-scattering types for
 * StructureFactorCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Atom.hpp"
#include "core/Cell.hpp"
#include "math/Precision.hpp"

#include <cstddef>
#include <map>
#include <span>
#include <string>
#include <vector>

namespace correlation::calculators::sq_detail {

constexpr size_t K_MAX_DIRECT_QVECTORS = 25000;
constexpr size_t K_SMALL_CELL_ATOM_THRESHOLD = 1000;
constexpr size_t K_MAX_NUFFT_CELLS = 4194304U; // 32 MB real grid per species

struct ReciprocalVector {
  real_t x;
  real_t y;
  real_t z;
};

struct ReciprocalBasis {
  ReciprocalVector b1;
  ReciprocalVector b2;
  ReciprocalVector b3;
  int hmax;
  int kmax;
  int lmax;
};

struct QVector {
  int h;
  int k;
  int l;
  real_t qmag;
};

struct TypeBlock {
  std::string symbol;
  size_t offset{}; // start index in flat position arrays
  size_t count{};
};

struct PartialInfo {
  std::string key;
  size_t typeA_idx; // offset into flat per-type phase arrays
  size_t typeB_idx;
  size_t N_A;
  size_t N_B;
  bool is_identical;
  real_t weight;
};

struct QBinning {
  real_t width;
  size_t num_bins;
};

struct NufftGridDims {
  size_t mx;
  size_t my;
  size_t mz;
  size_t nz_out;
};

// ReciprocalMeshBuilder.cpp
[[nodiscard]] ReciprocalBasis computeReciprocalBasis(const correlation::core::Cell &cell,
                                                     real_t q_max);
[[nodiscard]] real_t computeDirectQCutoff(real_t cell_volume, real_t q_max,
                                          real_t q_bin_width) noexcept;
[[nodiscard]] std::vector<QVector> generateQVectors(const ReciprocalBasis &basis, real_t q_max);
[[nodiscard]] std::vector<QVector> generateStratifiedQVectors(const correlation::core::Cell &cell,
                                                              const ReciprocalBasis &full_basis,
                                                              real_t q_exact_max, QBinning binning);
void buildTypeBlocks(const std::vector<correlation::core::Atom> &atoms,
                     std::vector<TypeBlock> &type_blocks, std::vector<real_t> &x_s,
                     std::vector<real_t> &y_s, std::vector<real_t> &z_s);
[[nodiscard]] std::vector<PartialInfo>
buildPartialsInfo(const std::vector<TypeBlock> &type_blocks,
                  const std::map<std::string, real_t> &ashcroft_weights);

// NufftScatteringKernel.cpp
[[nodiscard]] NufftGridDims computeNufftGridDims(const ReciprocalBasis &basis);
[[nodiscard]] bool tryComputeSqViaNufft(
    const correlation::core::Cell &cell, const ReciprocalBasis &basis,
    std::span<const QVector> q_vectors, QBinning binning, const std::vector<TypeBlock> &type_blocks,
    const std::vector<PartialInfo> &partials_info, std::span<const real_t> x_s,
    std::span<const real_t> y_s, std::span<const real_t> z_s, std::vector<real_t> &sq_total_sum,
    std::vector<size_t> &sq_total_count, std::vector<std::vector<real_t>> &partial_sums,
    std::vector<std::vector<size_t>> &partial_counts);

} // namespace correlation::calculators::sq_detail
