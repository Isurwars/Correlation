/**
 * @file EigensolverTests.cpp
 * @brief Unit tests for C++23 real symmetric and complex Hermitian eigensolvers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "math/Eigensolver.hpp"

#include <cmath>
#include <complex>
#include <gtest/gtest.h>
#include <numbers>
#include <vector>

namespace {

using correlation::math::solveComplexHermitian;
using correlation::math::solveRealSymmetric;

TEST(EigensolverTests, HandlesEmptyAndScalarMatrices) {
  const auto empty_real = solveRealSymmetric({}, 0);
  EXPECT_EQ(empty_real.dim, 0U);
  EXPECT_TRUE(empty_real.eigenvalues.empty());

  const std::vector<double> one = {42.5};
  const auto res_one = solveRealSymmetric(one, 1);
  ASSERT_EQ(res_one.eigenvalues.size(), 1U);
  EXPECT_DOUBLE_EQ(res_one.eigenvalues[0], 42.5);
  EXPECT_DOUBLE_EQ(res_one.modeVector(0)[0], 1.0);

  const std::vector<std::complex<double>> one_c = {{7.25, 0.0}};
  const auto res_one_c = solveComplexHermitian(one_c, 1);
  ASSERT_EQ(res_one_c.eigenvalues.size(), 1U);
  EXPECT_DOUBLE_EQ(res_one_c.eigenvalues[0], 7.25);
  EXPECT_NEAR(std::abs(res_one_c.modeVector(0)[0]), 1.0, 1e-14);
}

TEST(EigensolverTests, ThrowsOnMismatchedDimension) {
  const std::vector<double> bad(5, 0.0);
  EXPECT_THROW((void)solveRealSymmetric(bad, 2), std::invalid_argument);
  const std::vector<std::complex<double>> bad_c(3, {0.0, 0.0});
  EXPECT_THROW((void)solveComplexHermitian(bad_c, 2), std::invalid_argument);
}

double nextDeterministicDouble(uint64_t &state, double min_val, double max_val) noexcept {
  state += 0x9E3779B97F4A7C15ULL;
  uint64_t z_val = state;
  z_val = (z_val ^ (z_val >> 30U)) * 0xBF58476D1CE4E5B9ULL;
  z_val = (z_val ^ (z_val >> 27U)) * 0x94D049BB133111EBULL;
  z_val ^= (z_val >> 31U);
  const double unit = static_cast<double>(z_val >> 11U) * (1.0 / 9007199254740992.0);
  return min_val + unit * (max_val - min_val);
}

void verifyRealEigenpairs(const std::vector<double> &mat, size_t dim,
                          const correlation::math::SymmetricEigenResult &res, double tol) {
  for (size_t mode = 0; mode < dim; ++mode) {
    const auto vec_m = res.modeVector(mode);
    for (size_t row = 0; row < dim; ++row) {
      double mat_vec = 0.0;
      for (size_t col = 0; col < dim; ++col) {
        mat_vec += mat[row * dim + col] * vec_m[col];
      }
      EXPECT_NEAR(mat_vec, res.eigenvalues[mode] * vec_m[row], tol);
    }
  }
}

void verifyRealOrthonormality(size_t dim, const correlation::math::SymmetricEigenResult &res) {
  for (size_t mode = 0; mode < dim; ++mode) {
    const auto vec_m = res.modeVector(mode);
    for (size_t k = mode; k < dim; ++k) {
      const auto vec_k = res.modeVector(k);
      double dot = 0.0;
      for (size_t row = 0; row < dim; ++row) {
        dot += vec_m[row] * vec_k[row];
      }
      EXPECT_NEAR(dot, (mode == k) ? 1.0 : 0.0, 1e-11);
    }
  }
}

void verifyComplexUnitarity(size_t dim, const correlation::math::HermitianEigenResult &res) {
  using Cplx = std::complex<double>;
  for (size_t mode = 0; mode < dim; ++mode) {
    const auto vec_m = res.modeVector(mode);
    for (size_t k = mode; k < dim; ++k) {
      const auto vec_k = res.modeVector(k);
      Cplx inner{0.0, 0.0};
      for (size_t row = 0; row < dim; ++row) {
        inner += std::conj(vec_m[row]) * vec_k[row];
      }
      const Cplx expected = (mode == k) ? Cplx{1.0, 0.0} : Cplx{0.0, 0.0};
      EXPECT_NEAR(std::abs(inner - expected), 0.0, 1e-11);
    }
  }
}

void verifyComplexEigenpairsAndUnitarity(const std::vector<std::complex<double>> &mat, size_t dim,
                                         const correlation::math::HermitianEigenResult &res) {
  using Cplx = std::complex<double>;
  for (size_t mode = 0; mode < dim; ++mode) {
    const auto vec_m = res.modeVector(mode);
    for (size_t row = 0; row < dim; ++row) {
      Cplx h_vec{0.0, 0.0};
      for (size_t col = 0; col < dim; ++col) {
        h_vec += mat[row * dim + col] * vec_m[col];
      }
      EXPECT_NEAR(std::abs(h_vec - res.eigenvalues[mode] * vec_m[row]), 0.0, 1e-10);
    }
  }
  verifyComplexUnitarity(dim, res);
}

void verifySortedEigenvaluesAndTrace(const std::vector<double> &full_vals,
                                     const std::vector<double> &vals_only, double trace) {
  double eig_sum = 0.0;
  for (size_t mode = 0; mode < full_vals.size(); ++mode) {
    eig_sum += full_vals[mode];
    EXPECT_NEAR(full_vals[mode], vals_only[mode], 1e-12);
    if (mode + 1 < full_vals.size()) {
      EXPECT_LE(full_vals[mode], full_vals[mode + 1] + 1e-14);
    }
  }
  EXPECT_NEAR(eig_sum, trace, 1e-10);
}

TEST(EigensolverTests, AnalyticHarmonicRingMatchesExactEigenvalues) {
  // Periodic 1D monatomic chain of N = 16 atoms: D_ii = 2, D_{i, i+-1} = -1
  constexpr size_t DIM = 16;
  std::vector<double> mat(DIM * DIM, 0.0);
  for (size_t i = 0; i < DIM; ++i) {
    mat[i * DIM + i] = 2.0;
    mat[i * DIM + ((i + 1) % DIM)] = -1.0;
    mat[i * DIM + ((i + DIM - 1) % DIM)] = -1.0;
  }

  const auto res = solveRealSymmetric(mat, DIM, true);
  ASSERT_EQ(res.eigenvalues.size(), DIM);

  std::vector<double> expected(DIM);
  for (size_t k = 0; k < DIM; ++k) {
    const double q = 2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(DIM);
    expected[k] = 2.0 * (1.0 - std::cos(q));
  }
  std::ranges::sort(expected);

  for (size_t mode = 0; mode < DIM; ++mode) {
    EXPECT_NEAR(res.eigenvalues[mode], expected[mode], 1e-12);
  }
  verifyRealEigenpairs(mat, DIM, res, 1e-11);
}

TEST(EigensolverTests, DenseRandomRealSymmetricResidualsAndOrthonormality) {
  constexpr size_t DIM = 48;
  uint64_t rng_state = 123456789ULL;

  std::vector<double> mat(DIM * DIM, 0.0);
  double trace = 0.0;
  for (size_t i = 0; i < DIM; ++i) {
    mat[i * DIM + i] = nextDeterministicDouble(rng_state, -2.0, 2.0);
    trace += mat[i * DIM + i];
    for (size_t j = i + 1; j < DIM; ++j) {
      const double val = nextDeterministicDouble(rng_state, -2.0, 2.0);
      mat[i * DIM + j] = val;
      mat[j * DIM + i] = val;
    }
  }

  const auto res = solveRealSymmetric(mat, DIM, true);
  const auto vals_only = solveRealSymmetric(mat, DIM, false);
  ASSERT_EQ(res.eigenvalues.size(), DIM);
  EXPECT_TRUE(vals_only.eigenvectors.empty());

  verifySortedEigenvaluesAndTrace(res.eigenvalues, vals_only.eigenvalues, trace);
  verifyRealEigenpairs(mat, DIM, res, 1e-10);
  verifyRealOrthonormality(DIM, res);
}

TEST(EigensolverTests, DenseComplexHermitianResidualsAndUnitarity) {
  using Cplx = std::complex<double>;
  constexpr size_t DIM = 24;
  uint64_t rng_state = 987654321ULL;

  std::vector<Cplx> mat(DIM * DIM, {0.0, 0.0});
  double trace = 0.0;
  for (size_t i = 0; i < DIM; ++i) {
    const double diag_val = nextDeterministicDouble(rng_state, -1.5, 1.5);
    mat[i * DIM + i] = Cplx{diag_val, 0.0};
    trace += diag_val;
    for (size_t j = i + 1; j < DIM; ++j) {
      const Cplx val{nextDeterministicDouble(rng_state, -1.5, 1.5),
                     nextDeterministicDouble(rng_state, -1.5, 1.5)};
      mat[i * DIM + j] = val;
      mat[j * DIM + i] = std::conj(val);
    }
  }

  const auto res = solveComplexHermitian(mat, DIM, true);
  const auto vals_only = solveComplexHermitian(mat, DIM, false);
  ASSERT_EQ(res.eigenvalues.size(), DIM);
  EXPECT_TRUE(vals_only.eigenvectors.empty());

  verifySortedEigenvaluesAndTrace(res.eigenvalues, vals_only.eigenvalues, trace);
  verifyComplexEigenpairsAndUnitarity(mat, DIM, res);
}

TEST(EigensolverTests, DegenerateAndNegativeEigenvalues) {
  constexpr size_t DIM = 6;
  std::vector<double> mat(DIM * DIM, 0.0);
  // 3 zero modes + 2 degenerate positive modes + 1 negative (imaginary phonon) mode
  mat[0 * DIM + 0] = -3.0;
  mat[1 * DIM + 1] = 0.0;
  mat[2 * DIM + 2] = 0.0;
  mat[3 * DIM + 3] = 0.0;
  mat[4 * DIM + 4] = 5.0;
  mat[5 * DIM + 5] = 5.0;

  const auto res = solveRealSymmetric(mat, DIM, true);
  EXPECT_NEAR(res.eigenvalues[0], -3.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[1], 0.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[2], 0.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[3], 0.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[4], 5.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[5], 5.0, 1e-14);
}

} // namespace
