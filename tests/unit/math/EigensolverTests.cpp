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
#include <random>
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

TEST(EigensolverTests, AnalyticHarmonicRingMatchesExactEigenvalues) {
  // Periodic 1D monatomic chain of N = 16 atoms: D_ii = 2, D_{i, i+-1} = -1
  constexpr size_t N = 16;
  std::vector<double> mat(N * N, 0.0);
  for (size_t i = 0; i < N; ++i) {
    mat[i * N + i] = 2.0;
    mat[i * N + ((i + 1) % N)] = -1.0;
    mat[i * N + ((i + N - 1) % N)] = -1.0;
  }

  const auto res = solveRealSymmetric(mat, N, true);
  ASSERT_EQ(res.eigenvalues.size(), N);

  std::vector<double> expected(N);
  for (size_t k = 0; k < N; ++k) {
    const double q = 2.0 * std::numbers::pi * static_cast<double>(k) / static_cast<double>(N);
    expected[k] = 2.0 * (1.0 - std::cos(q));
  }
  std::ranges::sort(expected);

  for (size_t m = 0; m < N; ++m) {
    EXPECT_NEAR(res.eigenvalues[m], expected[m], 1e-12);
    const auto vec = res.modeVector(m);
    for (size_t row = 0; row < N; ++row) {
      double av = 0.0;
      for (size_t col = 0; col < N; ++col) {
        av += mat[row * N + col] * vec[col];
      }
      EXPECT_NEAR(av, res.eigenvalues[m] * vec[row], 1e-11);
    }
  }
}

TEST(EigensolverTests, DenseRandomRealSymmetricResidualsAndOrthonormality) {
  constexpr size_t N = 48;
  std::mt19937_64 rng(123456789ULL);
  std::uniform_real_distribution<double> dist(-2.0, 2.0);

  std::vector<double> mat(N * N, 0.0);
  double trace = 0.0;
  for (size_t i = 0; i < N; ++i) {
    mat[i * N + i] = dist(rng);
    trace += mat[i * N + i];
    for (size_t j = i + 1; j < N; ++j) {
      const double v = dist(rng);
      mat[i * N + j] = v;
      mat[j * N + i] = v;
    }
  }

  const auto res = solveRealSymmetric(mat, N, true);
  const auto vals_only = solveRealSymmetric(mat, N, false);
  ASSERT_EQ(res.eigenvalues.size(), N);
  EXPECT_TRUE(vals_only.eigenvectors.empty());

  double eig_sum = 0.0;
  for (size_t m = 0; m < N; ++m) {
    eig_sum += res.eigenvalues[m];
    EXPECT_NEAR(res.eigenvalues[m], vals_only.eigenvalues[m], 1e-12);
    if (m + 1 < N) {
      EXPECT_LE(res.eigenvalues[m], res.eigenvalues[m + 1] + 1e-14);
    }

    const auto vm = res.modeVector(m);
    for (size_t row = 0; row < N; ++row) {
      double av = 0.0;
      for (size_t col = 0; col < N; ++col) {
        av += mat[row * N + col] * vm[col];
      }
      EXPECT_NEAR(av, res.eigenvalues[m] * vm[row], 1e-10);
    }

    for (size_t k = m; k < N; ++k) {
      const auto vk = res.modeVector(k);
      double dot = 0.0;
      for (size_t row = 0; row < N; ++row) {
        dot += vm[row] * vk[row];
      }
      EXPECT_NEAR(dot, (m == k) ? 1.0 : 0.0, 1e-11);
    }
  }
  EXPECT_NEAR(eig_sum, trace, 1e-10);
}

TEST(EigensolverTests, DenseComplexHermitianResidualsAndUnitarity) {
  using Cplx = std::complex<double>;
  constexpr size_t N = 24;
  std::mt19937_64 rng(987654321ULL);
  std::uniform_real_distribution<double> dist(-1.5, 1.5);

  std::vector<Cplx> mat(N * N, {0.0, 0.0});
  double trace = 0.0;
  for (size_t i = 0; i < N; ++i) {
    const double d = dist(rng);
    mat[i * N + i] = Cplx{d, 0.0};
    trace += d;
    for (size_t j = i + 1; j < N; ++j) {
      const Cplx v{dist(rng), dist(rng)};
      mat[i * N + j] = v;
      mat[j * N + i] = std::conj(v);
    }
  }

  const auto res = solveComplexHermitian(mat, N, true);
  const auto vals_only = solveComplexHermitian(mat, N, false);
  ASSERT_EQ(res.eigenvalues.size(), N);
  EXPECT_TRUE(vals_only.eigenvectors.empty());

  double eig_sum = 0.0;
  for (size_t m = 0; m < N; ++m) {
    eig_sum += res.eigenvalues[m];
    EXPECT_NEAR(res.eigenvalues[m], vals_only.eigenvalues[m], 1e-12);
    if (m + 1 < N) {
      EXPECT_LE(res.eigenvalues[m], res.eigenvalues[m + 1] + 1e-14);
    }

    const auto vm = res.modeVector(m);
    for (size_t row = 0; row < N; ++row) {
      Cplx hv{0.0, 0.0};
      for (size_t col = 0; col < N; ++col) {
        hv += mat[row * N + col] * vm[col];
      }
      EXPECT_NEAR(std::abs(hv - res.eigenvalues[m] * vm[row]), 0.0, 1e-10);
    }

    for (size_t k = m; k < N; ++k) {
      const auto vk = res.modeVector(k);
      Cplx inner{0.0, 0.0};
      for (size_t row = 0; row < N; ++row) {
        inner += std::conj(vm[row]) * vk[row];
      }
      const Cplx expected = (m == k) ? Cplx{1.0, 0.0} : Cplx{0.0, 0.0};
      EXPECT_NEAR(std::abs(inner - expected), 0.0, 1e-11);
    }
  }
  EXPECT_NEAR(eig_sum, trace, 1e-10);
}

TEST(EigensolverTests, DegenerateAndNegativeEigenvalues) {
  constexpr size_t N = 6;
  std::vector<double> mat(N * N, 0.0);
  // 3 zero modes + 2 degenerate positive modes + 1 negative (imaginary phonon) mode
  mat[0 * N + 0] = -3.0;
  mat[1 * N + 1] = 0.0;
  mat[2 * N + 2] = 0.0;
  mat[3 * N + 3] = 0.0;
  mat[4 * N + 4] = 5.0;
  mat[5 * N + 5] = 5.0;

  const auto res = solveRealSymmetric(mat, N, true);
  EXPECT_NEAR(res.eigenvalues[0], -3.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[1], 0.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[2], 0.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[3], 0.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[4], 5.0, 1e-14);
  EXPECT_NEAR(res.eigenvalues[5], 5.0, 1e-14);
}

} // namespace
