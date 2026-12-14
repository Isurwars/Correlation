/**
 * @file Eigensolver.hpp
 * @brief Self-contained C++23 double-precision eigensolvers for real symmetric and complex
 *        Hermitian matrices (Householder tridiagonalization + implicit QR with Wilkinson shift).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <vector>

namespace correlation::math {

/**
 * @struct SymmetricEigenResult
 * @brief Eigenvalues (ascending) and column-major eigenvectors of a real symmetric matrix.
 */
struct SymmetricEigenResult {
  std::vector<double> eigenvalues;  ///< Eigenvalues sorted in ascending order (size = dim).
  std::vector<double> eigenvectors; ///< Column-major eigenvectors: mode m at [m*dim .. (m+1)*dim).
  size_t dim{0};                    ///< Matrix dimension N.

  /**
   * @brief Returns a contiguous read-only view of the m-th eigenvector.
   * @param mode_idx Mode index in [0, dim).
   * @return Span of length dim, or empty if eigenvectors were not computed.
   */
  [[nodiscard]] std::span<const double> modeVector(size_t mode_idx) const noexcept {
    if (dim == 0 || eigenvectors.size() < (mode_idx + 1) * dim) {
      return {};
    }
    return std::span<const double>(eigenvectors.data() + mode_idx * dim, dim);
  }
};

/**
 * @struct HermitianEigenResult
 * @brief Real eigenvalues (ascending) and column-major complex eigenvectors of a Hermitian matrix.
 */
struct HermitianEigenResult {
  std::vector<double> eigenvalues; ///< Real eigenvalues sorted in ascending order (size = dim).
  std::vector<std::complex<double>>
      eigenvectors; ///< Column-major eigenvectors: mode m at [m*dim .. (m+1)*dim).
  size_t dim{0};    ///< Matrix dimension N.

  /**
   * @brief Returns a contiguous read-only view of the m-th complex eigenvector.
   * @param mode_idx Mode index in [0, dim).
   * @return Span of length dim, or empty if eigenvectors were not computed.
   */
  [[nodiscard]] std::span<const std::complex<double>> modeVector(size_t mode_idx) const noexcept {
    if (dim == 0 || eigenvectors.size() < (mode_idx + 1) * dim) {
      return {};
    }
    return std::span<const std::complex<double>>(eigenvectors.data() + mode_idx * dim, dim);
  }
};

namespace detail {

/**
 * @brief Computes Wilkinson shift for the bottom 2x2 block of a symmetric tridiagonal matrix.
 */
[[nodiscard]] inline double wilkinsonShift(double d_prev, double d_curr, double e_prev) noexcept {
  const double half_diff = 0.5 * (d_prev - d_curr);
  const double r_val = std::hypot(half_diff, e_prev);
  const double denom = half_diff + std::copysign(r_val, half_diff);
  if (denom == 0.0) {
    return d_curr - std::abs(e_prev);
  }
  return d_curr - (e_prev * e_prev) / denom;
}

/**
 * @brief Applies a single Givens rotation G = [[c, -s], [s, c]] to columns (col_i, col_j) of Q.
 */
inline void applyGivensToColumns(std::vector<double> &q_mat, size_t dim, size_t col_i, size_t col_j,
                                 double cos_t, double sin_t) noexcept {
  double *ptr_i = q_mat.data() + col_i * dim;
  double *ptr_j = q_mat.data() + col_j * dim;
  for (size_t row = 0; row < dim; ++row) {
    const double val_i = ptr_i[row];
    const double val_j = ptr_j[row];
    ptr_i[row] = cos_t * val_i + sin_t * val_j;
    ptr_j[row] = -sin_t * val_i + cos_t * val_j;
  }
}

/**
 * @brief Performs one implicit symmetric QR step with Wilkinson shift on T[start..end].
 */
inline void implicitTridiagonalQRStep(std::vector<double> &diag, std::vector<double> &sub,
                                      std::vector<double> &q_mat, size_t dim, size_t start,
                                      size_t end, bool compute_vectors) noexcept {
  const double shift = wilkinsonShift(diag[end - 1], diag[end], sub[end - 1]);
  double x_val = diag[start] - shift;
  double z_val = sub[start];

  for (size_t k = start; k < end; ++k) {
    const double r_val = std::hypot(x_val, z_val);
    const double c_val = (r_val > 0.0) ? (x_val / r_val) : 1.0;
    const double s_val = (r_val > 0.0) ? (z_val / r_val) : 0.0;

    if (k > start) {
      sub[k - 1] = r_val;
    }

    const double d_k = diag[k];
    const double d_next = diag[k + 1];
    const double e_k = sub[k];

    const double cos_sq = c_val * c_val;
    const double sin_sq = s_val * s_val;
    const double cos_sin = c_val * s_val;

    diag[k] = cos_sq * d_k + 2.0 * cos_sin * e_k + sin_sq * d_next;
    diag[k + 1] = sin_sq * d_k - 2.0 * cos_sin * e_k + cos_sq * d_next;
    sub[k] = cos_sin * (d_next - d_k) + (cos_sq - sin_sq) * e_k;

    if (k + 1 < end) {
      const double e_next = sub[k + 1];
      z_val = s_val * e_next;
      sub[k + 1] = c_val * e_next;
      x_val = sub[k];
    }

    if (compute_vectors) {
      applyGivensToColumns(q_mat, dim, k, k + 1, c_val, s_val);
    }
  }
}

/**
 * @brief Finds the largest start index in [0..end] such that sub[start - 1] is negligible.
 */
[[nodiscard]] inline size_t findTridiagonalStart(const std::vector<double> &diag,
                                                 const std::vector<double> &sub,
                                                 size_t end) noexcept {
  constexpr double EPS = std::numeric_limits<double>::epsilon();
  for (size_t idx = end; idx > 0; --idx) {
    const double scale = std::abs(diag[idx - 1]) + std::abs(diag[idx]);
    if (std::abs(sub[idx - 1]) <= EPS * scale) {
      return idx;
    }
  }
  return 0;
}

/**
 * @brief Solves a real symmetric tridiagonal eigenproblem via implicit QR with Wilkinson shifts.
 * @param[in,out] diag Diagonal elements (overwritten with unsorted eigenvalues).
 * @param[in,out] sub Subdiagonal elements of length dim - 1 (destroyed).
 * @param[in,out] q_mat Column-major dim x dim orthogonal matrix (updated in place if requested).
 * @param[in] dim Matrix dimension.
 * @param[in] compute_vectors Whether to accumulate rotations into q_mat.
 */
inline void solveTridiagonalSymmetric(std::vector<double> &diag, std::vector<double> &sub,
                                      std::vector<double> &q_mat, size_t dim,
                                      bool compute_vectors) {
  if (dim <= 1) {
    return;
  }

  constexpr int MAX_ITER_PER_EIG = 60;
  for (size_t end = dim - 1; end > 0; --end) {
    int iter = 0;
    while (true) {
      const size_t start = findTridiagonalStart(diag, sub, end);
      if (start == end) {
        break;
      }
      if (++iter > MAX_ITER_PER_EIG) {
        throw std::runtime_error("Eigensolver: tridiagonal QR failed to converge.");
      }
      implicitTridiagonalQRStep(diag, sub, q_mat, dim, start, end, compute_vectors);
    }
  }
}

/**
 * @brief Applies one real symmetric Householder similarity step at column k.
 * @return Pair of (beta, subdiagonal value); beta == 0 if column is already zero.
 */
[[nodiscard]] inline std::pair<double, double>
applyRealHouseholderStep(std::vector<double> &a_mat, size_t dim, size_t col_k,
                         std::vector<double> &u_vec, std::vector<double> &p_vec) noexcept {
  double norm_sq = 0.0;
  for (size_t i = col_k + 1; i < dim; ++i) {
    const double val = a_mat[i * dim + col_k];
    norm_sq += val * val;
  }
  const double sigma = std::sqrt(norm_sq);
  if (sigma == 0.0) {
    return {0.0, 0.0};
  }

  const double first_elem = a_mat[(col_k + 1) * dim + col_k];
  const double signed_sigma = (first_elem >= 0.0) ? sigma : -sigma;
  const double u_head = first_elem + signed_sigma;

  double u_norm_sq = u_head * u_head;
  u_vec[col_k + 1] = u_head;
  for (size_t i = col_k + 2; i < dim; ++i) {
    u_vec[i] = a_mat[i * dim + col_k];
    u_norm_sq += u_vec[i] * u_vec[i];
  }

  const double beta = 2.0 / u_norm_sq;
  for (size_t i = col_k + 1; i < dim; ++i) {
    double acc = 0.0;
    const double *row_i = a_mat.data() + i * dim;
    for (size_t j = col_k + 1; j < dim; ++j) {
      acc += row_i[j] * u_vec[j];
    }
    p_vec[i] = beta * acc;
  }

  double ut_p = 0.0;
  for (size_t i = col_k + 1; i < dim; ++i) {
    ut_p += u_vec[i] * p_vec[i];
  }
  const double k_scalar = 0.5 * beta * ut_p;
  for (size_t i = col_k + 1; i < dim; ++i) {
    p_vec[i] -= k_scalar * u_vec[i];
  }

  for (size_t i = col_k + 1; i < dim; ++i) {
    double *row_i = a_mat.data() + i * dim;
    const double u_val = u_vec[i];
    const double p_val = p_vec[i];
    for (size_t j = col_k + 1; j < dim; ++j) {
      row_i[j] -= u_val * p_vec[j] + p_val * u_vec[j];
    }
  }

  return {beta, -signed_sigma};
}

/**
 * @brief Accumulates the orthogonal matrix Q from stored real Householder reflections.
 */
inline void accumulateRealHouseholderQ(std::vector<double> &q_mat, size_t dim,
                                       const std::vector<double> &betas,
                                       const std::vector<std::vector<double>> &householder_vecs) {
  q_mat.assign(dim * dim, 0.0);
  for (size_t i = 0; i < dim; ++i) {
    q_mat[i * dim + i] = 1.0;
  }
  for (size_t step = dim > 2 ? dim - 2 : 0; step-- > 0;) {
    if (betas[step] == 0.0 || householder_vecs[step].empty()) {
      continue;
    }
    const double beta = betas[step];
    const auto &h_vec = householder_vecs[step];
    const size_t offset = step + 1;
    for (size_t col = offset; col < dim; ++col) {
      double *col_ptr = q_mat.data() + col * dim;
      double dot_val = 0.0;
      for (size_t row = 0; row < h_vec.size(); ++row) {
        dot_val += h_vec[row] * col_ptr[offset + row];
      }
      const double scale = beta * dot_val;
      for (size_t row = 0; row < h_vec.size(); ++row) {
        col_ptr[offset + row] -= scale * h_vec[row];
      }
    }
  }
}

/**
 * @brief Reduces a real symmetric matrix A (row-major) to tridiagonal form via Householder
 *        reflections, optionally accumulating Q (column-major).
 */
inline void tridiagonalizeRealSymmetric(std::vector<double> &a_mat, size_t dim,
                                        std::vector<double> &diag, std::vector<double> &sub,
                                        std::vector<double> &q_mat, bool compute_vectors) {
  diag.resize(dim);
  sub.assign(dim > 0 ? dim - 1 : 0, 0.0);

  std::vector<double> u_vec(dim, 0.0);
  std::vector<double> p_vec(dim, 0.0);
  std::vector<double> betas(dim > 2 ? dim - 2 : 0, 0.0);
  std::vector<std::vector<double>> householder_vecs(dim > 2 ? dim - 2 : 0);

  for (size_t k = 0; k + 2 < dim; ++k) {
    const auto [beta, sub_val] = applyRealHouseholderStep(a_mat, dim, k, u_vec, p_vec);
    betas[k] = beta;
    sub[k] = sub_val;
    if (compute_vectors && beta != 0.0) {
      householder_vecs[k].assign(u_vec.begin() + static_cast<std::ptrdiff_t>(k + 1), u_vec.end());
    }
  }

  for (size_t i = 0; i < dim; ++i) {
    diag[i] = a_mat[i * dim + i];
  }
  if (dim >= 2) {
    sub[dim - 2] = a_mat[(dim - 1) * dim + (dim - 2)];
  }
  if (compute_vectors) {
    accumulateRealHouseholderQ(q_mat, dim, betas, householder_vecs);
  }
}

/**
 * @brief Sorts eigenvalues ascending and reorders column-major eigenvectors accordingly.
 */
template <typename Scalar>
inline void sortEigenpairs(std::vector<double> &eigenvalues, std::vector<Scalar> &eigenvectors,
                           size_t dim, bool has_vectors) {
  std::vector<size_t> order(dim);
  std::iota(order.begin(), order.end(), size_t{0});
  std::ranges::sort(order,
                    [&](size_t lhs, size_t rhs) { return eigenvalues[lhs] < eigenvalues[rhs]; });

  std::vector<double> sorted_vals(dim);
  for (size_t i = 0; i < dim; ++i) {
    sorted_vals[i] = eigenvalues[order[i]];
  }
  eigenvalues = std::move(sorted_vals);

  if (has_vectors) {
    std::vector<Scalar> sorted_vecs(dim * dim);
    for (size_t i = 0; i < dim; ++i) {
      const size_t src = order[i];
      std::copy_n(eigenvectors.data() + src * dim, dim, sorted_vecs.data() + i * dim);
    }
    eigenvectors = std::move(sorted_vecs);
  }
}

/**
 * @brief Applies one complex Hermitian Householder similarity step at column k.
 * @return Pair of (beta, complex subdiagonal value); beta == 0 if column is already zero.
 */
[[nodiscard]] inline std::pair<double, std::complex<double>>
applyComplexHouseholderStep(std::vector<std::complex<double>> &h_mat, size_t dim, size_t col_k,
                            std::vector<std::complex<double>> &u_vec,
                            std::vector<std::complex<double>> &p_vec) noexcept {
  using Cplx = std::complex<double>;
  double norm_sq = 0.0;
  for (size_t i = col_k + 1; i < dim; ++i) {
    norm_sq += std::norm(h_mat[i * dim + col_k]);
  }
  const double sigma = std::sqrt(norm_sq);
  if (sigma == 0.0) {
    return {0.0, Cplx{0.0, 0.0}};
  }

  const Cplx first_elem = h_mat[(col_k + 1) * dim + col_k];
  const double abs_first = std::abs(first_elem);
  const Cplx phase = (abs_first > 0.0) ? (first_elem / abs_first) : Cplx{1.0, 0.0};
  const Cplx u_head = first_elem + sigma * phase;

  double u_norm_sq = std::norm(u_head);
  u_vec[col_k + 1] = u_head;
  for (size_t i = col_k + 2; i < dim; ++i) {
    u_vec[i] = h_mat[i * dim + col_k];
    u_norm_sq += std::norm(u_vec[i]);
  }

  const double beta = 2.0 / u_norm_sq;
  for (size_t i = col_k + 1; i < dim; ++i) {
    Cplx acc{0.0, 0.0};
    const Cplx *row_i = h_mat.data() + i * dim;
    for (size_t j = col_k + 1; j < dim; ++j) {
      acc += row_i[j] * u_vec[j];
    }
    p_vec[i] = beta * acc;
  }

  double uh_p = 0.0;
  for (size_t i = col_k + 1; i < dim; ++i) {
    uh_p += (std::conj(u_vec[i]) * p_vec[i]).real();
  }
  const double k_scalar = 0.5 * beta * uh_p;
  for (size_t i = col_k + 1; i < dim; ++i) {
    p_vec[i] -= k_scalar * u_vec[i];
  }

  for (size_t i = col_k + 1; i < dim; ++i) {
    Cplx *row_i = h_mat.data() + i * dim;
    const Cplx u_val = u_vec[i];
    const Cplx p_val = p_vec[i];
    for (size_t j = col_k + 1; j < dim; ++j) {
      row_i[j] -= u_val * std::conj(p_vec[j]) + p_val * std::conj(u_vec[j]);
    }
  }

  return {beta, -sigma * phase};
}

/**
 * @brief Reduces a complex Hermitian matrix H (row-major) to real symmetric tridiagonal form.
 *
 * Stores Householder vectors/betas and diagonal phase factors tau so that eigenvectors of H
 * can be reconstructed as V = U * diag(tau) * Z.
 */
inline void tridiagonalizeComplexHermitian(
    std::vector<std::complex<double>> &h_mat, size_t dim, std::vector<double> &diag,
    std::vector<double> &sub, std::vector<std::complex<double>> &tau, std::vector<double> &betas,
    std::vector<std::vector<std::complex<double>>> &householder_vecs, bool compute_vectors) {
  using Cplx = std::complex<double>;
  diag.resize(dim);
  sub.assign(dim > 0 ? dim - 1 : 0, 0.0);
  std::vector<Cplx> complex_sub(dim > 0 ? dim - 1 : 0, Cplx{0.0, 0.0});

  std::vector<Cplx> u_vec(dim);
  std::vector<Cplx> p_vec(dim);
  betas.assign(dim > 2 ? dim - 2 : 0, 0.0);
  householder_vecs.resize(dim > 2 ? dim - 2 : 0);

  for (size_t k = 0; k + 2 < dim; ++k) {
    const auto [beta, c_sub] = applyComplexHouseholderStep(h_mat, dim, k, u_vec, p_vec);
    betas[k] = beta;
    complex_sub[k] = c_sub;
    if (compute_vectors && beta != 0.0) {
      householder_vecs[k].assign(u_vec.begin() + static_cast<std::ptrdiff_t>(k + 1), u_vec.end());
    }
  }

  for (size_t i = 0; i < dim; ++i) {
    diag[i] = h_mat[i * dim + i].real();
  }
  if (dim >= 2) {
    complex_sub[dim - 2] = h_mat[(dim - 1) * dim + (dim - 2)];
  }

  tau.assign(dim, Cplx{1.0, 0.0});
  for (size_t k = 0; k + 1 < dim; ++k) {
    const double mag = std::abs(complex_sub[k]);
    sub[k] = mag;
    tau[k + 1] = (mag > 0.0) ? (tau[k] * (complex_sub[k] / mag)) : tau[k];
  }
}

/**
 * @brief Back-transforms real tridiagonal eigenvectors Z into complex eigenvectors V = U * D * Z.
 */
[[nodiscard]] inline std::vector<std::complex<double>> backTransformComplexEigenvectors(
    const std::vector<double> &z_mat, const std::vector<std::complex<double>> &tau,
    const std::vector<double> &betas,
    const std::vector<std::vector<std::complex<double>>> &householder_vecs, size_t dim) {
  using Cplx = std::complex<double>;
  std::vector<Cplx> v_mat(dim * dim);

  // V = diag(tau) * Z (both column-major)
  for (size_t col = 0; col < dim; ++col) {
    const double *z_col = z_mat.data() + col * dim;
    Cplx *v_col = v_mat.data() + col * dim;
    for (size_t row = 0; row < dim; ++row) {
      v_col[row] = tau[row] * z_col[row];
    }
  }

  // Apply Householder reflections P_{n-3}, ..., P_0 from the left
  for (size_t step = dim > 2 ? dim - 2 : 0; step-- > 0;) {
    if (betas[step] == 0.0 || householder_vecs[step].empty()) {
      continue;
    }
    const double beta = betas[step];
    const auto &h_vec = householder_vecs[step];
    const size_t offset = step + 1;
    for (size_t col = 0; col < dim; ++col) {
      Cplx *v_col = v_mat.data() + col * dim;
      Cplx dot_val{0.0, 0.0};
      for (size_t row = 0; row < h_vec.size(); ++row) {
        dot_val += std::conj(h_vec[row]) * v_col[offset + row];
      }
      const Cplx scale = beta * dot_val;
      for (size_t row = 0; row < h_vec.size(); ++row) {
        v_col[offset + row] -= scale * h_vec[row];
      }
    }
  }

  return v_mat;
}

} // namespace detail

/**
 * @brief Computes all eigenvalues (and optionally eigenvectors) of a real symmetric dim x dim
 *        matrix stored in row-major order.
 *
 * Symmetrizes A_sym = 0.5 * (A + A^T) internally before diagonalization so small numerical
 * asymmetries do not perturb orthogonality.
 *
 * @param[in] matrix Row-major real symmetric matrix of size dim * dim.
 * @param[in] dim Matrix dimension N.
 * @param[in] compute_vectors Whether to compute orthonormal eigenvectors (column-major).
 * @return SymmetricEigenResult with eigenvalues sorted in ascending order.
 * @throws std::invalid_argument if matrix.size() != dim * dim.
 */
[[nodiscard]] inline SymmetricEigenResult
solveRealSymmetric(std::span<const double> matrix, size_t dim, bool compute_vectors = true) {
  if (matrix.size() != dim * dim) {
    throw std::invalid_argument("solveRealSymmetric: matrix size must equal dim * dim.");
  }

  SymmetricEigenResult res;
  res.dim = dim;
  if (dim == 0) {
    return res;
  }
  if (dim == 1) {
    res.eigenvalues = {matrix[0]};
    if (compute_vectors) {
      res.eigenvectors = {1.0};
    }
    return res;
  }

  std::vector<double> sym_mat(dim * dim);
  for (size_t i = 0; i < dim; ++i) {
    sym_mat[i * dim + i] = matrix[i * dim + i];
    for (size_t j = i + 1; j < dim; ++j) {
      const double avg = 0.5 * (matrix[i * dim + j] + matrix[j * dim + i]);
      sym_mat[i * dim + j] = avg;
      sym_mat[j * dim + i] = avg;
    }
  }

  std::vector<double> sub;
  detail::tridiagonalizeRealSymmetric(sym_mat, dim, res.eigenvalues, sub, res.eigenvectors,
                                      compute_vectors);
  detail::solveTridiagonalSymmetric(res.eigenvalues, sub, res.eigenvectors, dim, compute_vectors);
  detail::sortEigenpairs(res.eigenvalues, res.eigenvectors, dim, compute_vectors);
  return res;
}

/**
 * @brief Computes all real eigenvalues (and optionally complex eigenvectors) of a complex
 *        Hermitian dim x dim matrix stored in row-major order.
 *
 * Symmetrizes H_herm = 0.5 * (H + H^dagger) internally before diagonalization.
 *
 * @param[in] matrix Row-major complex Hermitian matrix of size dim * dim.
 * @param[in] dim Matrix dimension N.
 * @param[in] compute_vectors Whether to compute unitary eigenvectors (column-major).
 * @return HermitianEigenResult with real eigenvalues sorted in ascending order.
 * @throws std::invalid_argument if matrix.size() != dim * dim.
 */
[[nodiscard]] inline HermitianEigenResult
solveComplexHermitian(std::span<const std::complex<double>> matrix, size_t dim,
                      bool compute_vectors = true) {
  if (matrix.size() != dim * dim) {
    throw std::invalid_argument("solveComplexHermitian: matrix size must equal dim * dim.");
  }

  HermitianEigenResult res;
  res.dim = dim;
  if (dim == 0) {
    return res;
  }
  if (dim == 1) {
    res.eigenvalues = {matrix[0].real()};
    if (compute_vectors) {
      res.eigenvectors = {std::complex<double>{1.0, 0.0}};
    }
    return res;
  }

  using Cplx = std::complex<double>;
  std::vector<Cplx> herm_mat(dim * dim);
  for (size_t i = 0; i < dim; ++i) {
    herm_mat[i * dim + i] = Cplx{matrix[i * dim + i].real(), 0.0};
    for (size_t j = i + 1; j < dim; ++j) {
      const Cplx avg = 0.5 * (matrix[i * dim + j] + std::conj(matrix[j * dim + i]));
      herm_mat[i * dim + j] = avg;
      herm_mat[j * dim + i] = std::conj(avg);
    }
  }

  std::vector<double> sub;
  std::vector<Cplx> tau;
  std::vector<double> betas;
  std::vector<std::vector<Cplx>> householder_vecs;
  detail::tridiagonalizeComplexHermitian(herm_mat, dim, res.eigenvalues, sub, tau, betas,
                                         householder_vecs, compute_vectors);

  std::vector<double> z_mat;
  if (compute_vectors) {
    z_mat.assign(dim * dim, 0.0);
    for (size_t i = 0; i < dim; ++i) {
      z_mat[i * dim + i] = 1.0;
    }
  }

  detail::solveTridiagonalSymmetric(res.eigenvalues, sub, z_mat, dim, compute_vectors);

  if (compute_vectors) {
    res.eigenvectors =
        detail::backTransformComplexEigenvectors(z_mat, tau, betas, householder_vecs, dim);
  }
  detail::sortEigenpairs(res.eigenvalues, res.eigenvectors, dim, compute_vectors);
  return res;
}

} // namespace correlation::math
