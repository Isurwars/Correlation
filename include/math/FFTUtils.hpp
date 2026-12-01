/**
 * @file FFTUtils.hpp
 * @brief Fast Fourier Transform (FFT) and autocorrelation utilities.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <complex>
#include <stdexcept>
#include <vector>

#include "math/Precision.hpp"

#ifdef CORRELATION_USE_FFTW3
#include <fftw3.h>
#include <mutex>
#include <unordered_map>
#elifdef CORRELATION_USE_MKL
#include <mkl_dfti.h>
#include <unordered_map>
#else
#include "math/Constants.hpp"
#endif

namespace correlation::math {

/**
 * @brief Helper to check if a size is a product of small prime factors (2, 3, 5).
 * Highly optimized for FFTW3 and MKL.
 */
[[nodiscard]] inline bool isGoodFFTSize(size_t n) {
  if (n == 0) {
    return false;
  }
  while (n % 2 == 0) {
    n /= 2;
  }
  while (n % 3 == 0) {
    n /= 3;
  }
  while (n % 5 == 0) {
    n /= 5;
  }
  return n == 1;
}

/**
 * @brief Finds the next "good" FFT size >= target.
 */
[[nodiscard]] inline size_t findNextGoodFFTSize(size_t target) {
#if defined(CORRELATION_USE_FFTW3) || defined(CORRELATION_USE_MKL)
  while (!isGoodFFTSize(target)) {
    target++;
  }
  return target;
#else
  // For hand-coded Cooley-Tukey, we must pad to the next power of two
  size_t len = 1;
  while (len < target) {
    len <<= 1;
  }
  return len;
#endif
}

#ifdef CORRELATION_USE_FFTW3

/**
 * @brief Returns the global mutex serializing non-thread-safe FFTW3 planner/destroy calls.
 */
inline std::mutex &getFFTWPlannerMutex() {
  static std::mutex planner_mutex;
  return planner_mutex;
}

/**
 * @struct FFTWPlanCache
 * @brief Thread-local cache for reusing FFTW execution plans across transform sizes.
 */
struct FFTWPlanCache {
  std::unordered_map<size_t, fftw_plan> forward_plans;  ///< Cached forward 1D FFTW plans.
  std::unordered_map<size_t, fftw_plan> backward_plans; ///< Cached backward 1D FFTW plans.

  // Rule of Five: Delete copy and move operations to prevent double-destruction of fftw_plans
  FFTWPlanCache() = default;
  FFTWPlanCache(const FFTWPlanCache &) = delete;
  FFTWPlanCache &operator=(const FFTWPlanCache &) = delete;
  FFTWPlanCache(FFTWPlanCache &&) = delete;
  FFTWPlanCache &operator=(FFTWPlanCache &&) = delete;

  ~FFTWPlanCache() {
    if (forward_plans.empty() && backward_plans.empty()) {
      return;
    }
    const std::scoped_lock lock(getFFTWPlannerMutex());
    for (auto &[key, plan] : forward_plans) {
      fftw_destroy_plan(plan);
    }
    for (auto &[key, plan] : backward_plans) {
      fftw_destroy_plan(plan);
    }
  }
};

inline void computeFFT(std::vector<std::complex<double>> &data, bool invert) {
  const size_t size = data.size();
  if (size == 0) {
    return;
  }

  thread_local FFTWPlanCache cache;
  auto &plans = invert ? cache.backward_plans : cache.forward_plans;
  auto iterator = plans.find(size);
  fftw_plan plan = nullptr;
  auto *fftw_data = reinterpret_cast<fftw_complex *>(data.data());

  if (iterator != plans.end()) {
    plan = iterator->second;
  } else {
    const std::scoped_lock lock(getFFTWPlannerMutex());

    plan = fftw_plan_dft_1d(static_cast<int>(size), fftw_data, fftw_data,
                            invert ? FFTW_BACKWARD : FFTW_FORWARD, FFTW_ESTIMATE);
    if (plan == nullptr) {
      throw std::runtime_error("Failed to create FFTW plan for size " + std::to_string(size));
    }
    plans[size] = plan;
  }

  fftw_execute_dft(plan, fftw_data, fftw_data);

  if (invert) {
    const double scale = 1.0 / static_cast<double>(size);
    for (auto &val : data) {
      val *= scale;
    }
  }
}

#elifdef CORRELATION_USE_MKL

/**
 * @struct MKLDescriptorCache
 * @brief Thread-local cache for reusing Intel MKL DFTI descriptors across transform sizes.
 */
struct MKLDescriptorCache {
  std::unordered_map<size_t, DFTI_DESCRIPTOR_HANDLE>
      forward_handles; ///< Cached MKL forward handles.
  std::unordered_map<size_t, DFTI_DESCRIPTOR_HANDLE>
      backward_handles; ///< Cached MKL backward handles.

  ~MKLDescriptorCache() {
    for (auto &p : forward_handles) {
      DftiFreeDescriptor(&p.second);
    }
    for (auto &p : backward_handles) {
      DftiFreeDescriptor(&p.second);
    }
  }
};

inline void computeFFT(std::vector<std::complex<double>> &data, bool invert) {
  size_t size = data.size();
  if (size == 0) {
    return;
  }

  thread_local MKLDescriptorCache cache;
  auto &handles = invert ? cache.backward_handles : cache.forward_handles;
  auto it = handles.find(size);
  DFTI_DESCRIPTOR_HANDLE handle = nullptr;

  if (it != handles.end()) {
    handle = it->second;
  } else {
    MKL_LONG status =
        DftiCreateDescriptor(&handle, DFTI_DOUBLE, DFTI_COMPLEX, 1, static_cast<MKL_LONG>(size));
    if (status != DFTI_NO_ERROR) {
      throw std::runtime_error("MKL DftiCreateDescriptor failed");
    }
    if (invert) {
      double scale = 1.0 / static_cast<double>(size);
      DftiSetValue(handle, DFTI_BACKWARD_SCALE, scale);
    }
    status = DftiCommitDescriptor(handle);
    if (status != DFTI_NO_ERROR) {
      DftiFreeDescriptor(&handle);
      throw std::runtime_error("MKL DftiCommitDescriptor failed");
    }
    handles[size] = handle;
  }

  MKL_LONG status;
  if (invert) {
    status = DftiComputeBackward(handle, data.data());
  } else {
    status = DftiComputeForward(handle, data.data());
  }

  if (status != DFTI_NO_ERROR) {
    throw std::runtime_error("MKL DFTI computation failed");
  }
}

#else

/**
 * @brief Simple Radix-2 Cooley-Tukey FFT implementation with bit-reversal
 * optimization.
 *
 * @param data The input/output vector of complex numbers. Modifies in-place.
 * @param invert If true, performs an inverse FFT and scales the result by 1/N.
 */
template <typename T = double>
inline void computeFFT(std::vector<std::complex<T>> &data, bool invert) {
  size_t size = data.size();
  if (size == 0) {
    return;
  }

  if ((size & (size - 1)) != 0) {
    throw std::invalid_argument("FFT length must be a power of 2");
  }

  // Bit-reversal permutation (Optimized)
  for (size_t i = 1, j = 0; i < size; i++) {
    size_t bit = size >> 1;
    for (; (j & bit) != 0; bit >>= 1) {
      j ^= bit;
    }
    j ^= bit;
    if (i < j) {
      std::swap(data[i], data[j]);
    }
  }

  constexpr double double_two_pi = 6.283185307179586476925286766559005768;
  for (size_t len = 2; len <= size; len <<= 1) {
    T angle = static_cast<T>(double_two_pi / static_cast<double>(len) * (invert ? -1 : 1));
    std::complex<T> wlen(std::cos(angle), std::sin(angle));
    for (size_t i = 0; i < size; i += len) {
      std::complex<T> twiddle(static_cast<T>(1.0), static_cast<T>(0.0));
      for (size_t j = 0; j < len / 2; j++) {
        std::complex<T> even_val = data[i + j];
        std::complex<T> odd_val = data[i + j + len / 2] * twiddle;
        data[i + j] = even_val + odd_val;
        data[i + j + len / 2] = even_val - odd_val;
        twiddle *= wlen;
      }
    }
  }

  if (invert) {
    for (auto &val : data) {
      val /= static_cast<T>(size);
    }
  }
}
#endif

/**
 * @brief Computes the autocorrelation of a 1D real sequence using FFT.
 *
 * @param signal    Input signal.
 * @param workspace Reusable scratch buffer. Resized automatically when needed.
 *                  Pass the same buffer across repeated calls (e.g. per-atom
 *                  loops) to avoid repeated heap allocation.
 * @return          Autocorrelation sequence of length N equal to signal.size().
 */
template <typename T = real_t>
[[nodiscard]] inline std::vector<T> autocorrelate(const std::vector<T> &signal,
                                                  std::vector<std::complex<T>> &workspace) {
  const size_t size = signal.size();
  if (size == 0) {
    return {};
  }

  const size_t len = findNextGoodFFTSize(2 * size - 1);

  // Reuse caller-supplied workspace; only reallocates when length grows.
  workspace.assign(len, {static_cast<T>(0.0), static_cast<T>(0.0)});
  for (size_t i = 0; i < size; ++i) {
    workspace[i] = {signal[i], static_cast<T>(0.0)};
  }

  // Convert to std::vector<std::complex<double>> for external FFT library computation
  std::vector<std::complex<double>> double_ws(len);
  for (size_t i = 0; i < len; ++i) {
    double_ws[i] = {static_cast<double>(workspace[i].real()),
                    static_cast<double>(workspace[i].imag())};
  }

  computeFFT(double_ws, false);

  // In-place |X[k]|² — no intermediate vector needed.
  for (size_t i = 0; i < len; ++i) {
    const double real_part = double_ws[i].real();
    const double imag_part = double_ws[i].imag();
    double_ws[i] = {real_part * real_part + imag_part * imag_part, 0.0};
  }

  computeFFT(double_ws, true);

  std::vector<T> result(size);
  for (size_t i = 0; i < size; ++i) {
    result[i] = static_cast<T>(double_ws[i].real());
    workspace[i] = {static_cast<T>(double_ws[i].real()), static_cast<T>(double_ws[i].imag())};
  }
  return result;
}

/**
 * @brief Convenience overload — allocates its own workspace.
 *
 * Prefer the two-argument overload in tight loops to recycle the allocation.
 *
 * @param signal Input signal vector.
 * @return The autocorrelation vector.
 */
template <typename T = real_t>
[[nodiscard]] inline std::vector<T> autocorrelate(const std::vector<T> &signal) {
  std::vector<std::complex<T>> workspace;
  return autocorrelate(signal, workspace);
}

} // namespace correlation::math
