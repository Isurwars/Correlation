/**
 * @file IncrementalSQ.cpp
 * @brief Implementation of opt-in isotropic S(Q) observable via sine-Fourier transform of g(r).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/observables/IncrementalSQ.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double PI_VAL = 3.14159265358979323846;
constexpr double FOUR_PI = 4.0 * PI_VAL;
constexpr double SMALL_VAL = 1e-12;

[[nodiscard]] double lorchWindow(double radius, double r_max, bool enabled) noexcept {
  if (!enabled || r_max <= SMALL_VAL) {
    return 1.0;
  }
  const double arg = PI_VAL * radius / r_max;
  if (arg < SMALL_VAL) {
    return 1.0;
  }
  return std::sin(arg) / arg;
}

} // namespace

IncrementalSQ::IncrementalSQ(IncrementalSQConfig config, std::size_t num_q_bins)
    : config_(std::move(config)), num_q_bins_(num_q_bins), q_bins_(num_q_bins, 0.0),
      scratch_sq_(num_q_bins, 1.0) {
  for (std::size_t idx = 0; idx < num_q_bins_; ++idx) {
    q_bins_[idx] = config_.q_min + ((static_cast<double>(idx) + 0.5) * config_.q_bin_width);
  }
}

std::expected<IncrementalSQ, InverseError> IncrementalSQ::create(IncrementalSQConfig config) {
  if (!std::isfinite(config.q_min) || !std::isfinite(config.q_max) ||
      !std::isfinite(config.q_bin_width) || config.q_min < 0.0 || config.q_max <= config.q_min ||
      config.q_bin_width <= 0.0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "IncrementalSQ requires 0 <= q_min < q_max and q_bin_width > 0.",
    });
  }

  const auto num_q = std::max<std::size_t>(
      1, static_cast<std::size_t>(std::floor((config.q_max - config.q_min) / config.q_bin_width)));

  for (const auto &target : config.targets) {
    if (target.y.size() != num_q) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message = "S(Q) target curve '" + target.label + "' bin count does not match Q grid.",
      });
    }
    if (!target.sigma.empty() && target.sigma.size() != num_q) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message = "S(Q) target curve '" + target.label + "' sigma size does not match Q grid.",
      });
    }
  }

  return IncrementalSQ(std::move(config), num_q);
}

void IncrementalSQ::initialize(const MutableCell &cell, const IncrementalPDF &pdf) {
  const auto &r_bins = pdf.bins();
  num_r_bins_ = r_bins.size();
  const double rho_0 = static_cast<double>(cell.atomCount()) / cell.volume();
  double dr_bin = 0.0;
  if (num_r_bins_ >= 2) {
    dr_bin = r_bins[1] - r_bins[0];
  } else if (num_r_bins_ == 1) {
    dr_bin = 2.0 * r_bins[0];
  }
  const double r_max = (num_r_bins_ > 0) ? (r_bins.back() + (0.5 * dr_bin)) : 0.0;
  const double prefactor = FOUR_PI * rho_0 * dr_bin;

  kernel_.assign(num_q_bins_ * num_r_bins_, 0.0);
  for (std::size_t q_idx = 0; q_idx < num_q_bins_; ++q_idx) {
    const double q_val = q_bins_[q_idx];
    const std::size_t row = q_idx * num_r_bins_;
    for (std::size_t r_idx = 0; r_idx < num_r_bins_; ++r_idx) {
      const double r_val = r_bins[r_idx];
      const double window = lorchWindow(r_val, r_max, config_.use_lorch);
      const double sinc_r = (q_val > SMALL_VAL) ? (std::sin(q_val * r_val) / q_val) : r_val;
      kernel_[row + r_idx] = prefactor * r_val * sinc_r * window;
    }
  }

  active_targets_.clear();
  for (const auto &target_cfg : config_.targets) {
    ActiveTarget bound;
    bound.weight = target_cfg.weight;
    bound.target_y = target_cfg.y;
    bound.inv_sigma_sq.assign(num_q_bins_, 1.0);
    if (!target_cfg.sigma.empty()) {
      for (std::size_t q_idx = 0; q_idx < num_q_bins_; ++q_idx) {
        const double sigma_val = target_cfg.sigma[q_idx];
        bound.inv_sigma_sq[q_idx] = (sigma_val > SMALL_VAL) ? (1.0 / (sigma_val * sigma_val)) : 1.0;
      }
    }
    active_targets_.push_back(std::move(bound));
  }

  scratch_sq_ = computeSQ(pdf);
  current_chi2_ = computeChi2For(scratch_sq_);
  proposed_chi2_ = current_chi2_;
}

std::vector<double> IncrementalSQ::computeSQ(const IncrementalPDF &pdf) const {
  const auto g_total = pdf.totalG();
  std::vector<double> sq_out(num_q_bins_, 1.0);
  for (std::size_t q_idx = 0; q_idx < num_q_bins_; ++q_idx) {
    const std::size_t row = q_idx * num_r_bins_;
    double integral = 0.0;
    for (std::size_t r_idx = 0; r_idx < num_r_bins_; ++r_idx) {
      integral += kernel_[row + r_idx] * (g_total[r_idx] - 1.0);
    }
    sq_out[q_idx] = 1.0 + integral;
  }
  return sq_out;
}

double IncrementalSQ::computeChi2For(const std::vector<double> &sq_vals) const noexcept {
  double total = 0.0;
  for (const auto &target : active_targets_) {
    for (std::size_t q_idx = 0; q_idx < num_q_bins_; ++q_idx) {
      const double diff = sq_vals[q_idx] - target.target_y[q_idx];
      total += target.weight * diff * diff * target.inv_sigma_sq[q_idx];
    }
  }
  return total;
}

double IncrementalSQ::evaluateProposal(const IncrementalPDF &pdf) {
  if (active_targets_.empty()) {
    proposed_chi2_ = current_chi2_;
    return 0.0;
  }
  scratch_sq_ = computeSQ(pdf);
  proposed_chi2_ = computeChi2For(scratch_sq_);
  return proposed_chi2_ - current_chi2_;
}

void IncrementalSQ::commitMove() noexcept { current_chi2_ = proposed_chi2_; }

void IncrementalSQ::rejectMove() noexcept { proposed_chi2_ = current_chi2_; }

} // namespace correlation::inverse
