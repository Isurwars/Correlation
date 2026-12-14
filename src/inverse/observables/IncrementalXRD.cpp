/**
 * @file IncrementalXRD.cpp
 * @brief Implementation of opt-in isotropic XRD I(2theta) observable via Cromer-Mann form factors
 * and sine-Fourier transform of partial g_ab(r).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/observables/IncrementalXRD.hpp"
#include "calculators/scattering/XRDCalculator.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double PI_VAL = 3.14159265358979323846;
constexpr double FOUR_PI = 4.0 * PI_VAL;
constexpr double DEG_TO_RAD = PI_VAL / 180.0;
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

[[nodiscard]] double twoThetaToQ(double two_theta_deg, double lambda) noexcept {
  const double theta_rad = 0.5 * two_theta_deg * DEG_TO_RAD;
  return FOUR_PI * std::sin(theta_rad) / lambda;
}

} // namespace

IncrementalXRD::IncrementalXRD(IncrementalXRDConfig config, std::size_t num_theta_bins)
    : config_(std::move(config)), num_theta_bins_(num_theta_bins), theta_bins_(num_theta_bins, 0.0),
      self_scatter_(num_theta_bins, 0.0), scratch_xrd_(num_theta_bins, 0.0) {
  for (std::size_t idx = 0; idx < num_theta_bins_; ++idx) {
    theta_bins_[idx] = config_.theta_min + ((static_cast<double>(idx) + 0.5) * config_.bin_width);
  }
}

std::expected<IncrementalXRD, InverseError> IncrementalXRD::create(IncrementalXRDConfig config) {
  if (!std::isfinite(config.lambda) || !std::isfinite(config.theta_min) ||
      !std::isfinite(config.theta_max) || !std::isfinite(config.bin_width) ||
      config.lambda <= 0.0 || config.theta_min < 0.0 || config.theta_max <= config.theta_min ||
      config.theta_max > 180.0 || config.bin_width <= 0.0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "IncrementalXRD requires lambda > 0, 0 <= theta_min < theta_max <= 180, and "
                   "bin_width > 0.",
    });
  }

  const auto num_theta =
      std::max<std::size_t>(1, static_cast<std::size_t>(std::floor(
                                   (config.theta_max - config.theta_min) / config.bin_width)));

  for (const auto &target : config.targets) {
    if (target.y.size() != num_theta) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message =
              "XRD target curve '" + target.label + "' bin count does not match 2theta grid.",
      });
    }
    if (!target.sigma.empty() && target.sigma.size() != num_theta) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message =
              "XRD target curve '" + target.label + "' sigma size does not match 2theta grid.",
      });
    }
  }

  return IncrementalXRD(std::move(config), num_theta);
}

std::vector<double> IncrementalXRD::precomputeFormFactors(const MutableCell &cell) {
  const auto &symbols = cell.elementSymbols();
  const auto counts = cell.speciesCounts();
  const std::size_t num_species = symbols.size();
  const auto num_atoms = static_cast<double>(cell.atomCount());
  std::vector<double> conc(num_species, 0.0);
  for (std::size_t sp_id = 0; sp_id < num_species; ++sp_id) {
    conc[sp_id] = (num_atoms > 0.0) ? (static_cast<double>(counts[sp_id]) / num_atoms) : 0.0;
  }

  std::vector<double> q_vals(num_theta_bins_, 0.0);
  std::vector<double> form_factors(num_species * num_theta_bins_, 0.0);
  self_scatter_.assign(num_theta_bins_, 0.0);

  for (std::size_t t_idx = 0; t_idx < num_theta_bins_; ++t_idx) {
    const double q_val = twoThetaToQ(theta_bins_[t_idx], config_.lambda);
    q_vals[t_idx] = q_val;
    double self_sum = 0.0;
    for (std::size_t sp_id = 0; sp_id < num_species; ++sp_id) {
      const auto f_val = static_cast<double>(calculators::XRDCalculator::getAtomicFormFactor(
          symbols[sp_id], static_cast<real_t>(q_val)));
      form_factors[(sp_id * num_theta_bins_) + t_idx] = f_val;
      self_sum += conc[sp_id] * f_val * f_val;
    }
    self_scatter_[t_idx] = self_sum;
  }

  species_pairs_.clear();
  for (std::size_t sp_a = 0; sp_a < num_species; ++sp_a) {
    for (std::size_t sp_b = sp_a; sp_b < num_species; ++sp_b) {
      species_pairs_.emplace_back(sp_a, sp_b);
    }
  }
  pair_form_weights_.assign(species_pairs_.size() * num_theta_bins_, 0.0);
  for (std::size_t pair_idx = 0; pair_idx < species_pairs_.size(); ++pair_idx) {
    const auto [sp_a, sp_b] = species_pairs_[pair_idx];
    const double mult = (sp_a == sp_b) ? 1.0 : 2.0;
    const double conc_prod = mult * conc[sp_a] * conc[sp_b];
    for (std::size_t t_idx = 0; t_idx < num_theta_bins_; ++t_idx) {
      const double f_a = form_factors[(sp_a * num_theta_bins_) + t_idx];
      const double f_b = form_factors[(sp_b * num_theta_bins_) + t_idx];
      pair_form_weights_[(pair_idx * num_theta_bins_) + t_idx] = conc_prod * f_a * f_b;
    }
  }
  return q_vals;
}

void IncrementalXRD::precomputeKernel(const std::vector<double> &q_vals,
                                      const std::vector<double> &r_bins, double rho_0) {
  num_r_bins_ = r_bins.size();
  double dr_bin = 0.0;
  if (num_r_bins_ >= 2) {
    dr_bin = r_bins[1] - r_bins[0];
  } else if (num_r_bins_ == 1) {
    dr_bin = 2.0 * r_bins[0];
  }
  const double r_max = (num_r_bins_ > 0) ? (r_bins.back() + (0.5 * dr_bin)) : 0.0;
  const double prefactor = FOUR_PI * rho_0 * dr_bin;

  kernel_.assign(num_theta_bins_ * num_r_bins_, 0.0);
  for (std::size_t t_idx = 0; t_idx < num_theta_bins_; ++t_idx) {
    const double q_val = q_vals[t_idx];
    const std::size_t row = t_idx * num_r_bins_;
    for (std::size_t r_idx = 0; r_idx < num_r_bins_; ++r_idx) {
      const double r_val = r_bins[r_idx];
      const double window = lorchWindow(r_val, r_max, config_.use_lorch);
      const double sinc_r = (q_val > SMALL_VAL) ? (std::sin(q_val * r_val) / q_val) : r_val;
      kernel_[row + r_idx] = prefactor * r_val * sinc_r * window;
    }
  }
}

void IncrementalXRD::bindActiveTargets() {
  active_targets_.clear();
  for (const auto &target_cfg : config_.targets) {
    ActiveTarget bound;
    bound.weight = target_cfg.weight;
    bound.target_y = target_cfg.y;
    bound.inv_sigma_sq.assign(num_theta_bins_, 1.0);
    if (!target_cfg.sigma.empty()) {
      for (std::size_t t_idx = 0; t_idx < num_theta_bins_; ++t_idx) {
        const double sigma_val = target_cfg.sigma[t_idx];
        bound.inv_sigma_sq[t_idx] = (sigma_val > SMALL_VAL) ? (1.0 / (sigma_val * sigma_val)) : 1.0;
      }
    }
    active_targets_.push_back(std::move(bound));
  }
}

void IncrementalXRD::initialize(const MutableCell &cell, const IncrementalPDF &pdf) {
  const double rho_0 = static_cast<double>(cell.atomCount()) / cell.volume();
  const auto q_vals = precomputeFormFactors(cell);
  precomputeKernel(q_vals, pdf.bins(), rho_0);
  bindActiveTargets();

  scratch_xrd_ = computeXRD(pdf);
  current_chi2_ = computeChi2For(scratch_xrd_);
  proposed_chi2_ = current_chi2_;
}

std::vector<double> IncrementalXRD::computeXRD(const IncrementalPDF &pdf) const {
  std::vector<double> xrd_out = self_scatter_;
  for (std::size_t pair_idx = 0; pair_idx < species_pairs_.size(); ++pair_idx) {
    const auto [sp_a, sp_b] = species_pairs_[pair_idx];
    const auto g_ab = pdf.partialG(sp_a, sp_b);
    const std::size_t w_offset = pair_idx * num_theta_bins_;
    for (std::size_t t_idx = 0; t_idx < num_theta_bins_; ++t_idx) {
      const double pair_w = pair_form_weights_[w_offset + t_idx];
      if (std::abs(pair_w) <= SMALL_VAL) {
        continue;
      }
      const std::size_t row = t_idx * num_r_bins_;
      double integral = 0.0;
      for (std::size_t r_idx = 0; r_idx < num_r_bins_; ++r_idx) {
        integral += kernel_[row + r_idx] * (g_ab[r_idx] - 1.0);
      }
      xrd_out[t_idx] += pair_w * integral;
    }
  }
  return xrd_out;
}

double IncrementalXRD::computeChi2For(const std::vector<double> &xrd_vals) const noexcept {
  double total = 0.0;
  for (const auto &target : active_targets_) {
    for (std::size_t t_idx = 0; t_idx < num_theta_bins_; ++t_idx) {
      const double diff = xrd_vals[t_idx] - target.target_y[t_idx];
      total += target.weight * diff * diff * target.inv_sigma_sq[t_idx];
    }
  }
  return total;
}

double IncrementalXRD::evaluateProposal(const IncrementalPDF &pdf) {
  if (active_targets_.empty()) {
    proposed_chi2_ = current_chi2_;
    return 0.0;
  }
  scratch_xrd_ = computeXRD(pdf);
  proposed_chi2_ = computeChi2For(scratch_xrd_);
  return proposed_chi2_ - current_chi2_;
}

void IncrementalXRD::commitMove() noexcept { current_chi2_ = proposed_chi2_; }

void IncrementalXRD::rejectMove() noexcept { proposed_chi2_ = current_chi2_; }

} // namespace correlation::inverse
