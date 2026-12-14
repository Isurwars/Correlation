/**
 * @file IncrementalSQ.hpp
 * @brief Opt-in isotropic Structure Factor S(Q) observable derived from IncrementalPDF g(r).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/observables/IObservable.hpp"
#include "inverse/observables/IncrementalPDF.hpp"

#include <cstddef>
#include <expected>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Configuration for the opt-in IncrementalSQ observable (disabled when targets is empty).
 */
struct IncrementalSQConfig {
  double q_min{0.5};                ///< Minimum momentum transfer Q in Angstrom^-1.
  double q_max{15.0};               ///< Maximum momentum transfer Q in Angstrom^-1.
  double q_bin_width{0.1};          ///< Q-grid spacing in Angstrom^-1.
  bool use_lorch{true};             ///< Apply Lorch modification to damp r_max truncation ripples.
  std::vector<TargetCurve> targets; ///< Target S(Q) curves (typically "Total").
};

/**
 * @brief Opt-in isotropic S(Q) observable using a precomputed sine-Fourier kernel over g(r).
 *
 * Computes S(Q) = 1 + 4*pi*rho_0 * integral_0^{r_max} r * (g(r) - 1) * (sin(Q*r)/Q) * W(r) dr
 * directly from IncrementalPDF::totalG(), avoiding any extra O(N^2) pair loop.
 */
class IncrementalSQ {
public:
  /**
   * @brief Creates and validates an IncrementalSQ instance.
   */
  [[nodiscard]] static std::expected<IncrementalSQ, InverseError>
  create(IncrementalSQConfig config);

  [[nodiscard]] static constexpr std::string_view name() noexcept { return "IncrementalSQ"; }

  /**
   * @brief Precomputes the N_Q x N_r sine-transform kernel and initializes S(Q) from @p pdf.
   */
  void initialize(const MutableCell &cell, const IncrementalPDF &pdf);

  /**
   * @brief Evaluates S(Q) and returns delta chi^2 against the current tentative state of @p pdf.
   */
  [[nodiscard]] double evaluateProposal(const IncrementalPDF &pdf);

  /**
   * @brief Commits the proposed S(Q) chi^2 in O(1) time.
   */
  void commitMove() noexcept;

  /**
   * @brief Reverts to the previously committed S(Q) chi^2 in O(1) time.
   */
  void rejectMove() noexcept;

  [[nodiscard]] bool hasActiveTargets() const noexcept { return !active_targets_.empty(); }
  [[nodiscard]] double currentChi2() const noexcept { return current_chi2_; }
  [[nodiscard]] const std::vector<double> &qBins() const noexcept { return q_bins_; }

  /**
   * @brief Computes the current S(Q) vector from @p pdf.
   */
  [[nodiscard]] std::vector<double> computeSQ(const IncrementalPDF &pdf) const;

private:
  struct ActiveTarget {
    double weight{1.0};
    std::vector<double> target_y;
    std::vector<double> inv_sigma_sq;
  };

  IncrementalSQ(IncrementalSQConfig config, std::size_t num_q_bins);

  [[nodiscard]] double computeChi2For(const std::vector<double> &sq_vals) const noexcept;

  IncrementalSQConfig config_;
  std::size_t num_q_bins_{0};
  std::size_t num_r_bins_{0};
  std::vector<double> q_bins_;
  std::vector<double> kernel_; // [q_idx * num_r_bins_ + r_idx]
  std::vector<ActiveTarget> active_targets_;

  std::vector<double> scratch_sq_;
  double current_chi2_{0.0};
  double proposed_chi2_{0.0};
};

} // namespace correlation::inverse
