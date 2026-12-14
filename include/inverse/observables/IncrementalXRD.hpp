/**
 * @file IncrementalXRD.hpp
 * @brief Opt-in isotropic X-Ray Diffraction I(2theta) observable derived from IncrementalPDF.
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
#include <utility>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Configuration for the opt-in IncrementalXRD observable (disabled when targets is empty).
 */
struct IncrementalXRDConfig {
  double lambda{1.5406};            ///< X-ray wavelength in Angstroms (default Cu K-alpha).
  double theta_min{10.0};           ///< Minimum 2theta angle in degrees.
  double theta_max{140.0};          ///< Maximum 2theta angle in degrees.
  double bin_width{0.5};            ///< 2theta grid spacing in degrees.
  bool use_lorch{true};             ///< Apply Lorch modification to damp r_max truncation ripples.
  std::vector<TargetCurve> targets; ///< Target I(2theta) curves (typically "Total").
};

/**
 * @brief Opt-in isotropic XRD observable using precomputed Cromer-Mann form factors and a
 * sine-Fourier kernel over partial g_ab(r) from IncrementalPDF.
 *
 * Computes:
 * I(2theta) = sum_a c_a f_a(Q)^2
 *           + 4*pi*rho_0 * sum_{a,b} c_a c_b f_a(Q) f_b(Q)
 *             * integral_0^{r_max} r * (g_{ab}(r) - 1) * (sin(Q*r)/Q) * W(r) dr
 * where Q = 4*pi*sin(theta) / lambda.
 */
class IncrementalXRD {
public:
  /**
   * @brief Creates and validates an IncrementalXRD instance.
   */
  [[nodiscard]] static std::expected<IncrementalXRD, InverseError>
  create(IncrementalXRDConfig config);

  [[nodiscard]] static constexpr std::string_view name() noexcept { return "IncrementalXRD"; }

  /**
   * @brief Precomputes the Cromer-Mann form factors and N_theta x N_r sine-transform kernel,
   * and initializes I(2theta) from @p pdf.
   */
  void initialize(const MutableCell &cell, const IncrementalPDF &pdf);

  /**
   * @brief Evaluates I(2theta) and returns delta chi^2 against the current tentative state of @p
   * pdf.
   */
  [[nodiscard]] double evaluateProposal(const IncrementalPDF &pdf);

  /**
   * @brief Commits the proposed XRD chi^2 in O(1) time.
   */
  void commitMove() noexcept;

  /**
   * @brief Reverts to the previously committed XRD chi^2 in O(1) time.
   */
  void rejectMove() noexcept;

  [[nodiscard]] bool hasActiveTargets() const noexcept { return !active_targets_.empty(); }
  [[nodiscard]] double currentChi2() const noexcept { return current_chi2_; }
  [[nodiscard]] const std::vector<double> &thetaBins() const noexcept { return theta_bins_; }

  /**
   * @brief Computes the current I(2theta) vector from @p pdf.
   */
  [[nodiscard]] std::vector<double> computeXRD(const IncrementalPDF &pdf) const;

private:
  struct ActiveTarget {
    double weight{1.0};
    std::vector<double> target_y;
    std::vector<double> inv_sigma_sq;
  };

  IncrementalXRD(IncrementalXRDConfig config, std::size_t num_theta_bins);

  [[nodiscard]] std::vector<double> precomputeFormFactors(const MutableCell &cell);
  void precomputeKernel(const std::vector<double> &q_vals, const std::vector<double> &r_bins,
                        double rho_0);
  void bindActiveTargets();
  [[nodiscard]] double computeChi2For(const std::vector<double> &xrd_vals) const noexcept;

  IncrementalXRDConfig config_;
  std::size_t num_theta_bins_{0};
  std::size_t num_r_bins_{0};
  std::vector<double> theta_bins_;
  std::vector<double> self_scatter_;
  std::vector<std::pair<std::size_t, std::size_t>> species_pairs_;
  std::vector<double> pair_form_weights_; // [pair_idx * num_theta_bins_ + theta_idx]
  std::vector<double> kernel_;            // [theta_idx * num_r_bins_ + r_idx]
  std::vector<ActiveTarget> active_targets_;

  std::vector<double> scratch_xrd_;
  double current_chi2_{0.0};
  double proposed_chi2_{0.0};
};

} // namespace correlation::inverse
