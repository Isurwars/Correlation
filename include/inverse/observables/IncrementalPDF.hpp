/**
 * @file IncrementalPDF.hpp
 * @brief Drift-free incremental Pair Distribution Function g(r) / G(r) observable.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/observables/IObservable.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <map>
#include <string>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Selects which radial distribution representation a target curve represents.
 */
enum class PdfQuantity : std::uint8_t {
  PairCorrelationG, ///< Normalized g(r) (approaches 1 at large r).
  ReducedPdfBigG    ///< Reduced G(r) = 4 * pi * rho_0 * r * (g(r) - 1).
};

/**
 * @brief Configuration for IncrementalPDF.
 */
struct IncrementalPDFConfig {
  double r_max{10.0};                                  ///< Maximum pair cutoff radius in Angstroms.
  double r_bin_width{0.05};                            ///< Histogram bin width in Angstroms.
  PdfQuantity quantity{PdfQuantity::PairCorrelationG}; ///< Target quantity type.
  std::map<std::string, double>
      pair_weights;                 ///< Ashcroft-Langreth / Faber-Ziman weights for Total.
  std::vector<TargetCurve> targets; ///< Partial ("A-B") and/or "Total" target curves.
};

/**
 * @brief Incremental g(r) / G(r) observable using exact int64_t pair counts for zero drift.
 *
 * Matches correlation::calculators::RDFCalculator bin centers, normalization, and weighting.
 */
class IncrementalPDF final : public IObservable {
public:
  /**
   * @brief Creates and validates an IncrementalPDF instance.
   */
  [[nodiscard]] static std::expected<IncrementalPDF, InverseError>
  create(IncrementalPDFConfig config);

  [[nodiscard]] std::string_view name() const noexcept override { return "IncrementalPDF"; }

  void initialize(const MutableCell &cell, const CellList &grid) override;

  [[nodiscard]] double proposeMove(const MutableCell &cell, const CellList &grid,
                                   const MoveProposal &move) override;

  void commitMove() noexcept override;
  void rejectMove() noexcept override;

  [[nodiscard]] double currentChi2() const noexcept override { return current_chi2_; }

  /**
   * @brief Returns bin centers r_k = (k + 0.5) * dr.
   */
  [[nodiscard]] const std::vector<double> &bins() const noexcept { return bin_centers_; }

  /**
   * @brief Computes the current unweighted partial g_{ab}(r) for species pair (a, b).
   */
  [[nodiscard]] std::vector<double> partialG(std::size_t species_a, std::size_t species_b) const;

  /**
   * @brief Computes the current total weighted g(r).
   */
  [[nodiscard]] std::vector<double> totalG() const;

  /**
   * @brief Computes the current total reduced G(r) = 4 * pi * rho_0 * r * (g(r) - 1).
   */
  [[nodiscard]] std::vector<double> totalReducedG() const;

  /**
   * @brief Returns raw integer pair counts H_{ab}[bin] (self-pairs doubled to match RDFCalculator).
   */
  [[nodiscard]] std::span<const std::int64_t> rawCounts(std::size_t species_a,
                                                        std::size_t species_b) const noexcept;

private:
  struct BinDelta {
    std::size_t pair_idx{0};
    std::size_t bin_idx{0};
    std::int64_t delta{0};
  };

  struct ActiveTarget {
    int pair_idx{-1}; // -1 => Total, >= 0 => upper-triangular species pair index
    double weight{1.0};
    std::vector<double> target_y;
    std::vector<double> inv_sigma_sq;
  };

  IncrementalPDF(IncrementalPDFConfig config, std::size_t num_bins);

  [[nodiscard]] std::size_t pairIndex(std::size_t sp_a, std::size_t sp_b) const noexcept;
  [[nodiscard]] double computePairG(std::size_t pair_idx, std::size_t bin_idx,
                                    std::int64_t count) const noexcept;
  [[nodiscard]] double computeTotalGAt(std::size_t bin_idx) const noexcept;
  [[nodiscard]] double computeFullChi2() const noexcept;
  [[nodiscard]] double evaluateBinChi2(std::size_t bin_idx) const noexcept;

  void initPairNormsAndWeights(const MutableCell &cell);
  void accumulateInitialPairs(const MutableCell &cell, const CellList &grid);
  void bindActiveTargets(const MutableCell &cell);

  void accumulateAtomPairs(const MutableCell &cell, const CellList &grid, std::size_t atom_idx,
                           std::uint16_t species, std::array<double, 3> pos, std::size_t skip_idx,
                           std::int64_t sign);

  IncrementalPDFConfig config_;
  std::size_t num_bins_{0};
  std::size_t num_species_{0};
  std::size_t num_pairs_{0};
  double inv_dr_{0.0};
  double r_max_sq_{0.0};
  double volume_{0.0};
  double rho_0_{0.0};

  std::vector<double> bin_centers_;
  std::vector<double> inv_r_sq_;
  std::vector<double> pair_g_norm_;  // V / (4*pi*dr*N_a*N_b) per pair
  std::vector<double> pair_weights_; // Ashcroft-Langreth weight per pair
  std::vector<std::int64_t> counts_; // [pair_idx * num_bins_ + bin_idx]
  std::vector<ActiveTarget> active_targets_;

  // Transactional proposal scratch buffers (zero per-move heap allocations)
  std::vector<BinDelta> pending_deltas_;
  std::vector<std::size_t> touched_bins_;
  double current_chi2_{0.0};
  double proposed_chi2_{0.0};
};

} // namespace correlation::inverse
