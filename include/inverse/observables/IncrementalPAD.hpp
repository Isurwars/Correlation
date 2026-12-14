/**
 * @file IncrementalPAD.hpp
 * @brief Drift-free incremental Plane-Angle Distribution (PAD) observable.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "inverse/InverseError.hpp"
#include "inverse/observables/IObservable.hpp"
#include "inverse/state/BondedNeighborList.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <span>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Configuration for IncrementalPAD.
 */
struct IncrementalPADConfig {
  double angle_bin_width{1.0};      ///< Angular bin width in degrees over [0, 180].
  std::vector<TargetCurve> targets; ///< Partial ("A-B-C", B=center) and/or "Total" target curves.
};

/**
 * @brief Incremental Plane-Angle Distribution observable using exact int64_t triplet counts.
 *
 * Matches correlation::calculators::PADCalculator binning, triplet naming (wing1-center-wing2),
 * and global 1 / (total_counts * bin_width) normalization.
 */
class IncrementalPAD {
public:
  /**
   * @brief Creates and validates an IncrementalPAD instance.
   */
  [[nodiscard]] static std::expected<IncrementalPAD, InverseError>
  create(IncrementalPADConfig config);

  [[nodiscard]] static constexpr std::string_view name() noexcept { return "IncrementalPAD"; }

  /**
   * @brief Initializes triplet counts from committed MutableCell and BondedNeighborList.
   */
  void initialize(const MutableCell &cell, const BondedNeighborList &bonds);

  /**
   * @brief Evaluates delta chi^2 for the move currently pending in @p bonds.
   */
  [[nodiscard]] double proposeMove(const MutableCell &cell, const BondedNeighborList &bonds);

  /**
   * @brief Commits the buffered triplet deltas in O(1) time.
   */
  void commitMove() noexcept;

  /**
   * @brief Reverses the buffered triplet deltas in O(delta_size) time.
   */
  void rejectMove() noexcept;

  [[nodiscard]] double currentChi2() const noexcept { return current_chi2_; }
  [[nodiscard]] std::int64_t totalTripletCount() const noexcept { return total_triplet_count_; }

  /**
   * @brief Returns angular bin centers (k + 0.5) * bin_width in degrees.
   */
  [[nodiscard]] const std::vector<double> &bins() const noexcept { return bin_centers_; }

  /**
   * @brief Computes normalized partial PAD(theta) for triplet wing1-center-wing2.
   */
  [[nodiscard]] std::vector<double> partialPAD(std::size_t wing_a, std::size_t center,
                                               std::size_t wing_b) const;

  /**
   * @brief Computes normalized total PAD(theta).
   */
  [[nodiscard]] std::vector<double> totalPAD() const;

  /**
   * @brief Returns raw integer triplet counts for wing1-center-wing2.
   */
  [[nodiscard]] std::span<const std::int64_t> rawCounts(std::size_t wing_a, std::size_t center,
                                                        std::size_t wing_b) const noexcept;

private:
  struct TripletDelta {
    std::size_t triplet_idx{0};
    std::size_t bin_idx{0};
    std::int64_t delta{0};
  };

  struct ActiveTarget {
    int triplet_idx{-1}; // -1 => Total, >= 0 => specific triplet index
    double weight{1.0};
    std::vector<double> target_y;
    std::vector<double> inv_sigma_sq;
  };

  IncrementalPAD(IncrementalPADConfig config, std::size_t num_bins);

  [[nodiscard]] std::size_t pairIndex(std::size_t sp_a, std::size_t sp_b) const noexcept;
  [[nodiscard]] std::size_t tripletIndex(std::size_t wing_a, std::size_t center,
                                         std::size_t wing_b) const noexcept;
  [[nodiscard]] std::size_t angleToBin(std::array<double, 3> vec_a,
                                       std::array<double, 3> vec_b) const noexcept;

  void bindActiveTargets(const MutableCell &cell);
  void accumulateCenterTriplets(std::uint16_t center_sp, std::span<const BondEntry> neighs,
                                std::span<const std::uint16_t> species_map, std::int64_t sign);
  void proposeDisplacement(const MutableCell &cell, const BondedNeighborList &bonds);
  void proposeSwap(const MutableCell &cell, const BondedNeighborList &bonds);
  void recordDelta(std::size_t triplet_idx, std::size_t bin_idx, std::int64_t delta);

  [[nodiscard]] double computeBinChi2(std::size_t bin_idx, double norm_factor) const noexcept;
  [[nodiscard]] double computeFullChi2() const noexcept;

  IncrementalPADConfig config_;
  std::size_t num_bins_{0};
  std::size_t num_species_{0};
  std::size_t num_wing_pairs_{0};
  std::size_t num_triplets_{0};
  double inv_bin_width_{0.0};

  std::vector<double> bin_centers_;
  std::vector<std::int64_t> counts_;        // [triplet_idx * num_bins_ + bin_idx]
  std::vector<std::int64_t> total_per_bin_; // [bin_idx]
  std::int64_t total_triplet_count_{0};
  std::vector<ActiveTarget> active_targets_;

  // Scratch buffers
  std::vector<TripletDelta> pending_deltas_;
  std::vector<std::size_t> touched_bins_;
  std::int64_t pending_total_delta_{0};
  std::vector<std::size_t> affected_centers_;
  std::vector<BondEntry> scratch_neighs_;
  std::vector<std::uint16_t> scratch_species_;
  double current_chi2_{0.0};
  double proposed_chi2_{0.0};
};

} // namespace correlation::inverse
