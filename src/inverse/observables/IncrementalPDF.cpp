/**
 * @file IncrementalPDF.cpp
 * @brief Implementation of drift-free incremental g(r) / G(r) observable.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/observables/IncrementalPDF.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double MIN_RADIUS = 1e-9;
constexpr double FOUR_PI = 4.0 * 3.14159265358979323846;

[[nodiscard]] std::string makePairKey(const std::vector<std::string> &symbols,
                                      std::size_t first_idx, std::size_t second_idx) {
  return symbols[first_idx] + "-" + symbols[second_idx];
}

[[nodiscard]] int resolveTargetPairIndex(const std::string &label,
                                         const std::vector<std::string> &symbols) {
  if (label == "Total" || label == "total") {
    return -1;
  }
  const std::size_t num_species = symbols.size();
  std::size_t pair_idx = 0;
  for (std::size_t sp_a = 0; sp_a < num_species; ++sp_a) {
    for (std::size_t sp_b = sp_a; sp_b < num_species; ++sp_b) {
      if (label == makePairKey(symbols, sp_a, sp_b) || label == makePairKey(symbols, sp_b, sp_a)) {
        return static_cast<int>(pair_idx);
      }
      ++pair_idx;
    }
  }
  return -2;
}

[[nodiscard]] double toTargetQuantity(double g_val, double radius, double rho_0,
                                      PdfQuantity quantity) noexcept {
  if (quantity != PdfQuantity::ReducedPdfBigG) {
    return g_val;
  }
  if (radius < MIN_RADIUS) {
    return 0.0;
  }
  return FOUR_PI * rho_0 * radius * (g_val - 1.0);
}

} // namespace

IncrementalPDF::IncrementalPDF(IncrementalPDFConfig config, std::size_t num_bins)
    : config_(std::move(config)), num_bins_(num_bins), inv_dr_(1.0 / config_.r_bin_width),
      r_max_sq_(config_.r_max * config_.r_max), bin_centers_(num_bins, 0.0),
      inv_r_sq_(num_bins, 0.0) {
  for (std::size_t k = 0; k < num_bins_; ++k) {
    const double r_k = (static_cast<double>(k) + 0.5) * config_.r_bin_width;
    bin_centers_[k] = r_k;
    inv_r_sq_[k] = (r_k >= MIN_RADIUS) ? (1.0 / (r_k * r_k)) : 0.0;
  }
  pending_deltas_.reserve(256);
  touched_bins_.reserve(256);
}

std::expected<IncrementalPDF, InverseError> IncrementalPDF::create(IncrementalPDFConfig config) {
  if (!std::isfinite(config.r_max) || config.r_max <= 0.0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "IncrementalPDF r_max must be positive.",
    });
  }
  if (!std::isfinite(config.r_bin_width) || config.r_bin_width <= 0.0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "IncrementalPDF r_bin_width must be positive.",
    });
  }
  const auto num_bins = static_cast<std::size_t>(std::floor(config.r_max / config.r_bin_width));
  if (num_bins == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "IncrementalPDF r_max / r_bin_width yields 0 bins.",
    });
  }

  for (const auto &target : config.targets) {
    if (target.y.size() != num_bins) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message =
              "Target curve '" + target.label + "' bin count does not match r_max / r_bin_width.",
      });
    }
    if (!target.sigma.empty() && target.sigma.size() != num_bins) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message = "Target curve '" + target.label + "' sigma size does not match bin count.",
      });
    }
  }

  return IncrementalPDF(std::move(config), num_bins);
}

std::size_t IncrementalPDF::pairIndex(std::size_t sp_a, std::size_t sp_b) const noexcept {
  if (sp_a > sp_b) {
    std::swap(sp_a, sp_b);
  }
  return (sp_a * num_species_) - ((sp_a * (sp_a - 1)) / 2) + (sp_b - sp_a);
}

void IncrementalPDF::initPairNormsAndWeights(const MutableCell &cell) {
  const auto &symbols = cell.elementSymbols();
  const auto sp_counts = cell.speciesCounts();
  const auto total_n = static_cast<double>(cell.atomCount());
  const bool use_default_weights = config_.pair_weights.empty();

  for (std::size_t sp_a = 0; sp_a < num_species_; ++sp_a) {
    for (std::size_t sp_b = sp_a; sp_b < num_species_; ++sp_b) {
      const std::size_t p_idx = pairIndex(sp_a, sp_b);
      const auto n_a = static_cast<double>(sp_counts[sp_a]);
      const auto n_b = static_cast<double>(sp_counts[sp_b]);
      if (n_a > 0.0 && n_b > 0.0) {
        pair_g_norm_[p_idx] = volume_ / (FOUR_PI * config_.r_bin_width * n_a * n_b);
      }
      if (use_default_weights) {
        const double c_a = n_a / total_n;
        const double c_b = n_b / total_n;
        pair_weights_[p_idx] = (sp_a == sp_b) ? (c_a * c_a) : (2.0 * c_a * c_b);
      } else {
        auto iter = config_.pair_weights.find(makePairKey(symbols, sp_a, sp_b));
        if (iter == config_.pair_weights.end()) {
          iter = config_.pair_weights.find(makePairKey(symbols, sp_b, sp_a));
        }
        pair_weights_[p_idx] = (iter != config_.pair_weights.end()) ? iter->second : 0.0;
      }
    }
  }
}

void IncrementalPDF::accumulateInitialPairs(const MutableCell &cell, const CellList &grid) {
  const auto sp_span = cell.species();
  const std::size_t n_atoms = cell.atomCount();
  for (std::size_t i = 0; i < n_atoms; ++i) {
    const auto pos_i = cell.position(i);
    const std::uint16_t sp_i = sp_span[i];
    grid.forEachCandidate(cell, pos_i, [&](std::size_t neigh_idx) noexcept {
      if (neigh_idx <= i) {
        return;
      }
      const double dist_sq = cell.minImageDistanceSq(pos_i, cell.position(neigh_idx));
      if (dist_sq <= 0.0 || dist_sq >= r_max_sq_) {
        return;
      }
      const auto bin = static_cast<std::size_t>(std::sqrt(dist_sq) * inv_dr_);
      if (bin >= num_bins_) {
        return;
      }
      const std::uint16_t sp_j = sp_span[neigh_idx];
      const std::size_t p_idx = pairIndex(sp_i, sp_j);
      const std::int64_t mult = (sp_i == sp_j) ? 2 : 1;
      counts_[(p_idx * num_bins_) + bin] += mult;
    });
  }
}

void IncrementalPDF::bindActiveTargets(const MutableCell &cell) {
  const auto &symbols = cell.elementSymbols();
  active_targets_.clear();
  for (const auto &target_cfg : config_.targets) {
    const int p_idx = resolveTargetPairIndex(target_cfg.label, symbols);
    if (p_idx == -2) {
      continue;
    }
    ActiveTarget bound;
    bound.pair_idx = p_idx;
    bound.weight = target_cfg.weight;
    bound.target_y = target_cfg.y;
    bound.inv_sigma_sq.assign(num_bins_, 1.0);
    if (!target_cfg.sigma.empty()) {
      for (std::size_t k = 0; k < num_bins_; ++k) {
        const double sigma_val = target_cfg.sigma[k];
        bound.inv_sigma_sq[k] = (sigma_val > 1e-12) ? (1.0 / (sigma_val * sigma_val)) : 1.0;
      }
    }
    active_targets_.push_back(std::move(bound));
  }
}

void IncrementalPDF::initialize(const MutableCell &cell, const CellList &grid) {
  num_species_ = cell.speciesCount();
  num_pairs_ = (num_species_ * (num_species_ + 1)) / 2;
  volume_ = cell.volume();
  rho_0_ = static_cast<double>(cell.atomCount()) / volume_;

  counts_.assign(num_pairs_ * num_bins_, 0);
  pair_g_norm_.assign(num_pairs_, 0.0);
  pair_weights_.assign(num_pairs_, 0.0);

  initPairNormsAndWeights(cell);
  accumulateInitialPairs(cell, grid);
  bindActiveTargets(cell);

  pending_deltas_.clear();
  touched_bins_.clear();
  current_chi2_ = computeFullChi2();
  proposed_chi2_ = current_chi2_;
}

void IncrementalPDF::accumulateAtomPairs(const MutableCell &cell, const CellList &grid,
                                         std::size_t atom_idx, std::uint16_t species,
                                         std::array<double, 3> pos, std::size_t skip_idx,
                                         std::int64_t sign) {
  const auto sp_span = cell.species();
  grid.forEachCandidate(cell, pos, [&](std::size_t neigh_idx) {
    if (neigh_idx == atom_idx || neigh_idx == skip_idx) {
      return;
    }
    const double dist_sq = cell.minImageDistanceSq(pos, cell.position(neigh_idx));
    if (dist_sq <= 0.0 || dist_sq >= r_max_sq_) {
      return;
    }
    const auto bin = static_cast<std::size_t>(std::sqrt(dist_sq) * inv_dr_);
    if (bin >= num_bins_) {
      return;
    }
    const std::uint16_t sp_j = sp_span[neigh_idx];
    const std::size_t p_idx = pairIndex(species, sp_j);
    const std::int64_t mult = (species == sp_j) ? 2 : 1;
    pending_deltas_.push_back({.pair_idx = p_idx, .bin_idx = bin, .delta = sign * mult});
    touched_bins_.push_back(bin);
  });
}

double IncrementalPDF::proposeMove(const MutableCell &cell, const CellList &grid,
                                   const MoveProposal &move) {
  pending_deltas_.clear();
  touched_bins_.clear();

  if (move.is_swap) {
    if (move.old_species == move.new_species) {
      proposed_chi2_ = current_chi2_;
      return 0.0;
    }
    const auto pos_a = cell.position(move.atom_index);
    const auto pos_b = cell.position(move.swap_partner);
    accumulateAtomPairs(cell, grid, move.atom_index, move.old_species, pos_a, move.swap_partner,
                        -1);
    accumulateAtomPairs(cell, grid, move.atom_index, move.new_species, pos_a, move.swap_partner, 1);
    accumulateAtomPairs(cell, grid, move.swap_partner, move.new_species, pos_b, move.atom_index,
                        -1);
    accumulateAtomPairs(cell, grid, move.swap_partner, move.old_species, pos_b, move.atom_index, 1);
  } else {
    constexpr std::size_t NO_SKIP = std::numeric_limits<std::size_t>::max();
    accumulateAtomPairs(cell, grid, move.atom_index, move.old_species, move.old_pos, NO_SKIP, -1);
    accumulateAtomPairs(cell, grid, move.atom_index, move.old_species, move.new_pos, NO_SKIP, 1);
  }

  if (pending_deltas_.empty() || active_targets_.empty()) {
    for (const auto &entry : pending_deltas_) {
      counts_[(entry.pair_idx * num_bins_) + entry.bin_idx] += entry.delta;
    }
    proposed_chi2_ = current_chi2_;
    return 0.0;
  }

  std::ranges::sort(touched_bins_);
  const auto unique_end = std::ranges::unique(touched_bins_).begin();
  touched_bins_.erase(unique_end, touched_bins_.end());

  double old_partial_chi2 = 0.0;
  for (const std::size_t bin : touched_bins_) {
    old_partial_chi2 += evaluateBinChi2(bin);
  }

  for (const auto &entry : pending_deltas_) {
    counts_[(entry.pair_idx * num_bins_) + entry.bin_idx] += entry.delta;
  }

  double new_partial_chi2 = 0.0;
  for (const std::size_t bin : touched_bins_) {
    new_partial_chi2 += evaluateBinChi2(bin);
  }

  const double delta_chi2 = new_partial_chi2 - old_partial_chi2;
  proposed_chi2_ = current_chi2_ + delta_chi2;
  return delta_chi2;
}

void IncrementalPDF::commitMove() noexcept {
  current_chi2_ = proposed_chi2_;
  pending_deltas_.clear();
  touched_bins_.clear();
}

void IncrementalPDF::rejectMove() noexcept {
  for (const auto &entry : pending_deltas_) {
    counts_[(entry.pair_idx * num_bins_) + entry.bin_idx] -= entry.delta;
  }
  proposed_chi2_ = current_chi2_;
  pending_deltas_.clear();
  touched_bins_.clear();
}

double IncrementalPDF::computePairG(std::size_t pair_idx, std::size_t bin_idx,
                                    std::int64_t count) const noexcept {
  return static_cast<double>(count) * pair_g_norm_[pair_idx] * inv_r_sq_[bin_idx];
}

double IncrementalPDF::computeTotalGAt(std::size_t bin_idx) const noexcept {
  double total = 0.0;
  for (std::size_t pair_idx = 0; pair_idx < num_pairs_; ++pair_idx) {
    const double weight = pair_weights_[pair_idx];
    if (weight != 0.0) {
      total += weight * computePairG(pair_idx, bin_idx, counts_[(pair_idx * num_bins_) + bin_idx]);
    }
  }
  return total;
}

double IncrementalPDF::evaluateBinChi2(std::size_t bin_idx) const noexcept {
  double sum = 0.0;
  const double r_k = bin_centers_[bin_idx];
  for (const auto &target : active_targets_) {
    const double g_val =
        (target.pair_idx < 0)
            ? computeTotalGAt(bin_idx)
            : computePairG(
                  static_cast<std::size_t>(target.pair_idx), bin_idx,
                  counts_[(static_cast<std::size_t>(target.pair_idx) * num_bins_) + bin_idx]);
    const double calc_val = toTargetQuantity(g_val, r_k, rho_0_, config_.quantity);
    const double diff = calc_val - target.target_y[bin_idx];
    sum += target.weight * diff * diff * target.inv_sigma_sq[bin_idx];
  }
  return sum;
}

double IncrementalPDF::computeFullChi2() const noexcept {
  double total = 0.0;
  for (std::size_t k = 0; k < num_bins_; ++k) {
    total += evaluateBinChi2(k);
  }
  return total;
}

std::vector<double> IncrementalPDF::partialG(std::size_t species_a, std::size_t species_b) const {
  const std::size_t p_idx = pairIndex(species_a, species_b);
  std::vector<double> out(num_bins_, 0.0);
  for (std::size_t k = 0; k < num_bins_; ++k) {
    out[k] = computePairG(p_idx, k, counts_[(p_idx * num_bins_) + k]);
  }
  return out;
}

std::vector<double> IncrementalPDF::totalG() const {
  std::vector<double> out(num_bins_, 0.0);
  for (std::size_t k = 0; k < num_bins_; ++k) {
    out[k] = computeTotalGAt(k);
  }
  return out;
}

std::vector<double> IncrementalPDF::totalReducedG() const {
  std::vector<double> out(num_bins_, 0.0);
  for (std::size_t k = 0; k < num_bins_; ++k) {
    const double r_k = bin_centers_[k];
    if (r_k >= MIN_RADIUS) {
      out[k] = FOUR_PI * rho_0_ * r_k * (computeTotalGAt(k) - 1.0);
    }
  }
  return out;
}

std::span<const std::int64_t> IncrementalPDF::rawCounts(std::size_t species_a,
                                                        std::size_t species_b) const noexcept {
  const std::size_t p_idx = pairIndex(species_a, species_b);
  return {counts_.data() + (p_idx * num_bins_), num_bins_};
}

} // namespace correlation::inverse
