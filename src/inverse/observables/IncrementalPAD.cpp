/**
 * @file IncrementalPAD.cpp
 * @brief Implementation of drift-free incremental Plane-Angle Distribution observable.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/observables/IncrementalPAD.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double MAX_ANGLE_DEG = 180.0;
constexpr double RAD_TO_DEG = 180.0 / 3.14159265358979323846;

[[nodiscard]] std::array<double, 3> negateVec(std::array<double, 3> vec) noexcept {
  return {-vec[0], -vec[1], -vec[2]};
}

[[nodiscard]] std::string makeTripletKey(const std::vector<std::string> &symbols,
                                         std::size_t wing_first, std::size_t center,
                                         std::size_t wing_second) {
  return symbols[wing_first] + "-" + symbols[center] + "-" + symbols[wing_second];
}

[[nodiscard]] int resolveTargetTripletIndex(const std::string &label,
                                            const std::vector<std::string> &symbols) {
  if (label == "Total" || label == "total") {
    return -1;
  }
  const std::size_t num_sp = symbols.size();
  std::size_t idx = 0;
  for (std::size_t center = 0; center < num_sp; ++center) {
    for (std::size_t wing_a = 0; wing_a < num_sp; ++wing_a) {
      for (std::size_t wing_b = wing_a; wing_b < num_sp; ++wing_b) {
        if (label == makeTripletKey(symbols, wing_a, center, wing_b) ||
            label == makeTripletKey(symbols, wing_b, center, wing_a)) {
          return static_cast<int>(idx);
        }
        ++idx;
      }
    }
  }
  return -2;
}

[[nodiscard]] const BondEntry *findBondTo(std::span<const BondEntry> list,
                                          std::size_t target) noexcept {
  for (const auto &entry : list) {
    if (entry.neighbor == target) {
      return &entry;
    }
  }
  return nullptr;
}

} // namespace

IncrementalPAD::IncrementalPAD(IncrementalPADConfig config, std::size_t num_bins)
    : config_(std::move(config)), num_bins_(num_bins),
      inv_bin_width_(1.0 / config_.angle_bin_width), bin_centers_(num_bins, 0.0) {
  for (std::size_t k = 0; k < num_bins_; ++k) {
    bin_centers_[k] = (static_cast<double>(k) + 0.5) * config_.angle_bin_width;
  }
  pending_deltas_.reserve(256);
  touched_bins_.reserve(128);
  affected_centers_.reserve(64);
  scratch_neighs_.reserve(32);
}

std::expected<IncrementalPAD, InverseError> IncrementalPAD::create(IncrementalPADConfig config) {
  if (!std::isfinite(config.angle_bin_width) || config.angle_bin_width <= 0.0 ||
      config.angle_bin_width > MAX_ANGLE_DEG) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "IncrementalPAD angle_bin_width must be in (0, 180].",
    });
  }
  const auto num_bins = std::max<std::size_t>(
      1, static_cast<std::size_t>(std::ceil(MAX_ANGLE_DEG / config.angle_bin_width)));

  for (const auto &target : config.targets) {
    if (target.y.size() != num_bins) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message = "PAD target curve '" + target.label + "' bin count does not match angle grid.",
      });
    }
    if (!target.sigma.empty() && target.sigma.size() != num_bins) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::IncompatibleTargetGrid,
          .message = "PAD target curve '" + target.label + "' sigma size does not match bin count.",
      });
    }
  }
  return IncrementalPAD(std::move(config), num_bins);
}

std::size_t IncrementalPAD::pairIndex(std::size_t sp_a, std::size_t sp_b) const noexcept {
  if (sp_a > sp_b) {
    std::swap(sp_a, sp_b);
  }
  return (sp_a * num_species_) - ((sp_a * (sp_a - 1)) / 2) + (sp_b - sp_a);
}

std::size_t IncrementalPAD::tripletIndex(std::size_t wing_a, std::size_t center,
                                         std::size_t wing_b) const noexcept {
  return (center * num_wing_pairs_) + pairIndex(wing_a, wing_b);
}

std::size_t IncrementalPAD::angleToBin(std::array<double, 3> vec_a,
                                       std::array<double, 3> vec_b) const noexcept {
  const double dot_val =
      std::clamp((vec_a[0] * vec_b[0]) + (vec_a[1] * vec_b[1]) + (vec_a[2] * vec_b[2]), -1.0, 1.0);
  const double angle_deg = std::acos(dot_val) * RAD_TO_DEG;
  const auto bin = static_cast<std::size_t>(angle_deg * inv_bin_width_);
  return std::min(bin, num_bins_ - 1);
}

void IncrementalPAD::bindActiveTargets(const MutableCell &cell) {
  const auto &symbols = cell.elementSymbols();
  active_targets_.clear();
  for (const auto &target_cfg : config_.targets) {
    const int t_idx = resolveTargetTripletIndex(target_cfg.label, symbols);
    if (t_idx == -2) {
      continue;
    }
    ActiveTarget bound;
    bound.triplet_idx = t_idx;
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

void IncrementalPAD::initialize(const MutableCell &cell, const BondedNeighborList &bonds) {
  num_species_ = cell.speciesCount();
  num_wing_pairs_ = (num_species_ * (num_species_ + 1)) / 2;
  num_triplets_ = num_species_ * num_wing_pairs_;

  counts_.assign(num_triplets_ * num_bins_, 0);
  total_per_bin_.assign(num_bins_, 0);
  total_triplet_count_ = 0;

  const auto sp_span = cell.species();
  const std::size_t atom_count = cell.atomCount();
  for (std::size_t center = 0; center < atom_count; ++center) {
    const auto neighs = bonds.neighbors(center);
    const std::uint16_t center_sp = sp_span[center];
    for (std::size_t i = 0; i < neighs.size(); ++i) {
      for (std::size_t j = i + 1; j < neighs.size(); ++j) {
        const std::size_t bin = angleToBin(neighs[i].unit_vec, neighs[j].unit_vec);
        const std::size_t t_idx =
            tripletIndex(sp_span[neighs[i].neighbor], center_sp, sp_span[neighs[j].neighbor]);
        ++counts_[(t_idx * num_bins_) + bin];
        ++total_per_bin_[bin];
        ++total_triplet_count_;
      }
    }
  }

  bindActiveTargets(cell);
  pending_deltas_.clear();
  touched_bins_.clear();
  pending_total_delta_ = 0;
  current_chi2_ = computeFullChi2();
  proposed_chi2_ = current_chi2_;
}

void IncrementalPAD::recordDelta(std::size_t triplet_idx, std::size_t bin_idx, std::int64_t delta) {
  pending_deltas_.push_back({.triplet_idx = triplet_idx, .bin_idx = bin_idx, .delta = delta});
  touched_bins_.push_back(bin_idx);
  pending_total_delta_ += delta;
}

void IncrementalPAD::accumulateCenterTriplets(std::uint16_t center_sp,
                                              std::span<const BondEntry> neighs,
                                              std::span<const std::uint16_t> species_map,
                                              std::int64_t sign) {
  for (std::size_t i = 0; i < neighs.size(); ++i) {
    for (std::size_t j = i + 1; j < neighs.size(); ++j) {
      const std::size_t bin = angleToBin(neighs[i].unit_vec, neighs[j].unit_vec);
      const std::size_t t_idx =
          tripletIndex(species_map[neighs[i].neighbor], center_sp, species_map[neighs[j].neighbor]);
      recordDelta(t_idx, bin, sign);
    }
  }
}

void IncrementalPAD::proposeDisplacement(const MutableCell &cell, const BondedNeighborList &bonds) {
  const auto &move = bonds.pendingMove();
  const std::size_t moved_idx = move.atom_index;
  const std::uint16_t moved_sp = move.old_species;
  const auto sp_span = cell.species();

  const auto old_neighs = bonds.neighbors(moved_idx);
  const auto new_neighs = bonds.pendingPrimaryNeighbors();

  // 1. Triplets centered at moved_idx
  accumulateCenterTriplets(moved_sp, old_neighs, sp_span, -1);
  accumulateCenterTriplets(moved_sp, new_neighs, sp_span, 1);

  // 2. Triplets where moved_idx is a wing at old neighbors
  for (const auto &entry : old_neighs) {
    const std::size_t center_idx = entry.neighbor;
    const std::uint16_t center_sp = sp_span[center_idx];
    const auto vec_to_moved = negateVec(entry.unit_vec);
    for (const auto &other : bonds.neighbors(center_idx)) {
      if (other.neighbor == moved_idx) {
        continue;
      }
      const std::size_t bin = angleToBin(vec_to_moved, other.unit_vec);
      const std::size_t t_idx = tripletIndex(moved_sp, center_sp, sp_span[other.neighbor]);
      recordDelta(t_idx, bin, -1);
    }
  }

  // 3. Triplets where moved_idx is a wing at new neighbors
  for (const auto &entry : new_neighs) {
    const std::size_t center_idx = entry.neighbor;
    const std::uint16_t center_sp = sp_span[center_idx];
    const auto vec_to_moved = negateVec(entry.unit_vec);
    for (const auto &other : bonds.neighbors(center_idx)) {
      if (other.neighbor == moved_idx) {
        continue;
      }
      const std::size_t bin = angleToBin(vec_to_moved, other.unit_vec);
      const std::size_t t_idx = tripletIndex(moved_sp, center_sp, sp_span[other.neighbor]);
      recordDelta(t_idx, bin, 1);
    }
  }
}

void IncrementalPAD::proposeSwap(const MutableCell &cell, const BondedNeighborList &bonds) {
  const auto &move = bonds.pendingMove();
  const std::size_t idx_a = move.atom_index;
  const std::size_t idx_b = move.swap_partner;
  const auto old_sp = cell.species();

  scratch_species_.assign(old_sp.begin(), old_sp.end());
  scratch_species_[idx_a] = move.new_species;
  scratch_species_[idx_b] = move.old_species;

  const auto old_a = bonds.neighbors(idx_a);
  const auto old_b = bonds.neighbors(idx_b);
  const auto new_a = bonds.pendingPrimaryNeighbors();
  const auto new_b = bonds.pendingPartnerNeighbors();

  affected_centers_.clear();
  affected_centers_.push_back(idx_a);
  affected_centers_.push_back(idx_b);
  for (const auto &entry : old_a) {
    affected_centers_.push_back(entry.neighbor);
  }
  for (const auto &entry : new_a) {
    affected_centers_.push_back(entry.neighbor);
  }
  for (const auto &entry : old_b) {
    affected_centers_.push_back(entry.neighbor);
  }
  for (const auto &entry : new_b) {
    affected_centers_.push_back(entry.neighbor);
  }
  std::ranges::sort(affected_centers_);
  const auto unique_end = std::ranges::unique(affected_centers_).begin();
  affected_centers_.erase(unique_end, affected_centers_.end());

  for (const std::size_t center : affected_centers_) {
    accumulateCenterTriplets(old_sp[center], bonds.neighbors(center), old_sp, -1);

    if (center == idx_a) {
      accumulateCenterTriplets(scratch_species_[idx_a], new_a, scratch_species_, 1);
      continue;
    }
    if (center == idx_b) {
      accumulateCenterTriplets(scratch_species_[idx_b], new_b, scratch_species_, 1);
      continue;
    }

    scratch_neighs_.clear();
    for (const auto &entry : bonds.neighbors(center)) {
      if (entry.neighbor != idx_a && entry.neighbor != idx_b) {
        scratch_neighs_.push_back(entry);
      }
    }
    if (const auto *bond_a = findBondTo(new_a, center); bond_a != nullptr) {
      scratch_neighs_.push_back({.neighbor = idx_a, .unit_vec = negateVec(bond_a->unit_vec)});
    }
    if (const auto *bond_b = findBondTo(new_b, center); bond_b != nullptr) {
      scratch_neighs_.push_back({.neighbor = idx_b, .unit_vec = negateVec(bond_b->unit_vec)});
    }
    accumulateCenterTriplets(scratch_species_[center], scratch_neighs_, scratch_species_, 1);
  }
}

double IncrementalPAD::proposeMove(const MutableCell &cell, const BondedNeighborList &bonds) {
  pending_deltas_.clear();
  touched_bins_.clear();
  pending_total_delta_ = 0;

  if (bonds.pendingMove().is_swap) {
    proposeSwap(cell, bonds);
  } else {
    proposeDisplacement(cell, bonds);
  }

  if (pending_deltas_.empty() || active_targets_.empty()) {
    for (const auto &entry : pending_deltas_) {
      counts_[(entry.triplet_idx * num_bins_) + entry.bin_idx] += entry.delta;
      total_per_bin_[entry.bin_idx] += entry.delta;
    }
    total_triplet_count_ += pending_total_delta_;
    proposed_chi2_ = current_chi2_;
    return 0.0;
  }

  if (pending_total_delta_ == 0) {
    std::ranges::sort(touched_bins_);
    const auto unique_end = std::ranges::unique(touched_bins_).begin();
    touched_bins_.erase(unique_end, touched_bins_.end());

    const double norm =
        (total_triplet_count_ > 0)
            ? (1.0 / (static_cast<double>(total_triplet_count_) * config_.angle_bin_width))
            : 0.0;
    double old_partial = 0.0;
    for (const std::size_t bin : touched_bins_) {
      old_partial += computeBinChi2(bin, norm);
    }
    for (const auto &entry : pending_deltas_) {
      counts_[(entry.triplet_idx * num_bins_) + entry.bin_idx] += entry.delta;
      total_per_bin_[entry.bin_idx] += entry.delta;
    }
    double new_partial = 0.0;
    for (const std::size_t bin : touched_bins_) {
      new_partial += computeBinChi2(bin, norm);
    }
    const double delta_chi2 = new_partial - old_partial;
    proposed_chi2_ = current_chi2_ + delta_chi2;
    return delta_chi2;
  }

  for (const auto &entry : pending_deltas_) {
    counts_[(entry.triplet_idx * num_bins_) + entry.bin_idx] += entry.delta;
    total_per_bin_[entry.bin_idx] += entry.delta;
  }
  total_triplet_count_ += pending_total_delta_;
  proposed_chi2_ = computeFullChi2();
  return proposed_chi2_ - current_chi2_;
}

void IncrementalPAD::commitMove() noexcept {
  current_chi2_ = proposed_chi2_;
  pending_deltas_.clear();
  touched_bins_.clear();
  pending_total_delta_ = 0;
}

void IncrementalPAD::rejectMove() noexcept {
  for (const auto &entry : pending_deltas_) {
    counts_[(entry.triplet_idx * num_bins_) + entry.bin_idx] -= entry.delta;
    total_per_bin_[entry.bin_idx] -= entry.delta;
  }
  total_triplet_count_ -= pending_total_delta_;
  proposed_chi2_ = current_chi2_;
  pending_deltas_.clear();
  touched_bins_.clear();
  pending_total_delta_ = 0;
}

double IncrementalPAD::computeBinChi2(std::size_t bin_idx, double norm_factor) const noexcept {
  double sum = 0.0;
  for (const auto &target : active_targets_) {
    const std::int64_t raw =
        (target.triplet_idx < 0)
            ? total_per_bin_[bin_idx]
            : counts_[(static_cast<std::size_t>(target.triplet_idx) * num_bins_) + bin_idx];
    const double calc_val = static_cast<double>(raw) * norm_factor;
    const double diff = calc_val - target.target_y[bin_idx];
    sum += target.weight * diff * diff * target.inv_sigma_sq[bin_idx];
  }
  return sum;
}

double IncrementalPAD::computeFullChi2() const noexcept {
  const double norm =
      (total_triplet_count_ > 0)
          ? (1.0 / (static_cast<double>(total_triplet_count_) * config_.angle_bin_width))
          : 0.0;
  double total = 0.0;
  for (std::size_t k = 0; k < num_bins_; ++k) {
    total += computeBinChi2(k, norm);
  }
  return total;
}

std::vector<double> IncrementalPAD::partialPAD(std::size_t wing_a, std::size_t center,
                                               std::size_t wing_b) const {
  const std::size_t t_idx = tripletIndex(wing_a, center, wing_b);
  const double norm =
      (total_triplet_count_ > 0)
          ? (1.0 / (static_cast<double>(total_triplet_count_) * config_.angle_bin_width))
          : 0.0;
  std::vector<double> out(num_bins_, 0.0);
  for (std::size_t k = 0; k < num_bins_; ++k) {
    out[k] = static_cast<double>(counts_[(t_idx * num_bins_) + k]) * norm;
  }
  return out;
}

std::vector<double> IncrementalPAD::totalPAD() const {
  const double norm =
      (total_triplet_count_ > 0)
          ? (1.0 / (static_cast<double>(total_triplet_count_) * config_.angle_bin_width))
          : 0.0;
  std::vector<double> out(num_bins_, 0.0);
  for (std::size_t k = 0; k < num_bins_; ++k) {
    out[k] = static_cast<double>(total_per_bin_[k]) * norm;
  }
  return out;
}

std::span<const std::int64_t> IncrementalPAD::rawCounts(std::size_t wing_a, std::size_t center,
                                                        std::size_t wing_b) const noexcept {
  const std::size_t t_idx = tripletIndex(wing_a, center, wing_b);
  return {counts_.data() + (t_idx * num_bins_), num_bins_};
}

} // namespace correlation::inverse
