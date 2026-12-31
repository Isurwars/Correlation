/**
 * @file RMCReplica.cpp
 * @brief Implementation of lock-free single incremental RMC replica.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/engine/RMCReplica.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double ADAPT_LOW_RATE = 0.25;
constexpr double ADAPT_HIGH_RATE = 0.45;
constexpr double ADAPT_GROW_FACTOR = 1.1;
constexpr double ADAPT_SHRINK_FACTOR = 0.9;
constexpr double K_BOLTZMANN_EV_K = 8.617333262e-5;

[[nodiscard]] std::vector<double> defaultZeroMatrix(std::size_t num_species) {
  return std::vector<double>(num_species * num_species, 0.0);
}

// Experimental chi^2 scales by 1/temperature; MLIP term already carries physical beta =
// 1/(kB*T_mlip).
[[nodiscard]] bool shouldAcceptMove(double d_chi2, double d_mlip, double temperature,
                                    std::mt19937_64 &rng,
                                    std::uniform_real_distribution<double> &unit) {
  if (temperature <= 0.0) {
    return (d_chi2 + d_mlip) <= 0.0;
  }
  const double log_accept = -(d_chi2 / temperature) - d_mlip;
  return log_accept >= 0.0 || unit(rng) < std::exp(log_accept);
}

} // namespace

RMCReplica::RMCReplica(PassKey /*key*/, MutableCell cell, CellList grid, BondedNeighborList bonds,
                       MinDistanceConstraint min_dist, CoordinationConstraint cn_constraint,
                       IncrementalPDF pdf, IncrementalPAD pad, IncrementalSQ sq_obs,
                       IncrementalXRD xrd_obs, const RMCConfig &config, double temperature,
                       std::uint64_t seed)
    : cell_(std::move(cell)), grid_(std::move(grid)), bonds_(std::move(bonds)),
      min_dist_(std::move(min_dist)), cn_constraint_(std::move(cn_constraint)),
      pdf_(std::move(pdf)), pad_(std::move(pad)), sq_(std::move(sq_obs)), xrd_(std::move(xrd_obs)),
      rng_(seed), temperature_(temperature), step_size_(config.initial_step_size),
      min_step_size_(config.min_step_size), max_step_size_(config.max_step_size),
      swap_probability_((cell_.speciesCount() >= 2) ? config.swap_probability : 0.0),
      arc_move_probability_(std::clamp(config.arc_move_probability, 0.0, 1.0)),
      adapt_interval_(std::max<std::size_t>(1, config.adapt_interval)),
      mlip_model_(config.mlip_model),
      mlip_beta_(1.0 / (K_BOLTZMANN_EV_K * std::max(1.0, config.mlip_temperature_k))),
      mlip_eval_stride_(std::max<std::size_t>(1U, config.mlip_eval_stride)) {
  bonds_.initialize(cell_, grid_);
  cn_constraint_.initialize(cell_, bonds_);
  pdf_.initialize(cell_, grid_);
  pad_.initialize(cell_, bonds_);
  sq_.initialize(cell_, pdf_);
  xrd_.initialize(cell_, pdf_);
  if (mlip_model_ != nullptr) {
    current_mlip_energy_ev_ =
        static_cast<double>(mlip_model_->evaluate(cell_.toCell()).total_energy);
    proposed_mlip_energy_ev_ = current_mlip_energy_ev_;
  }
}

std::expected<std::unique_ptr<RMCReplica>, InverseError>
RMCReplica::create(const core::Cell &initial_cell, const RMCConfig &config, double temperature,
                   std::uint64_t seed) {
  if (!std::isfinite(temperature) || temperature < 0.0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "Replica temperature must be non-negative and finite.",
    });
  }

  auto cell_exp = MutableCell::fromCell(initial_cell);
  if (!cell_exp) {
    return std::unexpected(cell_exp.error());
  }
  const std::size_t num_sp = cell_exp->speciesCount();

  const auto min_dist_vec =
      config.min_distances.empty() ? defaultZeroMatrix(num_sp) : config.min_distances;
  auto min_dist_exp = MinDistanceConstraint::create(num_sp, min_dist_vec);
  if (!min_dist_exp) {
    return std::unexpected(min_dist_exp.error());
  }

  const auto bond_cut_vec =
      config.bond_cutoffs.empty() ? defaultZeroMatrix(num_sp) : config.bond_cutoffs;
  auto bonds_exp = BondedNeighborList::create(num_sp, bond_cut_vec);
  if (!bonds_exp) {
    return std::unexpected(bonds_exp.error());
  }

  auto cn_exp = CoordinationConstraint::create(num_sp, config.coordination_rules);
  if (!cn_exp) {
    return std::unexpected(cn_exp.error());
  }

  auto pdf_exp = IncrementalPDF::create(config.pdf_config);
  if (!pdf_exp) {
    return std::unexpected(pdf_exp.error());
  }

  auto pad_exp = IncrementalPAD::create(config.pad_config);
  if (!pad_exp) {
    return std::unexpected(pad_exp.error());
  }

  auto sq_exp = IncrementalSQ::create(config.sq_config);
  if (!sq_exp) {
    return std::unexpected(sq_exp.error());
  }

  auto xrd_exp = IncrementalXRD::create(config.xrd_config);
  if (!xrd_exp) {
    return std::unexpected(xrd_exp.error());
  }

  const double grid_cutoff =
      std::max({config.pdf_config.r_max, bonds_exp->maxCutoff(), min_dist_exp->maxCutoff()});
  CellList grid(*cell_exp, grid_cutoff);

  return std::make_unique<RMCReplica>(
      PassKey{}, std::move(*cell_exp), std::move(grid), std::move(*bonds_exp),
      std::move(*min_dist_exp), std::move(*cn_exp), std::move(*pdf_exp), std::move(*pad_exp),
      std::move(*sq_exp), std::move(*xrd_exp), config, temperature, seed);
}

double RMCReplica::currentEnergy(const RMCWeights &weights) const noexcept {
  const double sq_term = (weights.sq_weight > 0.0 && sq_.hasActiveTargets())
                             ? (weights.sq_weight * sq_.currentChi2())
                             : 0.0;
  const double xrd_term = (weights.xrd_weight > 0.0 && xrd_.hasActiveTargets())
                              ? (weights.xrd_weight * xrd_.currentChi2())
                              : 0.0;
  const double mlip_term = (weights.mlip_weight > 0.0 && mlip_model_ != nullptr)
                               ? (weights.mlip_weight * current_mlip_energy_ev_ * mlip_beta_)
                               : 0.0;
  return (weights.pdf_weight * pdf_.currentChi2()) + (weights.pad_weight * pad_.currentChi2()) +
         (weights.cn_weight * cn_constraint_.currentPenalty()) + sq_term + xrd_term + mlip_term;
}

double RMCReplica::evaluateMlipDelta(const MoveProposal &move, const RMCWeights &weights) {
  if (mlip_model_ == nullptr || weights.mlip_weight <= 0.0) {
    return 0.0;
  }
  core::Cell trial_cell = cell_.toCell();
  if (move.is_swap) {
    const auto elem_a = trial_cell.atoms()[move.atom_index].element();
    const auto elem_b = trial_cell.atoms()[move.swap_partner].element();
    trial_cell.atoms()[move.atom_index].setElement(elem_b);
    trial_cell.atoms()[move.swap_partner].setElement(elem_a);
  } else {
    trial_cell.atoms()[move.atom_index].setPosition({static_cast<real_t>(move.new_pos[0]),
                                                     static_cast<real_t>(move.new_pos[1]),
                                                     static_cast<real_t>(move.new_pos[2])});
  }
  proposed_mlip_energy_ev_ = static_cast<double>(mlip_model_->evaluate(trial_cell).total_energy);
  return weights.mlip_weight * (proposed_mlip_energy_ev_ - current_mlip_energy_ev_) * mlip_beta_;
}

MoveProposal RMCReplica::sampleMultiScaleDisplacement(std::size_t atom_idx) {
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const double regime = unit(rng_);
  double scale = step_size_;
  if (regime < 0.60) {
    scale = std::max(0.004, 0.20 * step_size_);
  } else if (regime > 0.90) {
    scale = std::min(max_step_size_, 2.5 * step_size_);
  }

  std::normal_distribution<double> gauss(0.0, scale);
  const double cap = 3.0 * scale;
  const double dx_val = std::clamp(gauss(rng_), -cap, cap);
  const double dy_val = std::clamp(gauss(rng_), -cap, cap);
  const double dz_val = std::clamp(gauss(rng_), -cap, cap);

  const auto old_pos = cell_.position(atom_idx);
  MoveProposal move;
  move.atom_index = atom_idx;
  move.old_pos = old_pos;
  move.new_pos =
      cell_.wrapPosition({old_pos[0] + dx_val, old_pos[1] + dy_val, old_pos[2] + dz_val});
  move.old_species = cell_.species()[atom_idx];
  move.new_species = move.old_species;
  return move;
}

MoveProposal RMCReplica::sampleArcProposal(std::size_t atom_idx) {
  const auto neighs = bonds_.neighbors(atom_idx);
  if (neighs.empty()) {
    return sampleMultiScaleDisplacement(atom_idx);
  }

  std::uniform_int_distribution<std::size_t> pick(0, neighs.size() - 1);
  const std::size_t pivot_idx = neighs[pick(rng_)].neighbor;
  const auto pivot_pos = cell_.position(pivot_idx);
  const auto old_pos = cell_.position(atom_idx);
  const auto bond_vec = cell_.minImageVector(pivot_pos, old_pos);
  const double r_bond = std::sqrt((bond_vec[0] * bond_vec[0]) + (bond_vec[1] * bond_vec[1]) +
                                  (bond_vec[2] * bond_vec[2]));
  if (r_bond < 1e-6) {
    return sampleMultiScaleDisplacement(atom_idx);
  }

  const double inv_r = 1.0 / r_bond;
  const std::array<double, 3> b_hat{bond_vec[0] * inv_r, bond_vec[1] * inv_r, bond_vec[2] * inv_r};

  std::normal_distribution<double> std_norm(0.0, 1.0);
  const std::array<double, 3> rand_dir{std_norm(rng_), std_norm(rng_), std_norm(rng_)};
  const double proj =
      (rand_dir[0] * b_hat[0]) + (rand_dir[1] * b_hat[1]) + (rand_dir[2] * b_hat[2]);
  const std::array<double, 3> tang{rand_dir[0] - (proj * b_hat[0]), rand_dir[1] - (proj * b_hat[1]),
                                   rand_dir[2] - (proj * b_hat[2])};
  const double tang_norm =
      std::sqrt((tang[0] * tang[0]) + (tang[1] * tang[1]) + (tang[2] * tang[2]));
  if (tang_norm < 1e-9) {
    return sampleMultiScaleDisplacement(atom_idx);
  }
  const double inv_t = 1.0 / tang_norm;
  const std::array<double, 3> t_hat{tang[0] * inv_t, tang[1] * inv_t, tang[2] * inv_t};

  const double sigma_ang = std::clamp(step_size_ / r_bond, 0.01, 0.25);
  std::normal_distribution<double> ang_dist(0.0, sigma_ang);
  const double delta_phi = std::clamp(ang_dist(rng_), -0.5, 0.5);
  const double cos_p = std::cos(delta_phi);
  const double sin_p = std::sin(delta_phi);

  const std::array<double, 3> rotated{
      r_bond * ((cos_p * b_hat[0]) + (sin_p * t_hat[0])),
      r_bond * ((cos_p * b_hat[1]) + (sin_p * t_hat[1])),
      r_bond * ((cos_p * b_hat[2]) + (sin_p * t_hat[2])),
  };

  MoveProposal move;
  move.atom_index = atom_idx;
  move.old_pos = old_pos;
  move.new_pos = cell_.wrapPosition(
      {pivot_pos[0] + rotated[0], pivot_pos[1] + rotated[1], pivot_pos[2] + rotated[2]});
  move.old_species = cell_.species()[atom_idx];
  move.new_species = move.old_species;
  return move;
}

MoveProposal RMCReplica::sampleProposal() {
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  std::uniform_int_distribution<std::size_t> atom_dist(0, cell_.atomCount() - 1);

  if (swap_probability_ > 0.0 && unit(rng_) < swap_probability_) {
    const std::size_t idx_a = atom_dist(rng_);
    std::size_t idx_b = atom_dist(rng_);
    const auto sp_span = cell_.species();
    for (int retry = 0; retry < 8 && (idx_b == idx_a || sp_span[idx_b] == sp_span[idx_a]);
         ++retry) {
      idx_b = atom_dist(rng_);
    }
    if (idx_b != idx_a && sp_span[idx_b] != sp_span[idx_a]) {
      MoveProposal move;
      move.is_swap = true;
      move.atom_index = idx_a;
      move.swap_partner = idx_b;
      move.old_species = sp_span[idx_a];
      move.new_species = sp_span[idx_b];
      return move;
    }
  }

  const std::size_t idx = atom_dist(rng_);
  if (arc_move_probability_ > 0.0 && bonds_.maxCutoff() > 0.0 &&
      unit(rng_) < arc_move_probability_) {
    return sampleArcProposal(idx);
  }
  return sampleMultiScaleDisplacement(idx);
}

void RMCReplica::adaptStepSize() noexcept {
  const double rate = static_cast<double>(window_accepts_) /
                      static_cast<double>(std::max<std::size_t>(1, window_moves_));
  if (rate > ADAPT_HIGH_RATE) {
    step_size_ = std::min(max_step_size_, step_size_ * ADAPT_GROW_FACTOR);
  } else if (rate < ADAPT_LOW_RATE) {
    step_size_ = std::max(min_step_size_, step_size_ * ADAPT_SHRINK_FACTOR);
  }
  window_moves_ = 0;
  window_accepts_ = 0;
}

void RMCReplica::commitProposal(const MoveProposal &move, ActiveFlags flags) noexcept {
  pdf_.commitMove();
  if (flags.use_sq) {
    sq_.commitMove();
  }
  if (flags.use_xrd) {
    xrd_.commitMove();
  }
  if (flags.use_bonds) {
    pad_.commitMove();
    cn_constraint_.commitMove();
    bonds_.commitMove();
  }
  cell_.applyMove(move);
  if (!move.is_swap) {
    grid_.updateAtom(move.atom_index, cell_, move.new_pos);
  }
  if (flags.use_mlip) {
    current_mlip_energy_ev_ = proposed_mlip_energy_ev_;
  }
  ++accepted_moves_;
  ++window_accepts_;
}

void RMCReplica::rejectProposal(ActiveFlags flags) noexcept {
  pdf_.rejectMove();
  if (flags.use_sq) {
    sq_.rejectMove();
  }
  if (flags.use_xrd) {
    xrd_.rejectMove();
  }
  if (flags.use_bonds) {
    pad_.rejectMove();
    cn_constraint_.rejectMove();
    bonds_.rejectMove();
  }
}

double RMCReplica::estimateMedianDeltaE(const RMCWeights &weights, std::size_t num_samples) {
  const ActiveFlags flags{
      .use_bonds = (bonds_.maxCutoff() > 0.0),
      .use_sq = (weights.sq_weight > 0.0 && sq_.hasActiveTargets()),
      .use_xrd = (weights.xrd_weight > 0.0 && xrd_.hasActiveTargets()),
      .use_mlip = (weights.mlip_weight > 0.0 && mlip_model_ != nullptr),
  };
  std::vector<double> abs_deltas;
  abs_deltas.reserve(num_samples);

  for (std::size_t attempt = 0; attempt < num_samples * 4 && abs_deltas.size() < num_samples;
       ++attempt) {
    const MoveProposal move = sampleProposal();
    if (!min_dist_.isMoveValid(cell_, grid_, move)) {
      continue;
    }
    const double d_pdf = pdf_.proposeMove(cell_, grid_, move);
    const double d_sq = flags.use_sq ? sq_.evaluateProposal(pdf_) : 0.0;
    const double d_xrd = flags.use_xrd ? xrd_.evaluateProposal(pdf_) : 0.0;
    double d_pad = 0.0;
    double d_cn = 0.0;
    if (flags.use_bonds) {
      bonds_.proposeMove(cell_, grid_, move);
      d_cn = cn_constraint_.proposeMove(cell_, bonds_);
      d_pad = pad_.proposeMove(cell_, bonds_);
    }
    const double d_mlip = flags.use_mlip ? evaluateMlipDelta(move, weights) : 0.0;
    const double delta_e = (weights.pdf_weight * d_pdf) + (weights.pad_weight * d_pad) +
                           (weights.cn_weight * d_cn) + (weights.sq_weight * d_sq) +
                           (weights.xrd_weight * d_xrd) + d_mlip;
    rejectProposal(flags);
    const double abs_de = std::abs(delta_e);
    if (std::isfinite(abs_de) && abs_de > 1e-15) {
      abs_deltas.push_back(abs_de);
    }
  }

  if (abs_deltas.empty()) {
    return 0.0;
  }
  const std::size_t mid = abs_deltas.size() / 2;
  std::ranges::nth_element(abs_deltas, abs_deltas.begin() + static_cast<std::ptrdiff_t>(mid));
  return abs_deltas[mid];
}

void RMCReplica::runSteps(std::size_t num_steps, const RMCWeights &weights) {
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  const ActiveFlags flags{
      .use_bonds = (bonds_.maxCutoff() > 0.0),
      .use_sq = (weights.sq_weight > 0.0 && sq_.hasActiveTargets()),
      .use_xrd = (weights.xrd_weight > 0.0 && xrd_.hasActiveTargets()),
      .use_mlip = (weights.mlip_weight > 0.0 && mlip_model_ != nullptr),
  };

  for (std::size_t step = 0; step < num_steps; ++step) {
    const MoveProposal move = sampleProposal();
    ++total_moves_;
    ++window_moves_;

    if (!min_dist_.isMoveValid(cell_, grid_, move)) {
      if (window_moves_ >= adapt_interval_) {
        adaptStepSize();
      }
      continue;
    }

    const double d_pdf = pdf_.proposeMove(cell_, grid_, move);
    const double d_sq = flags.use_sq ? sq_.evaluateProposal(pdf_) : 0.0;
    const double d_xrd = flags.use_xrd ? xrd_.evaluateProposal(pdf_) : 0.0;
    double d_pad = 0.0;
    double d_cn = 0.0;
    if (flags.use_bonds) {
      bonds_.proposeMove(cell_, grid_, move);
      d_cn = cn_constraint_.proposeMove(cell_, bonds_);
      d_pad = pad_.proposeMove(cell_, bonds_);
    }

    const double d_chi2 = (weights.pdf_weight * d_pdf) + (weights.pad_weight * d_pad) +
                          (weights.cn_weight * d_cn) + (weights.sq_weight * d_sq) +
                          (weights.xrd_weight * d_xrd);
    const double d_mlip = flags.use_mlip ? evaluateMlipDelta(move, weights) : 0.0;
    if (shouldAcceptMove(d_chi2, d_mlip, temperature_, rng_, unit)) {
      commitProposal(move, flags);
    } else {
      rejectProposal(flags);
    }

    if (window_moves_ >= adapt_interval_) {
      adaptStepSize();
    }
  }
}

} // namespace correlation::inverse
