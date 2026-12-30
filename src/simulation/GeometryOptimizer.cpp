/**
 * @file GeometryOptimizer.cpp
 * @brief Implementation of FIRE, L-BFGS, and variable-cell geometry optimization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "simulation/GeometryOptimizer.hpp"

#include <algorithm>
#include <cmath>
#include <deque>
#include <vector>

namespace correlation::simulation {

namespace {

constexpr double K_EV_A3_TO_GPA = 160.21766208;

[[nodiscard]] double computeMaxForce(const std::vector<double> &forces) noexcept {
  double max_f = 0.0;
  for (std::size_t idx = 0U; idx + 2U < forces.size(); idx += 3U) {
    const double mag = std::sqrt(forces[idx] * forces[idx] + forces[idx + 1U] * forces[idx + 1U] +
                                 forces[idx + 2U] * forces[idx + 2U]);
    max_f = std::max(max_f, mag);
  }
  return max_f;
}

[[nodiscard]] std::vector<double> extractPositions(const core::Cell &cell) {
  const auto &atoms = cell.atoms();
  std::vector<double> pos(atoms.size() * 3U, 0.0);
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto &coord = atoms[idx].position();
    pos[idx * 3U + 0U] = static_cast<double>(coord.x());
    pos[idx * 3U + 1U] = static_cast<double>(coord.y());
    pos[idx * 3U + 2U] = static_cast<double>(coord.z());
  }
  return pos;
}

void writePositions(const std::vector<double> &pos, core::Cell &cell) {
  auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    atoms[idx].setPosition({static_cast<real_t>(pos[idx * 3U + 0U]),
                            static_cast<real_t>(pos[idx * 3U + 1U]),
                            static_cast<real_t>(pos[idx * 3U + 2U])});
  }
}

[[nodiscard]] std::vector<double> extractForces(const mlip::MLIPOutput &out, std::size_t natoms) {
  std::vector<double> forces(natoms * 3U, 0.0);
  const std::size_t count = std::min(natoms, out.forces.size());
  for (std::size_t idx = 0U; idx < count; ++idx) {
    forces[idx * 3U + 0U] = static_cast<double>(out.forces[idx].x());
    forces[idx * 3U + 1U] = static_cast<double>(out.forces[idx].y());
    forces[idx * 3U + 2U] = static_cast<double>(out.forces[idx].z());
  }
  return forces;
}

[[nodiscard]] double clampDisplacement(std::vector<double> &disp, double max_step_a) noexcept {
  double max_norm = 0.0;
  for (std::size_t idx = 0U; idx + 2U < disp.size(); idx += 3U) {
    const double norm = std::sqrt(disp[idx] * disp[idx] + disp[idx + 1U] * disp[idx + 1U] +
                                  disp[idx + 2U] * disp[idx + 2U]);
    max_norm = std::max(max_norm, norm);
  }
  if (max_norm > max_step_a && max_norm > 0.0) {
    const double scale = max_step_a / max_norm;
    for (double &val : disp) {
      val *= scale;
    }
    return scale;
  }
  return 1.0;
}

[[nodiscard]] double hydrostaticPressureGpa(const mlip::MLIPOutput &out) noexcept {
  const auto &stress = out.stress;
  return -static_cast<double>(stress[0][0] + stress[1][1] + stress[2][2]) * K_EV_A3_TO_GPA / 3.0;
}

[[nodiscard]] bool applyCellStressStep(const mlip::MLIPOutput &out,
                                       const GeometryOptimizationOptions &opts, core::Cell &cell,
                                       std::vector<double> &positions) {
  if (!opts.relax_cell || cell.volume() <= 0.0) {
    return false;
  }
  const double p_gpa = hydrostaticPressureGpa(out);
  const double delta_p = p_gpa - opts.target_pressure_gpa;
  const double strain = std::clamp(delta_p * opts.cell_step_scale, -0.02, 0.02);
  const double factor = 1.0 + strain;

  const auto &lat = cell.latticeVectors();
  const auto factor_r = static_cast<real_t>(factor);
  const math::Vector3<real_t> vec_a = lat[0] * factor_r;
  const math::Vector3<real_t> vec_b = lat[1] * factor_r;
  const math::Vector3<real_t> vec_c = lat[2] * factor_r;
  core::Cell scaled(vec_a, vec_b, vec_c);
  const auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    positions[idx * 3U + 0U] *= factor;
    positions[idx * 3U + 1U] *= factor;
    positions[idx * 3U + 2U] *= factor;
    scaled.addAtom(atoms[idx].element().symbol, {static_cast<real_t>(positions[idx * 3U + 0U]),
                                                 static_cast<real_t>(positions[idx * 3U + 1U]),
                                                 static_cast<real_t>(positions[idx * 3U + 2U])});
  }
  scaled.properties() = cell.properties();
  cell = std::move(scaled);
  return true;
}

struct FireState {
  double dt{1.0};
  double alpha{0.1};
  int pos_steps{0};
  std::vector<double> vel;
};

void fireStep(const std::vector<double> &forces, const GeometryOptimizationOptions &opts,
              FireState &fire, std::vector<double> &positions) {
  constexpr double ALPHA_START = 0.1;
  constexpr double F_ALPHA = 0.99;
  constexpr double F_INC = 1.1;
  constexpr double F_DEC = 0.5;
  constexpr int N_MIN = 5;

  double power = 0.0;
  double v_norm2 = 0.0;
  double f_norm2 = 0.0;
  for (std::size_t idx = 0U; idx < forces.size(); ++idx) {
    fire.vel[idx] += 0.5 * fire.dt * forces[idx];
    power += fire.vel[idx] * forces[idx];
    v_norm2 += fire.vel[idx] * fire.vel[idx];
    f_norm2 += forces[idx] * forces[idx];
  }

  if (power > 0.0 && f_norm2 > 1e-30) {
    const double mix_scale = fire.alpha * std::sqrt(v_norm2 / f_norm2);
    for (std::size_t idx = 0U; idx < forces.size(); ++idx) {
      fire.vel[idx] = (1.0 - fire.alpha) * fire.vel[idx] + mix_scale * forces[idx];
    }
    ++fire.pos_steps;
    if (fire.pos_steps > N_MIN) {
      fire.dt = std::min(fire.dt * F_INC, opts.dt_max_fs);
      fire.alpha *= F_ALPHA;
    }
  } else {
    std::ranges::fill(fire.vel, 0.0);
    fire.dt = std::max(fire.dt * F_DEC, 0.05);
    fire.alpha = ALPHA_START;
    fire.pos_steps = 0;
  }

  std::vector<double> disp(forces.size(), 0.0);
  for (std::size_t idx = 0U; idx < forces.size(); ++idx) {
    fire.vel[idx] += 0.5 * fire.dt * forces[idx];
    disp[idx] = fire.dt * fire.vel[idx];
  }
  const double clamp_scale = clampDisplacement(disp, opts.max_step_a);
  if (clamp_scale < 1.0) {
    for (double &vel_comp : fire.vel) {
      vel_comp *= clamp_scale;
    }
  }
  for (std::size_t idx = 0U; idx < forces.size(); ++idx) {
    positions[idx] += disp[idx];
  }
}

struct LbfgsState {
  std::deque<std::vector<double>> s_hist;
  std::deque<std::vector<double>> y_hist;
  std::deque<double> rho_hist;
  std::vector<double> prev_pos;
  std::vector<double> prev_grad;
  bool has_prev{false};
};

[[nodiscard]] double dotProduct(const std::vector<double> &lhs,
                                const std::vector<double> &rhs) noexcept {
  double sum = 0.0;
  for (std::size_t idx = 0U; idx < lhs.size(); ++idx) {
    sum += lhs[idx] * rhs[idx];
  }
  return sum;
}

void lbfgsStep(const std::vector<double> &forces, const GeometryOptimizationOptions &opts,
               LbfgsState &lbfgs, std::vector<double> &positions) {
  const std::size_t dim = forces.size();
  std::vector<double> grad(dim, 0.0);
  for (std::size_t idx = 0U; idx < dim; ++idx) {
    grad[idx] = -forces[idx];
  }

  if (lbfgs.has_prev) {
    std::vector<double> s_vec(dim, 0.0);
    std::vector<double> y_vec(dim, 0.0);
    for (std::size_t idx = 0U; idx < dim; ++idx) {
      s_vec[idx] = positions[idx] - lbfgs.prev_pos[idx];
      y_vec[idx] = grad[idx] - lbfgs.prev_grad[idx];
    }
    const double sy_dot = dotProduct(s_vec, y_vec);
    if (sy_dot > 1e-18) {
      const auto max_mem = static_cast<std::size_t>(std::max(1, opts.lbfgs_memory));
      if (lbfgs.s_hist.size() >= max_mem) {
        lbfgs.s_hist.pop_front();
        lbfgs.y_hist.pop_front();
        lbfgs.rho_hist.pop_front();
      }
      lbfgs.s_hist.push_back(std::move(s_vec));
      lbfgs.y_hist.push_back(std::move(y_vec));
      lbfgs.rho_hist.push_back(1.0 / sy_dot);
    }
  }

  lbfgs.prev_pos = positions;
  lbfgs.prev_grad = grad;
  lbfgs.has_prev = true;

  std::vector<double> q_vec = grad;
  const std::size_t hist_len = lbfgs.s_hist.size();
  std::vector<double> alphas(hist_len, 0.0);
  for (std::size_t rev = hist_len; rev > 0U; --rev) {
    const std::size_t idx = rev - 1U;
    alphas[idx] = lbfgs.rho_hist[idx] * dotProduct(lbfgs.s_hist[idx], q_vec);
    for (std::size_t dim_i = 0U; dim_i < dim; ++dim_i) {
      q_vec[dim_i] -= alphas[idx] * lbfgs.y_hist[idx][dim_i];
    }
  }

  double gamma = 0.05;
  if (hist_len > 0U) {
    const double yy_dot = dotProduct(lbfgs.y_hist.back(), lbfgs.y_hist.back());
    if (yy_dot > 1e-18) {
      gamma = 1.0 / (lbfgs.rho_hist.back() * yy_dot);
    }
  }
  std::vector<double> r_vec(dim, 0.0);
  for (std::size_t dim_i = 0U; dim_i < dim; ++dim_i) {
    r_vec[dim_i] = gamma * q_vec[dim_i];
  }

  for (std::size_t idx = 0U; idx < hist_len; ++idx) {
    const double beta = lbfgs.rho_hist[idx] * dotProduct(lbfgs.y_hist[idx], r_vec);
    const double coeff = alphas[idx] - beta;
    for (std::size_t dim_i = 0U; dim_i < dim; ++dim_i) {
      r_vec[dim_i] += lbfgs.s_hist[idx][dim_i] * coeff;
    }
  }

  std::vector<double> disp(dim, 0.0);
  for (std::size_t dim_i = 0U; dim_i < dim; ++dim_i) {
    disp[dim_i] = -r_vec[dim_i];
  }
  if (dotProduct(disp, forces) <= 0.0) {
    lbfgs.s_hist.clear();
    lbfgs.y_hist.clear();
    lbfgs.rho_hist.clear();
    for (std::size_t dim_i = 0U; dim_i < dim; ++dim_i) {
      disp[dim_i] = 0.05 * forces[dim_i];
    }
  }
  (void)clampDisplacement(disp, opts.max_step_a);
  for (std::size_t dim_i = 0U; dim_i < dim; ++dim_i) {
    positions[dim_i] += disp[dim_i];
  }
}

} // namespace

std::expected<GeometryOptimizationResult, std::string>
GeometryOptimizer::optimize(const core::Cell &initial_cell, const mlip::MLIPInterface &model,
                            const GeometryOptimizationOptions &options,
                            const ProgressCallback &progress) {
  const std::size_t natoms = initial_cell.atomCount();
  if (natoms == 0U) {
    return std::unexpected("GeometryOptimizer: input Cell has zero atoms.");
  }
  if (options.max_steps <= 0 || options.fmax_ev_a <= 0.0 || options.max_step_a <= 0.0) {
    return std::unexpected("GeometryOptimizer: invalid optimization options.");
  }

  core::Cell cell = initial_cell;
  std::vector<double> positions = extractPositions(cell);
  FireState fire{.dt = options.dt_fs, .vel = std::vector<double>(natoms * 3U, 0.0)};
  LbfgsState lbfgs{};

  GeometryOptimizationResult result;
  result.log.column_names = {"Step", "Energy_eV", "Fmax_eV_A"};
  const int stride = std::max(1, options.trajectory_stride);

  for (int step = 0; step <= options.max_steps; ++step) {
    const mlip::MLIPOutput out = model.evaluate(cell);
    const std::vector<double> forces = extractForces(out, natoms);
    const double fmax = computeMaxForce(forces);
    const auto energy = static_cast<double>(out.total_energy);

    const bool forces_done = fmax <= options.fmax_ev_a;
    const bool stress_done = !options.relax_cell || std::abs(hydrostaticPressureGpa(out) -
                                                             options.target_pressure_gpa) <= 0.01;
    const bool step_converged = forces_done && stress_done;

    cell.setEnergy(out.total_energy);
    if (step % stride == 0 || step_converged || step == options.max_steps) {
      result.trajectory.addFrame(cell);
    }
    result.log.columns["Step"].push_back(static_cast<double>(step));
    result.log.columns["Energy_eV"].push_back(energy);
    result.log.columns["Fmax_eV_A"].push_back(fmax);

    result.steps_taken = step;
    result.final_energy_ev = energy;
    result.final_fmax_ev_a = fmax;
    if (progress) {
      progress(step, energy, fmax);
    }

    if (step_converged) {
      result.converged = true;
      break;
    }
    if (step == options.max_steps) {
      break;
    }

    if (options.method == OptimizerMethod::FIRE) {
      fireStep(forces, options, fire, positions);
    } else {
      lbfgsStep(forces, options, lbfgs, positions);
    }
    writePositions(positions, cell);
    if (applyCellStressStep(out, options, cell, positions)) {
      lbfgs = LbfgsState{};
    }
  }

  result.final_cell = std::move(cell);
  return result;
}

} // namespace correlation::simulation
