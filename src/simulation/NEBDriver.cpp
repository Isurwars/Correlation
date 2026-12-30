/**
 * @file NEBDriver.cpp
 * @brief Implementation of Climbing-Image NEB with Henkelman-Jonsson tangent and FIRE relaxation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "simulation/NEBDriver.hpp"

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

namespace correlation::simulation {

namespace {

using VecD = std::vector<double>;

[[nodiscard]] double dotVec(const VecD &lhs, const VecD &rhs) noexcept {
  double sum = 0.0;
  for (std::size_t idx = 0U; idx < lhs.size(); ++idx) {
    sum += lhs[idx] * rhs[idx];
  }
  return sum;
}

[[nodiscard]] double normVec(const VecD &vec) noexcept { return std::sqrt(dotVec(vec, vec)); }

[[nodiscard]] VecD diffImages(const core::Cell &ref_cell, const VecD &pos_a, const VecD &pos_b) {
  VecD diff(pos_a.size(), 0.0);
  for (std::size_t idx = 0U; idx + 2U < pos_a.size(); idx += 3U) {
    const math::Vector3<real_t> raw{static_cast<real_t>(pos_b[idx] - pos_a[idx]),
                                    static_cast<real_t>(pos_b[idx + 1U] - pos_a[idx + 1U]),
                                    static_cast<real_t>(pos_b[idx + 2U] - pos_a[idx + 2U])};
    const auto mic = ref_cell.minimumImage(raw);
    diff[idx + 0U] = static_cast<double>(mic.x());
    diff[idx + 1U] = static_cast<double>(mic.y());
    diff[idx + 2U] = static_cast<double>(mic.z());
  }
  return diff;
}

[[nodiscard]] VecD computeUpwindTangent(const VecD &tau_plus, const VecD &tau_minus, double e_prev,
                                        double e_curr, double e_next) {
  VecD tau(tau_plus.size(), 0.0);
  if (e_next > e_curr && e_curr > e_prev) {
    tau = tau_plus;
  } else if (e_next < e_curr && e_curr < e_prev) {
    tau = tau_minus;
  } else {
    const double d_max = std::max(std::abs(e_next - e_curr), std::abs(e_prev - e_curr));
    const double d_min = std::min(std::abs(e_next - e_curr), std::abs(e_prev - e_curr));
    const double w_plus = (e_next > e_prev) ? d_max : d_min;
    const double w_minus = (e_next > e_prev) ? d_min : d_max;
    for (std::size_t idx = 0U; idx < tau.size(); ++idx) {
      tau[idx] = w_plus * tau_plus[idx] + w_minus * tau_minus[idx];
    }
  }
  double len = normVec(tau);
  if (len <= 1e-18) {
    for (std::size_t idx = 0U; idx < tau.size(); ++idx) {
      tau[idx] = tau_plus[idx] + tau_minus[idx];
    }
    len = normVec(tau);
  }
  if (len > 1e-18) {
    for (double &val : tau) {
      val /= len;
    }
  }
  return tau;
}

[[nodiscard]] VecD extractPositions(const core::Cell &cell) {
  const auto &atoms = cell.atoms();
  VecD pos(atoms.size() * 3U, 0.0);
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto &coord = atoms[idx].position();
    pos[idx * 3U + 0U] = static_cast<double>(coord.x());
    pos[idx * 3U + 1U] = static_cast<double>(coord.y());
    pos[idx * 3U + 2U] = static_cast<double>(coord.z());
  }
  return pos;
}

void writePositions(const VecD &pos, core::Cell &cell) {
  auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    atoms[idx].setPosition({static_cast<real_t>(pos[idx * 3U + 0U]),
                            static_cast<real_t>(pos[idx * 3U + 1U]),
                            static_cast<real_t>(pos[idx * 3U + 2U])});
  }
}

[[nodiscard]] VecD extractForces(const mlip::MLIPOutput &out, std::size_t natoms) {
  VecD forces(natoms * 3U, 0.0);
  const std::size_t count = std::min(natoms, out.forces.size());
  for (std::size_t idx = 0U; idx < count; ++idx) {
    forces[idx * 3U + 0U] = static_cast<double>(out.forces[idx].x());
    forces[idx * 3U + 1U] = static_cast<double>(out.forces[idx].y());
    forces[idx * 3U + 2U] = static_cast<double>(out.forces[idx].z());
  }
  return forces;
}

void computeBandForces(const core::Cell &ref_cell, const std::vector<VecD> &positions,
                       const std::vector<VecD> &true_forces, const std::vector<double> &energies,
                       const NEBOptions &opts, int saddle_idx, std::vector<VecD> &neb_forces) {
  const std::size_t n_img = positions.size();
  const std::size_t dim = positions.front().size();
  neb_forces.assign(n_img, VecD(dim, 0.0));

  for (std::size_t img = 1U; img + 1U < n_img; ++img) {
    const VecD tau_plus = diffImages(ref_cell, positions[img], positions[img + 1U]);
    const VecD tau_minus = diffImages(ref_cell, positions[img - 1U], positions[img]);
    const VecD tangent = computeUpwindTangent(tau_plus, tau_minus, energies[img - 1U],
                                              energies[img], energies[img + 1U]);
    const double f_dot_t = dotVec(true_forces[img], tangent);

    if (opts.climbing_image && std::cmp_equal(img, saddle_idx)) {
      for (std::size_t idx = 0U; idx < dim; ++idx) {
        neb_forces[img][idx] = true_forces[img][idx] - 2.0 * f_dot_t * tangent[idx];
      }
    } else {
      const double spring_mag = opts.spring_constant * (normVec(tau_plus) - normVec(tau_minus));
      for (std::size_t idx = 0U; idx < dim; ++idx) {
        const double f_perp = true_forces[img][idx] - f_dot_t * tangent[idx];
        neb_forces[img][idx] = f_perp + spring_mag * tangent[idx];
      }
    }
  }
}

struct NebFireState {
  double dt{1.0};
  double alpha{0.1};
  int pos_steps{0};
  std::vector<VecD> vel;
};

void stepBandFire(const std::vector<VecD> &neb_forces, const NEBOptions &opts, NebFireState &fire,
                  std::vector<VecD> &positions) {
  const std::size_t n_img = positions.size();
  const std::size_t dim = positions.front().size();
  double power = 0.0;
  double vel_norm2 = 0.0;
  double force_norm2 = 0.0;

  for (std::size_t img = 1U; img + 1U < n_img; ++img) {
    for (std::size_t idx = 0U; idx < dim; ++idx) {
      fire.vel[img][idx] += 0.5 * fire.dt * neb_forces[img][idx];
      power += fire.vel[img][idx] * neb_forces[img][idx];
      vel_norm2 += fire.vel[img][idx] * fire.vel[img][idx];
      force_norm2 += neb_forces[img][idx] * neb_forces[img][idx];
    }
  }
  if (power > 0.0 && force_norm2 > 1e-30) {
    const double mix = fire.alpha * std::sqrt(vel_norm2 / force_norm2);
    for (std::size_t img = 1U; img + 1U < n_img; ++img) {
      for (std::size_t idx = 0U; idx < dim; ++idx) {
        fire.vel[img][idx] = (1.0 - fire.alpha) * fire.vel[img][idx] + mix * neb_forces[img][idx];
      }
    }
    if (++fire.pos_steps > 5) {
      fire.dt = std::min(fire.dt * 1.1, 5.0);
      fire.alpha *= 0.99;
    }
  } else {
    for (auto &v_img : fire.vel) {
      std::ranges::fill(v_img, 0.0);
    }
    fire.dt = std::max(fire.dt * 0.5, 0.05);
    fire.alpha = 0.1;
    fire.pos_steps = 0;
  }

  for (std::size_t img = 1U; img + 1U < n_img; ++img) {
    VecD disp(dim, 0.0);
    double max_norm = 0.0;
    for (std::size_t idx = 0U; idx < dim; ++idx) {
      fire.vel[img][idx] += 0.5 * fire.dt * neb_forces[img][idx];
      disp[idx] = fire.dt * fire.vel[img][idx];
    }
    for (std::size_t idx = 0U; idx + 2U < dim; idx += 3U) {
      const double norm = std::sqrt(disp[idx] * disp[idx] + disp[idx + 1U] * disp[idx + 1U] +
                                    disp[idx + 2U] * disp[idx + 2U]);
      max_norm = std::max(max_norm, norm);
    }
    const double scale =
        (max_norm > opts.max_step_a && max_norm > 0.0) ? (opts.max_step_a / max_norm) : 1.0;
    for (std::size_t idx = 0U; idx < dim; ++idx) {
      positions[img][idx] += disp[idx] * scale;
    }
  }
}

} // namespace

std::expected<NEBResult, std::string> NEBDriver::run(const core::Cell &initial_cell,
                                                     const core::Cell &final_cell,
                                                     const mlip::MLIPInterface &model,
                                                     const NEBOptions &options) {
  const std::size_t natoms = initial_cell.atomCount();
  if (natoms == 0U || final_cell.atomCount() != natoms) {
    return std::unexpected("NEBDriver: initial and final cells must have matching non-zero atoms.");
  }
  if (options.num_images < 3 || options.max_steps <= 0 || options.fmax_ev_a <= 0.0) {
    return std::unexpected("NEBDriver: invalid NEB options (need num_images >= 3).");
  }

  const auto n_img = static_cast<std::size_t>(options.num_images);
  const VecD pos_init = extractPositions(initial_cell);
  const VecD pos_final = extractPositions(final_cell);
  const VecD delta_total = diffImages(initial_cell, pos_init, pos_final);

  std::vector<VecD> positions(n_img, VecD(natoms * 3U, 0.0));
  for (std::size_t img = 0U; img < n_img; ++img) {
    const double frac = static_cast<double>(img) / static_cast<double>(n_img - 1U);
    for (std::size_t idx = 0U; idx < natoms * 3U; ++idx) {
      positions[img][idx] = pos_init[idx] + frac * delta_total[idx];
    }
  }

  std::vector<double> energies(n_img, 0.0);
  std::vector<VecD> true_forces(n_img, VecD(natoms * 3U, 0.0));
  std::vector<VecD> neb_forces;
  core::Cell scratch = initial_cell;

  // Evaluate fixed endpoints once
  const auto init_out = model.evaluate(initial_cell);
  energies.front() = static_cast<double>(init_out.total_energy);
  const auto final_out = model.evaluate(final_cell);
  energies.back() = static_cast<double>(final_out.total_energy);

  NebFireState fire{.dt = options.dt_fs, .vel = std::vector<VecD>(n_img, VecD(natoms * 3U, 0.0))};
  NEBResult result{};

  for (int step = 0; step <= options.max_steps; ++step) {
    int saddle_idx = 1;
    for (std::size_t img = 1U; img + 1U < n_img; ++img) {
      writePositions(positions[img], scratch);
      const auto out = model.evaluate(scratch);
      energies[img] = static_cast<double>(out.total_energy);
      true_forces[img] = extractForces(out, natoms);
      if (energies[img] > energies[static_cast<std::size_t>(saddle_idx)]) {
        saddle_idx = static_cast<int>(img);
      }
    }

    computeBandForces(initial_cell, positions, true_forces, energies, options, saddle_idx,
                      neb_forces);
    double fmax = 0.0;
    for (std::size_t img = 1U; img + 1U < n_img; ++img) {
      for (std::size_t idx = 0U; idx + 2U < natoms * 3U; idx += 3U) {
        const auto &frc = neb_forces[img];
        const double mag = std::sqrt(frc[idx] * frc[idx] + frc[idx + 1U] * frc[idx + 1U] +
                                     frc[idx + 2U] * frc[idx + 2U]);
        fmax = std::max(fmax, mag);
      }
    }

    result.steps_taken = step;
    result.final_fmax_ev_a = fmax;
    result.saddle_index = saddle_idx;
    if (fmax <= options.fmax_ev_a) {
      result.converged = true;
      break;
    }
    if (step == options.max_steps) {
      break;
    }
    stepBandFire(neb_forces, options, fire, positions);
  }

  result.energies_ev = energies;
  result.reaction_coord_a.assign(n_img, 0.0);
  for (std::size_t img = 0U; img < n_img; ++img) {
    core::Cell frame = initial_cell;
    writePositions(positions[img], frame);
    frame.setEnergy(static_cast<real_t>(energies[img]));
    result.images.addFrame(frame);
    if (img > 0U) {
      result.reaction_coord_a[img] =
          result.reaction_coord_a[img - 1U] +
          normVec(diffImages(initial_cell, positions[img - 1U], positions[img]));
    }
  }
  const double e_saddle = energies[static_cast<std::size_t>(result.saddle_index)];
  result.forward_barrier_ev = e_saddle - energies.front();
  result.reverse_barrier_ev = e_saddle - energies.back();
  return result;
}

} // namespace correlation::simulation
