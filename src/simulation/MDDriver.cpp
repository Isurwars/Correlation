/**
 * @file MDDriver.cpp
 * @brief Implementation of double-precision NVE, NVT (Langevin / Nosé-Hoover), and NPT MD driver.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "simulation/MDDriver.hpp"

#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

namespace correlation::simulation {

namespace {

// Unit conversions for (A, eV, fs, Da):
// 1 eV / (Da * A) = 9.648533212e-3 A / fs^2
constexpr double K_FORCE_TO_ACCEL = 9.648533212e-3;
// 1 Da * (A/fs)^2 = 103.64269656 eV  (1 / K_FORCE_TO_ACCEL)
constexpr double K_MASS_VEL2_TO_EV = 1.0 / K_FORCE_TO_ACCEL;
// Boltzmann constant in eV / K
constexpr double K_BOLTZMANN_EV_K = 8.617333262e-5;
constexpr double K_EV_A3_TO_GPA = 160.21766208;

[[nodiscard]] std::vector<double> extractMasses(const core::Cell &cell) {
  const auto &atoms = cell.atoms();
  std::vector<double> masses(atoms.size(), 1.0);
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto mass_opt = physics::findAtomicMass(atoms[idx].element().symbol);
    masses[idx] = mass_opt.has_value() ? static_cast<double>(*mass_opt) : 12.0;
  }
  return masses;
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

void writeStateToCell(const std::vector<double> &pos, const std::vector<double> &vel,
                      core::Cell &cell) {
  auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    atoms[idx].setPosition({static_cast<real_t>(pos[idx * 3U + 0U]),
                            static_cast<real_t>(pos[idx * 3U + 1U]),
                            static_cast<real_t>(pos[idx * 3U + 2U])});
    cell.setAtomVelocity(idx, {static_cast<real_t>(vel[idx * 3U + 0U]),
                               static_cast<real_t>(vel[idx * 3U + 1U]),
                               static_cast<real_t>(vel[idx * 3U + 2U])});
  }
}

[[nodiscard]] double computeKineticEnergyEv(const std::vector<double> &vel,
                                            const std::vector<double> &masses) noexcept {
  double sum = 0.0;
  for (std::size_t idx = 0U; idx < masses.size(); ++idx) {
    const double vel_x = vel[idx * 3U + 0U];
    const double vel_y = vel[idx * 3U + 1U];
    const double vel_z = vel[idx * 3U + 2U];
    sum += 0.5 * masses[idx] * (vel_x * vel_x + vel_y * vel_y + vel_z * vel_z);
  }
  return sum * K_MASS_VEL2_TO_EV;
}

[[nodiscard]] double computeTemperatureK(double kinetic_ev, std::size_t natoms,
                                         bool full_dof = false) noexcept {
  const double dof = (full_dof || natoms <= 1U) ? static_cast<double>(3U * natoms)
                                                : static_cast<double>(3U * natoms - 3U);
  return (2.0 * kinetic_ev) / (dof * K_BOLTZMANN_EV_K);
}

void initMaxwellBoltzmann(const std::vector<double> &masses, double temperature_k,
                          std::mt19937_64 &rng, std::vector<double> &vel) {
  const std::size_t natoms = masses.size();
  vel.assign(natoms * 3U, 0.0);
  if (temperature_k <= 0.0 || natoms == 0U) {
    return;
  }
  std::normal_distribution<double> normal(0.0, 1.0);
  double total_mass = 0.0;
  std::array<double, 3> com_vel{0.0, 0.0, 0.0};

  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    const double sigma =
        std::sqrt((K_BOLTZMANN_EV_K * temperature_k) / (masses[idx] * K_MASS_VEL2_TO_EV));
    for (std::size_t comp = 0U; comp < 3U; ++comp) {
      const double v_comp = sigma * normal(rng);
      vel[idx * 3U + comp] = v_comp;
      com_vel.at(comp) += masses[idx] * v_comp;
    }
    total_mass += masses[idx];
  }
  if (natoms > 1U && total_mass > 0.0) {
    for (std::size_t idx = 0U; idx < natoms; ++idx) {
      for (std::size_t comp = 0U; comp < 3U; ++comp) {
        vel[idx * 3U + comp] -= com_vel.at(comp) / total_mass;
      }
    }
  }
  const double cur_temp = computeTemperatureK(computeKineticEnergyEv(vel, masses), natoms);
  if (cur_temp > 1e-12) {
    const double scale = std::sqrt(temperature_k / cur_temp);
    for (double &val : vel) {
      val *= scale;
    }
  }
}

void applyLangevinStep(const std::vector<double> &masses, const MDOptions &opts,
                       std::mt19937_64 &rng, std::vector<double> &vel) {
  const double decay_c1 = std::exp(-opts.friction_inv_fs * opts.timestep_fs);
  const double c2_pref = std::sqrt(std::max(0.0, 1.0 - decay_c1 * decay_c1));
  std::normal_distribution<double> normal(0.0, 1.0);
  for (std::size_t idx = 0U; idx < masses.size(); ++idx) {
    const double sigma =
        std::sqrt((K_BOLTZMANN_EV_K * opts.temperature_k) / (masses[idx] * K_MASS_VEL2_TO_EV));
    for (std::size_t comp = 0U; comp < 3U; ++comp) {
      vel[idx * 3U + comp] = decay_c1 * vel[idx * 3U + comp] + c2_pref * sigma * normal(rng);
    }
  }
}

void applyNoseHooverStep(const std::vector<double> &masses, const MDOptions &opts, double &nh_xi,
                         std::vector<double> &vel, double barostat_ke_ev = 0.0,
                         double extra_dof = 0.0) noexcept {
  const std::size_t natoms = masses.size();
  const double dof = (natoms > 1U ? static_cast<double>(3U * natoms - 3U) : 3.0) + extra_dof;
  const double ke_ev = computeKineticEnergyEv(vel, masses) + barostat_ke_ev;
  const double target_ke = 0.5 * dof * K_BOLTZMANN_EV_K * opts.temperature_k;
  const double q_mass = std::max(1e-6, dof * K_BOLTZMANN_EV_K * std::max(opts.temperature_k, 1.0) *
                                           opts.thermostat_tau_fs * opts.thermostat_tau_fs);
  const double half_dt = 0.5 * opts.timestep_fs;
  nh_xi += half_dt * (2.0 * (ke_ev - target_ke) / q_mass);
  const double scale = std::exp(-nh_xi * opts.timestep_fs);
  for (double &val : vel) {
    val *= scale;
  }
  const double ke_after = computeKineticEnergyEv(vel, masses) + barostat_ke_ev * scale * scale;
  nh_xi += half_dt * (2.0 * (ke_after - target_ke) / q_mass);
}

void scaleCellIsotropically(double scale, core::Cell &cell, std::vector<double> &positions) {
  const auto &lat = cell.latticeVectors();
  const auto scale_r = static_cast<real_t>(scale);
  core::Cell scaled(lat[0] * scale_r, lat[1] * scale_r, lat[2] * scale_r);
  const auto &atoms = cell.atoms();
  for (std::size_t idx = 0U; idx < atoms.size(); ++idx) {
    positions[idx * 3U + 0U] *= scale;
    positions[idx * 3U + 1U] *= scale;
    positions[idx * 3U + 2U] *= scale;
    scaled.addAtom(atoms[idx].element().symbol, {static_cast<real_t>(positions[idx * 3U + 0U]),
                                                 static_cast<real_t>(positions[idx * 3U + 1U]),
                                                 static_cast<real_t>(positions[idx * 3U + 2U])});
  }
  scaled.properties() = cell.properties();
  cell = std::move(scaled);
}

void applyBerendsenBarostat(const mlip::MLIPOutput &out, double kinetic_ev, const MDOptions &opts,
                            core::Cell &cell, std::vector<double> &positions) {
  const auto vol = static_cast<double>(cell.volume());
  if (vol <= 0.0 || opts.barostat_tau_fs <= 0.0) {
    return;
  }
  const auto &stress = out.stress;
  const double virial_p =
      -static_cast<double>(stress[0][0] + stress[1][1] + stress[2][2]) * K_EV_A3_TO_GPA / 3.0;
  const double kinetic_p = (2.0 * kinetic_ev / (3.0 * vol)) * K_EV_A3_TO_GPA;
  const double inst_p = virial_p + kinetic_p;
  const double mu_cubed = 1.0 - (opts.timestep_fs / opts.barostat_tau_fs) *
                                    opts.compressibility_inv_gpa * (opts.pressure_gpa - inst_p);
  const double scale = std::cbrt(std::clamp(mu_cubed, 0.94, 1.06));
  scaleCellIsotropically(scale, cell, positions);
}

[[nodiscard]] double computeMtkBarostatMass(std::size_t natoms, const MDOptions &opts) noexcept {
  const double dof = natoms > 1U ? static_cast<double>(3U * natoms - 3U) : 3.0;
  const double kbt = K_BOLTZMANN_EV_K * std::max(opts.temperature_k, 1.0);
  return std::max(1e-4, (dof + 3.0) * kbt * opts.barostat_tau_fs * opts.barostat_tau_fs);
}

void halfKickMtkBarostat(const mlip::MLIPOutput &out, double kinetic_ev, std::size_t natoms,
                         const MDOptions &opts, double half_dt, double &barostat_vel,
                         double volume_a3) noexcept {
  if (volume_a3 <= 0.0 || opts.barostat_tau_fs <= 0.0) {
    return;
  }
  const double dof = natoms > 1U ? static_cast<double>(3U * natoms - 3U) : 3.0;
  const double w_mass = computeMtkBarostatMass(natoms, opts);
  const auto &stress = out.stress;
  const double virial_p =
      -static_cast<double>(stress[0][0] + stress[1][1] + stress[2][2]) * K_EV_A3_TO_GPA / 3.0;
  const double kinetic_p = (2.0 * kinetic_ev / (3.0 * volume_a3)) * K_EV_A3_TO_GPA;
  const double delta_p_ev_a3 = (virial_p + kinetic_p - opts.pressure_gpa) / K_EV_A3_TO_GPA;
  const double mtk_force = 3.0 * volume_a3 * delta_p_ev_a3 + (6.0 * kinetic_ev / dof);
  barostat_vel += half_dt * (mtk_force / w_mass);
}

void applyMtkCellDrift(std::size_t natoms, double dt_fs, double barostat_vel, core::Cell &cell,
                       std::vector<double> &positions, std::vector<double> &velocities) {
  const double dof = natoms > 1U ? static_cast<double>(3U * natoms - 3U) : 3.0;
  const double d_eps = std::clamp(barostat_vel * dt_fs, -0.02, 0.02);
  scaleCellIsotropically(std::exp(d_eps), cell, positions);
  const double vel_scale = std::exp(-(1.0 + 3.0 / dof) * d_eps);
  for (double &vel_comp : velocities) {
    vel_comp *= vel_scale;
  }
}

void halfKickVelocities(const mlip::MLIPOutput &out, const std::vector<double> &masses,
                        double half_dt, std::vector<double> &vel) noexcept {
  const std::size_t count = std::min(masses.size(), out.forces.size());
  for (std::size_t idx = 0U; idx < count; ++idx) {
    const double factor = half_dt * K_FORCE_TO_ACCEL / masses[idx];
    vel[idx * 3U + 0U] += factor * static_cast<double>(out.forces[idx].x());
    vel[idx * 3U + 1U] += factor * static_cast<double>(out.forces[idx].y());
    vel[idx * 3U + 2U] += factor * static_cast<double>(out.forces[idx].z());
  }
}

void loadInitialVelocities(const core::Cell &initial_cell, const std::vector<double> &masses,
                           const MDOptions &options, std::mt19937_64 &rng,
                           std::vector<double> &velocities) {
  if (options.initialize_velocities) {
    initMaxwellBoltzmann(masses, options.temperature_k, rng, velocities);
    return;
  }
  if (!initial_cell.hasVelocities()) {
    return;
  }
  const std::size_t natoms = initial_cell.atomCount();
  for (std::size_t idx = 0U; idx < natoms; ++idx) {
    const auto vel = initial_cell.atomVelocity(idx);
    velocities[idx * 3U + 0U] = static_cast<double>(vel.x());
    velocities[idx * 3U + 1U] = static_cast<double>(vel.y());
    velocities[idx * 3U + 2U] = static_cast<double>(vel.z());
  }
}

void advanceMdStep(const mlip::MLIPInterface &model, const std::vector<double> &masses,
                   const MDOptions &options, double half_dt, std::mt19937_64 &rng, double &nh_xi,
                   double &barostat_vel, std::vector<double> &positions,
                   std::vector<double> &velocities, core::Cell &cell, mlip::MLIPOutput &out) {
  if (options.ensemble == MDEnsemble::NPTMTK) {
    const double ke_pre = computeKineticEnergyEv(velocities, masses);
    halfKickMtkBarostat(out, ke_pre, masses.size(), options, half_dt, barostat_vel,
                        static_cast<double>(cell.volume()));
  }
  halfKickVelocities(out, masses, half_dt, velocities);
  for (std::size_t idx = 0U; idx < positions.size(); ++idx) {
    positions[idx] += half_dt * velocities[idx];
  }
  if (options.ensemble == MDEnsemble::NVTLangevin || options.ensemble == MDEnsemble::NPTBerendsen) {
    applyLangevinStep(masses, options, rng, velocities);
  } else if (options.ensemble == MDEnsemble::NVTNoseHoover) {
    applyNoseHooverStep(masses, options, nh_xi, velocities);
  } else if (options.ensemble == MDEnsemble::NPTMTK) {
    const double w_mass = computeMtkBarostatMass(masses.size(), options);
    const double baro_ke = 0.5 * w_mass * barostat_vel * barostat_vel;
    applyNoseHooverStep(masses, options, nh_xi, velocities, baro_ke, 1.0);
    barostat_vel *= std::exp(-nh_xi * options.timestep_fs);
    applyMtkCellDrift(masses.size(), options.timestep_fs, barostat_vel, cell, positions,
                      velocities);
  }
  for (std::size_t idx = 0U; idx < positions.size(); ++idx) {
    positions[idx] += half_dt * velocities[idx];
  }
  writeStateToCell(positions, velocities, cell);
  out = model.evaluate(cell);
  halfKickVelocities(out, masses, half_dt, velocities);

  if (options.ensemble == MDEnsemble::NPTBerendsen) {
    const double ekin_now = computeKineticEnergyEv(velocities, masses);
    applyBerendsenBarostat(out, ekin_now, options, cell, positions);
    writeStateToCell(positions, velocities, cell);
    out = model.evaluate(cell);
  } else if (options.ensemble == MDEnsemble::NPTMTK) {
    const double ke_post = computeKineticEnergyEv(velocities, masses);
    halfKickMtkBarostat(out, ke_post, masses.size(), options, half_dt, barostat_vel,
                        static_cast<double>(cell.volume()));
    writeStateToCell(positions, velocities, cell);
  } else {
    writeStateToCell(positions, velocities, cell);
  }
}

} // namespace

std::expected<MDResult, std::string> MDDriver::run(const core::Cell &initial_cell,
                                                   const mlip::MLIPInterface &model,
                                                   const MDOptions &options,
                                                   const ProgressCallback &progress) {
  const std::size_t natoms = initial_cell.atomCount();
  if (natoms == 0U) {
    return std::unexpected("MDDriver: input Cell has zero atoms.");
  }
  const bool is_npt =
      (options.ensemble == MDEnsemble::NPTBerendsen || options.ensemble == MDEnsemble::NPTMTK);
  if (options.num_steps <= 0 || !std::isfinite(options.timestep_fs) || options.timestep_fs <= 0.0 ||
      !std::isfinite(options.temperature_k) || options.temperature_k < 0.0 ||
      !std::isfinite(options.friction_inv_fs) || options.friction_inv_fs < 0.0 ||
      !std::isfinite(options.thermostat_tau_fs) || options.thermostat_tau_fs <= 0.0 ||
      (is_npt && (!std::isfinite(options.barostat_tau_fs) || options.barostat_tau_fs <= 0.0 ||
                  !std::isfinite(options.compressibility_inv_gpa) ||
                  options.compressibility_inv_gpa <= 0.0))) {
    return std::unexpected("MDDriver: invalid or non-finite MD options.");
  }

  core::Cell cell = initial_cell;
  const std::vector<double> masses = extractMasses(cell);
  std::vector<double> positions = extractPositions(cell);
  std::vector<double> velocities(natoms * 3U, 0.0);
  std::mt19937_64 rng(options.random_seed);
  loadInitialVelocities(initial_cell, masses, options, rng, velocities);
  writeStateToCell(positions, velocities, cell);

  MDResult result;
  result.thermo.column_names = {"Step", "Time_fs", "Temp_K", "Epot_eV", "Ekin_eV", "Etot_eV"};
  const int stride = std::max(1, options.trajectory_stride);
  const double half_dt = 0.5 * options.timestep_fs;
  double nh_xi = 0.0;
  double barostat_vel = 0.0;

  mlip::MLIPOutput out = model.evaluate(cell);
  double initial_total_e = 0.0;
  double temp_sum = 0.0;
  double etot_sum = 0.0;

  const bool use_full_dof =
      (options.ensemble == MDEnsemble::NVTLangevin || options.ensemble == MDEnsemble::NPTBerendsen);

  for (int step = 0; step <= options.num_steps; ++step) {
    const auto epot = static_cast<double>(out.total_energy);
    const double ekin = computeKineticEnergyEv(velocities, masses);
    const double etot = epot + ekin;
    const double temp_k = computeTemperatureK(ekin, natoms, use_full_dof);
    if (step == 0) {
      initial_total_e = etot;
    }
    temp_sum += temp_k;
    etot_sum += etot;

    cell.setEnergy(out.total_energy);
    if (step % stride == 0 || step == options.num_steps) {
      result.trajectory.addFrame(cell);
    }
    result.thermo.columns["Step"].push_back(static_cast<double>(step));
    result.thermo.columns["Time_fs"].push_back(static_cast<double>(step) * options.timestep_fs);
    result.thermo.columns["Temp_K"].push_back(temp_k);
    result.thermo.columns["Epot_eV"].push_back(epot);
    result.thermo.columns["Ekin_eV"].push_back(ekin);
    result.thermo.columns["Etot_eV"].push_back(etot);
    if (progress) {
      progress(step, temp_k, etot);
    }

    if (step == options.num_steps) {
      result.energy_drift_ev = etot - initial_total_e;
      break;
    }

    advanceMdStep(model, masses, options, half_dt, rng, nh_xi, barostat_vel, positions, velocities,
                  cell, out);
  }

  const auto n_samples = static_cast<double>(options.num_steps + 1);
  result.mean_temperature_k = temp_sum / n_samples;
  result.mean_total_energy_ev = etot_sum / n_samples;
  result.final_cell = std::move(cell);
  return result;
}

} // namespace correlation::simulation
