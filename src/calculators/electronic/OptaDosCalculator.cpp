/**
 * @file OptaDosCalculator.cpp
 * @brief Implementation of adaptive broadening DOS, optical JDOS, and photovoltaic SLME.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/OptaDosCalculator.hpp"
#include "math/Constants.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace correlation::calculators::electronic {

namespace {

[[nodiscard]] double estimateAdaptiveSigma(const results::ElectronicBands &bands, int spin, int kpt,
                                           int band, const AdaptiveDosSettings &settings) {
  const double eig_cur = bands.eigenvalue(spin, kpt, band);
  double grad = 0.0;
  if (kpt > 0) {
    grad = std::max(grad, std::abs(eig_cur - bands.eigenvalue(spin, kpt - 1, band)));
  }
  if (kpt + 1 < bands.num_kpoints) {
    grad = std::max(grad, std::abs(bands.eigenvalue(spin, kpt + 1, band) - eig_cur));
  }
  const double raw = settings.adaptive_factor * grad;
  return std::clamp(raw, settings.sigma_min_ev, settings.sigma_max_ev);
}

[[nodiscard]] double planckPhotonFluxEv(double energy_ev, double temp_k) noexcept {
  constexpr double KB_EV_K = 8.617333262e-5;
  constexpr double PREFACTOR = 1.52046e21; // 2*pi*e^3 / (h^3 * c^2) in m^-2 s^-1 eV^-3
  if (energy_ev <= 1e-6 || temp_k <= 0.0) {
    return 0.0;
  }
  const double exponent = energy_ev / (KB_EV_K * temp_k);
  if (exponent > 500.0) {
    return 0.0;
  }
  return PREFACTOR * (energy_ev * energy_ev) / std::expm1(exponent);
}

void addGaussianPeak(std::span<const double> grid, std::span<double> out, double center,
                     double sigma, double weight) noexcept {
  const double pref = weight / (std::sqrt(2.0 * math::PI) * sigma);
  const double inv_2s2 = 0.5 / (sigma * sigma);
  const double cutoff = 5.0 * sigma;
  for (size_t idx = 0U; idx < grid.size(); ++idx) {
    const double delta = grid[idx] - center;
    if (std::abs(delta) <= cutoff) {
      out[idx] += pref * std::exp(-delta * delta * inv_2s2);
    }
  }
}

[[nodiscard]] double kpointWeightAt(const results::ElectronicBands &bands, int kpt) noexcept {
  if (static_cast<size_t>(kpt) < bands.kpoint_weights.size()) {
    return bands.kpoint_weights[static_cast<size_t>(kpt)];
  }
  return 1.0 / static_cast<double>(bands.num_kpoints);
}

[[nodiscard]] bool hasValidBandBuffer(const results::ElectronicBands &bands) noexcept {
  if (bands.num_spins <= 0 || bands.num_kpoints <= 0 || bands.num_bands <= 0) {
    return false;
  }
  const size_t expected = static_cast<size_t>(bands.num_spins) *
                          static_cast<size_t>(bands.num_kpoints) *
                          static_cast<size_t>(bands.num_bands);
  return bands.eigenvalues_ev.size() == expected;
}

void accumulateKpointJdos(const results::ElectronicBands &bands, int spin, int kpt,
                          double spin_deg, const JdosSettings &settings, JdosResult &res) {
  const double weight = spin_deg * kpointWeightAt(bands, kpt);
  for (int val_b = 0; val_b < bands.num_bands; ++val_b) {
    const double e_val = bands.eigenvalue(spin, kpt, val_b);
    if (e_val > bands.fermi_energy_ev) {
      continue;
    }
    for (int con_b = 0; con_b < bands.num_bands; ++con_b) {
      const double e_con = bands.eigenvalue(spin, kpt, con_b);
      if (e_con <= bands.fermi_energy_ev) {
        continue;
      }
      const double photon_e = e_con - e_val;
      if (photon_e <= settings.energy_max_ev + 5.0 * settings.sigma_ev) {
        addGaussianPeak(res.photon_energies_ev, res.jdos, photon_e, settings.sigma_ev, weight);
      }
    }
  }
}

} // namespace

std::expected<AdaptiveDosResult, std::string>
OptaDosCalculator::calculateAdaptiveDos(const results::ElectronicBands &bands,
                                        const AdaptiveDosSettings &settings) {
  if (!hasValidBandBuffer(bands) || settings.energy_step_ev <= 0.0 ||
      settings.energy_max_ev <= settings.energy_min_ev || settings.sigma_min_ev <= 0.0 ||
      settings.sigma_max_ev < settings.sigma_min_ev) {
    return std::unexpected("OptaDosCalculator: invalid ElectronicBands or energy/sigma settings.");
  }

  const auto npts =
      static_cast<size_t>(std::floor((settings.energy_max_ev - settings.energy_min_ev) /
                                     settings.energy_step_ev)) +
      1U;
  AdaptiveDosResult res{};
  res.energies_ev.resize(npts, 0.0);
  res.total_dos.assign(npts, 0.0);
  for (size_t idx = 0U; idx < npts; ++idx) {
    res.energies_ev[idx] = settings.energy_min_ev + static_cast<double>(idx) * settings.energy_step_ev;
  }

  const double shift = settings.align_fermi ? bands.fermi_energy_ev : 0.0;
  const double spin_deg = (bands.num_spins == 1 && !bands.is_spin_orbit) ? 2.0 : 1.0;

  double sigma_sum = 0.0;
  size_t state_count = 0U;
  for (int spin = 0; spin < bands.num_spins; ++spin) {
    for (int kpt = 0; kpt < bands.num_kpoints; ++kpt) {
      const double weight = spin_deg * kpointWeightAt(bands, kpt);
      for (int band = 0; band < bands.num_bands; ++band) {
        const double center = bands.eigenvalue(spin, kpt, band) - shift;
        const double sigma = estimateAdaptiveSigma(bands, spin, kpt, band, settings);
        sigma_sum += sigma;
        ++state_count;
        addGaussianPeak(res.energies_ev, res.total_dos, center, sigma, weight);
      }
    }
  }

  double integral = 0.0;
  for (size_t idx = 1U; idx < npts; ++idx) {
    integral += 0.5 * (res.total_dos[idx - 1U] + res.total_dos[idx]) * settings.energy_step_ev;
  }
  res.integrated_states = integral;
  res.mean_sigma_ev = state_count > 0U ? sigma_sum / static_cast<double>(state_count) : 0.0;
  return res;
}

std::expected<JdosResult, std::string>
OptaDosCalculator::calculateJdos(const results::ElectronicBands &bands,
                                 const JdosSettings &settings) {
  if (!hasValidBandBuffer(bands) || bands.num_bands <= 1 || settings.energy_step_ev <= 0.0 ||
      settings.energy_max_ev <= 0.0 || settings.sigma_ev <= 0.0) {
    return std::unexpected("OptaDosCalculator::calculateJdos: invalid input parameters.");
  }

  const auto npts =
      static_cast<size_t>(std::floor(settings.energy_max_ev / settings.energy_step_ev)) + 1U;
  JdosResult res{};
  res.photon_energies_ev.resize(npts, 0.0);
  res.jdos.assign(npts, 0.0);
  for (size_t idx = 0U; idx < npts; ++idx) {
    res.photon_energies_ev[idx] = static_cast<double>(idx) * settings.energy_step_ev;
  }

  const double spin_deg = (bands.num_spins == 1 && !bands.is_spin_orbit) ? 2.0 : 1.0;
  for (int spin = 0; spin < bands.num_spins; ++spin) {
    for (int kpt = 0; kpt < bands.num_kpoints; ++kpt) {
      accumulateKpointJdos(bands, spin, kpt, spin_deg, settings, res);
    }
  }
  return res;
}

std::expected<SlmeResult, std::string>
OptaDosCalculator::calculateSlme(std::span<const double> energies_ev,
                                 std::span<const double> absorption_cm1, const SlmeInput &input) {
  if (energies_ev.size() < 2U || energies_ev.size() != absorption_cm1.size() ||
      input.band_gap_ev <= 0.0 || input.thickness_um <= 0.0 || input.temperature_k <= 0.0) {
    return std::unexpected("OptaDosCalculator::calculateSlme: invalid spectrum or parameters.");
  }

  constexpr double ELEMENTARY_CHARGE = 1.602176634e-19;
  constexpr double KB_EV_K = 8.617333262e-5;
  constexpr double SOLAR_TEMP_K = 5778.0;
  constexpr double SOLAR_SOLID_ANGLE_SCALE = 2.16e-5; // (R_sun / AU)^2 -> ~1000 W/m^2

  const double thickness_cm = input.thickness_um * 1e-4;
  const double delta_gap = std::max(0.0, input.direct_gap_ev - input.band_gap_ev);
  const double rad_frac = std::exp(-delta_gap / (KB_EV_K * input.temperature_k));

  double j_sc_a_m2 = 0.0;
  double j_0r_a_m2 = 0.0;
  double p_in_w_m2 = 0.0;

  for (size_t idx = 1U; idx < energies_ev.size(); ++idx) {
    const double e_mid = 0.5 * (energies_ev[idx - 1U] + energies_ev[idx]);
    const double d_energy = energies_ev[idx] - energies_ev[idx - 1U];
    if (d_energy <= 0.0 || e_mid <= 0.0) {
      continue;
    }
    const double alpha_mid = std::max(0.0, 0.5 * (absorption_cm1[idx - 1U] + absorption_cm1[idx]));
    const double absorptivity =
        (e_mid >= input.band_gap_ev) ? (1.0 - std::exp(-2.0 * alpha_mid * thickness_cm)) : 0.0;

    const double phi_sun = SOLAR_SOLID_ANGLE_SCALE * planckPhotonFluxEv(e_mid, SOLAR_TEMP_K);
    const double phi_bb = planckPhotonFluxEv(e_mid, input.temperature_k);

    p_in_w_m2 += phi_sun * (e_mid * ELEMENTARY_CHARGE) * d_energy;
    j_sc_a_m2 += ELEMENTARY_CHARGE * absorptivity * phi_sun * d_energy;
    j_0r_a_m2 += ELEMENTARY_CHARGE * absorptivity * phi_bb * d_energy;
  }

  if (rad_frac <= 1e-30 || j_sc_a_m2 <= 0.0 || j_0r_a_m2 <= 0.0 || p_in_w_m2 <= 0.0) {
    return SlmeResult{.radiative_fraction = rad_frac};
  }
  const double j_0_a_m2 = j_0r_a_m2 / rad_frac;

  const double kt_v = KB_EV_K * input.temperature_k;
  const double v_oc = kt_v * std::log1p(j_sc_a_m2 / j_0_a_m2);

  double max_power = 0.0;
  constexpr int VOLTAGE_STEPS = 400;
  for (int step = 1; step < VOLTAGE_STEPS; ++step) {
    const double volt = v_oc * (static_cast<double>(step) / static_cast<double>(VOLTAGE_STEPS));
    const double j_net = j_sc_a_m2 - j_0_a_m2 * std::expm1(volt / kt_v);
    max_power = std::max(max_power, volt * j_net);
  }

  SlmeResult res{};
  res.j_sc_ma_cm2 = j_sc_a_m2 * 0.1; // 1 A/m^2 = 0.1 mA/cm^2
  res.v_oc_v = v_oc;
  res.fill_factor = (v_oc * j_sc_a_m2 > 0.0) ? (max_power / (v_oc * j_sc_a_m2)) : 0.0;
  res.efficiency_percent = std::clamp(100.0 * max_power / p_in_w_m2, 0.0, 100.0);
  res.radiative_fraction = rad_frac;
  return res;
}

} // namespace correlation::calculators::electronic
