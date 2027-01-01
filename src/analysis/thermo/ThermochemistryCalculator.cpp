/**
 * @file ThermochemistryCalculator.cpp
 * @brief Implementation of harmonic adsorbate and ideal-gas thermochemistry with quasi-RRHO.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ThermochemistryCalculator.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

namespace correlation::analysis::thermo {

namespace {

constexpr double KB_EV_PER_K = 8.617333262e-5;
constexpr double HC_EV_CM = 1.239841984e-4;
constexpr double KB_SI = 1.380649e-23;
constexpr double PLANCK_SI = 6.62607015e-34;
constexpr double AMU_TO_KG = 1.66053906660e-27;
constexpr double BAR_TO_PA = 1.0e5;

struct VibThermoParts {
  double zpe_ev{0.0};
  double thermal_vib_ev{0.0};
  double entropy_vib_ev_per_k{0.0};
  int real_mode_count{0};
  int imaginary_mode_count{0};
};

[[nodiscard]] VibThermoParts computeHarmonicVibThermo(std::span<const double> freqs_cm1,
                                                      double temperature_k, double cutoff_cm1) {
  VibThermoParts parts{};
  const double thermal_scale = KB_EV_PER_K * temperature_k;
  const double rotor_entropy =
      KB_EV_PER_K * (0.5 + std::log(std::max(1.0, temperature_k / 100.0)));

  for (const double freq_cm1 : freqs_cm1) {
    if (freq_cm1 < -1.0) {
      ++parts.imaginary_mode_count;
      continue;
    }
    if (freq_cm1 <= 1.0) {
      continue;
    }
    ++parts.real_mode_count;
    const double mode_energy = freq_cm1 * HC_EV_CM;
    parts.zpe_ev += 0.5 * mode_energy;
    const double planck_ratio = mode_energy / thermal_scale;
    if (planck_ratio >= 700.0) {
      continue;
    }
    const double exp_term = std::exp(planck_ratio);
    const double bose_denom = exp_term - 1.0;
    parts.thermal_vib_ev += mode_energy / bose_denom;
    const double harm_entropy =
        KB_EV_PER_K * ((planck_ratio / bose_denom) - std::log1p(-std::exp(-planck_ratio)));
    const double qrrho_weight =
        (cutoff_cm1 > 0.0) ? (1.0 / (1.0 + std::pow(cutoff_cm1 / freq_cm1, 4.0))) : 1.0;
    parts.entropy_vib_ev_per_k +=
        (qrrho_weight * harm_entropy) + ((1.0 - qrrho_weight) * rotor_entropy);
  }
  return parts;
}

[[nodiscard]] double
computeTranslationalEntropyEvPerK(const ThermochemistryOptions &opts) noexcept {
  const double mass_kg = opts.molecular_mass_amu * AMU_TO_KG;
  const double pressure_pa = opts.pressure_bar * BAR_TO_PA;
  const double thermal_factor =
      (2.0 * std::numbers::pi * mass_kg * KB_SI * opts.temperature_k) / (PLANCK_SI * PLANCK_SI);
  const double q_trans = std::pow(thermal_factor, 1.5) * (KB_SI * opts.temperature_k / pressure_pa);
  return KB_EV_PER_K * (std::log(std::max(q_trans, 1.0)) + 2.5);
}

} // namespace

std::expected<ThermochemistryResult, std::string>
ThermochemistryCalculator::compute(double electronic_energy_ev, std::span<const double> freqs_cm1,
                                   const ThermochemistryOptions &opts) {
  if (!std::isfinite(electronic_energy_ev)) {
    return std::unexpected("ThermochemistryCalculator: electronic energy must be finite.");
  }
  if (!std::isfinite(opts.temperature_k) || opts.temperature_k <= 0.0) {
    return std::unexpected("ThermochemistryCalculator: temperature must be finite and > 0 K.");
  }
  if (opts.regime == ThermoRegime::IdealGas &&
      (!std::isfinite(opts.molecular_mass_amu) || opts.molecular_mass_amu <= 0.0 ||
       !std::isfinite(opts.pressure_bar) || opts.pressure_bar <= 0.0)) {
    return std::unexpected(
        "ThermochemistryCalculator: IdealGas requires positive molecular_mass_amu and pressure_bar.");
  }

  const auto vib = computeHarmonicVibThermo(freqs_cm1, opts.temperature_k, opts.quasi_rrho_cutoff_cm1);
  double thermal_enthalpy = vib.thermal_vib_ev;
  double total_entropy = vib.entropy_vib_ev_per_k;

  if (opts.regime == ThermoRegime::IdealGas) {
    // Translational enthalpy (3/2 kBT + kBT PV term) + rotational enthalpy (kBT linear, 3/2 kBT nonlinear)
    const double rot_dof_factor = opts.is_linear ? 1.0 : 1.5;
    thermal_enthalpy += (2.5 + rot_dof_factor) * KB_EV_PER_K * opts.temperature_k;
    total_entropy += computeTranslationalEntropyEvPerK(opts);
  }

  ThermochemistryResult out{};
  out.electronic_energy_ev = electronic_energy_ev;
  out.zpe_ev = vib.zpe_ev;
  out.thermal_enthalpy_ev = thermal_enthalpy;
  out.entropy_ev_per_k = total_entropy;
  out.t_delta_s_ev = opts.temperature_k * total_entropy;
  out.enthalpy_ev = electronic_energy_ev + vib.zpe_ev + thermal_enthalpy;
  out.gibbs_free_energy_ev = out.enthalpy_ev - out.t_delta_s_ev;
  out.real_mode_count = vib.real_mode_count;
  out.imaginary_mode_count = vib.imaginary_mode_count;
  return out;
}

} // namespace correlation::analysis::thermo
