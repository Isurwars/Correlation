/**
 * @file InfraredRamanCalculator.cpp
 * @brief Implementation of Born-charge IR intensity and Lorentzian-broadened IR/Raman spectra.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/InfraredRamanCalculator.hpp"

#include <array>
#include <cmath>
#include <complex>
#include <numbers>
#include <vector>

namespace correlation::calculators::phonon {

namespace {

using Mat3 = std::array<std::array<double, 3>, 3>;

[[nodiscard]] std::vector<Mat3> prepareBornCharges(const std::vector<Mat3> &raw, bool enforce_asr) {
  std::vector<Mat3> born = raw;
  if (!enforce_asr || born.empty()) {
    return born;
  }
  Mat3 mean{};
  for (const auto &tensor : born) {
    for (std::size_t row = 0U; row < 3U; ++row) {
      for (std::size_t col = 0U; col < 3U; ++col) {
        mean.at(row).at(col) += tensor.at(row).at(col);
      }
    }
  }
  const auto inv_n = 1.0 / static_cast<double>(born.size());
  for (auto &tensor : born) {
    for (std::size_t row = 0U; row < 3U; ++row) {
      for (std::size_t col = 0U; col < 3U; ++col) {
        tensor.at(row).at(col) -= mean.at(row).at(col) * inv_n;
      }
    }
  }
  return born;
}

[[nodiscard]] double computeModeIrIntensity(const results::PhononMode &mode,
                                            const std::vector<Mat3> &born,
                                            std::span<const double> masses) noexcept {
  if (mode.eigenvectors.size() != born.size() || masses.size() != born.size()) {
    return mode.ir_intensity.value_or(0.0);
  }
  std::array<std::complex<double>, 3> dipole{std::complex<double>{0.0, 0.0},
                                             std::complex<double>{0.0, 0.0},
                                             std::complex<double>{0.0, 0.0}};
  for (std::size_t atom = 0U; atom < born.size(); ++atom) {
    const double inv_sqrt_m = masses[atom] > 0.0 ? 1.0 / std::sqrt(masses[atom]) : 0.0;
    const auto &evec = mode.eigenvectors[atom];
    for (std::size_t alpha = 0U; alpha < 3U; ++alpha) {
      for (std::size_t beta = 0U; beta < 3U; ++beta) {
        dipole.at(alpha) += born[atom].at(alpha).at(beta) * evec.at(beta) * inv_sqrt_m;
      }
    }
  }
  return std::norm(dipole[0]) + std::norm(dipole[1]) + std::norm(dipole[2]);
}

[[nodiscard]] std::expected<std::size_t, std::string>
findGammaQpointIndex(const results::PhononData &phonons) {
  if (phonons.qpoints.empty()) {
    return 0U;
  }
  const std::size_t limit = std::min(phonons.qpoints.size(), phonons.modes_by_qpoint.size());
  for (std::size_t idx = 0U; idx < limit; ++idx) {
    const auto &qpt = phonons.qpoints[idx];
    const double norm2 = qpt[0] * qpt[0] + qpt[1] * qpt[1] + qpt[2] * qpt[2];
    if (norm2 < 1e-10) {
      return idx;
    }
  }
  return std::unexpected("InfraredRamanCalculator: PhononData does not contain a Gamma q-point.");
}

void addLorentzianPeak(double center_cm1, double intensity, double half_gamma,
                       const std::vector<double> &grid, std::vector<double> &spectrum) noexcept {
  if (intensity <= 0.0 || center_cm1 <= 0.0) {
    return;
  }
  const double pref = (intensity * half_gamma) / std::numbers::pi;
  const double hg2 = half_gamma * half_gamma;
  for (std::size_t idx = 0U; idx < grid.size(); ++idx) {
    const double diff = grid[idx] - center_cm1;
    spectrum[idx] += pref / (diff * diff + hg2);
  }
}

} // namespace

std::expected<VibrationalSpectrumResult, std::string> InfraredRamanCalculator::calculate(
    const results::PhononData &phonons, const results::DielectricData &dielectric,
    std::span<const double> atomic_masses_da, const VibrationalSpectrumOptions &options) {
  if (phonons.modes_by_qpoint.empty() || phonons.modes_by_qpoint.front().empty()) {
    return std::unexpected("InfraredRamanCalculator: PhononData contains no Gamma-point modes.");
  }
  if (options.fwhm_cm1 <= 0.0 || options.freq_max_cm1 <= options.freq_min_cm1 ||
      options.num_points < 2U) {
    return std::unexpected("InfraredRamanCalculator: invalid frequency grid or FWHM.");
  }

  const auto gamma_idx = findGammaQpointIndex(phonons);
  if (!gamma_idx.has_value()) {
    return std::unexpected(gamma_idx.error());
  }
  const auto &gamma_modes = phonons.modes_by_qpoint[gamma_idx.value()];
  if (gamma_modes.empty()) {
    return std::unexpected("InfraredRamanCalculator: PhononData contains no Gamma-point modes.");
  }
  const auto born = prepareBornCharges(dielectric.born_charges, options.enforce_acoustic_sum_rule);
  if (!born.empty()) {
    if (atomic_masses_da.size() != born.size()) {
      return std::unexpected(
          "InfraredRamanCalculator: atomic_masses_da size must match Born charge tensor count.");
    }
    for (const double mass : atomic_masses_da) {
      if (!std::isfinite(mass) || mass <= 0.0) {
        return std::unexpected(
            "InfraredRamanCalculator: all atomic masses must be finite and > 0.");
      }
    }
    for (const auto &mode : gamma_modes) {
      if (!mode.eigenvectors.empty() && mode.eigenvectors.size() != born.size()) {
        return std::unexpected(
            "InfraredRamanCalculator: phonon eigenvector size must match Born charge tensor count.");
      }
    }
  }

  VibrationalSpectrumResult out{};
  out.frequencies_cm1.resize(options.num_points);
  const double step =
      (options.freq_max_cm1 - options.freq_min_cm1) / static_cast<double>(options.num_points - 1U);
  for (std::size_t idx = 0U; idx < options.num_points; ++idx) {
    out.frequencies_cm1[idx] = options.freq_min_cm1 + static_cast<double>(idx) * step;
  }
  out.ir_spectrum.assign(options.num_points, 0.0);
  out.raman_spectrum.assign(options.num_points, 0.0);

  const double half_gamma = 0.5 * options.fwhm_cm1;
  for (const auto &mode : gamma_modes) {
    const double ir_val = !born.empty() ? computeModeIrIntensity(mode, born, atomic_masses_da)
                                        : mode.ir_intensity.value_or(0.0);
    const double raman_val = mode.raman_activity.value_or(0.0);
    out.mode_frequencies_cm1.push_back(mode.frequency_cm1);
    out.ir_intensities.push_back(ir_val);
    out.raman_activities.push_back(raman_val);
    addLorentzianPeak(mode.frequency_cm1, ir_val, half_gamma, out.frequencies_cm1, out.ir_spectrum);
    addLorentzianPeak(mode.frequency_cm1, raman_val, half_gamma, out.frequencies_cm1,
                      out.raman_spectrum);
  }
  return out;
}

} // namespace correlation::calculators::phonon
