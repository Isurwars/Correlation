/**
 * @file DosAnalyzer.cpp
 * @brief Implementation of electronic TDOS/PDOS broadening and d-band center analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/DosAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

namespace {

[[nodiscard]] std::string angularMomentumLabel(int l_num) {
  switch (l_num) {
  case 0:
    return "s";
  case 1:
    return "p";
  case 2:
    return "d";
  case 3:
    return "f";
  default:
    return "l" + std::to_string(l_num);
  }
}

[[nodiscard]] double evalKernel(double de, double sigma, BroadeningKind kind) noexcept {
  if (kind == BroadeningKind::Lorentzian) {
    return (sigma / std::numbers::pi) / (de * de + sigma * sigma);
  }
  const double inv = 1.0 / (sigma * std::sqrt(2.0 * std::numbers::pi));
  const double u = de / sigma;
  return inv * std::exp(-0.5 * u * u);
}

void accumulatePeak(std::vector<double> &curve, const std::vector<double> &grid, double center,
                    double weight, double sigma, BroadeningKind kind) {
  if (weight == 0.0 || grid.empty()) {
    return;
  }
  const double cutoff = (kind == BroadeningKind::Gaussian) ? (6.0 * sigma) : (15.0 * sigma);
  const auto it_lo = std::ranges::lower_bound(grid, center - cutoff);
  const auto it_hi = std::ranges::upper_bound(grid, center + cutoff);
  const auto i0 = static_cast<size_t>(std::distance(grid.begin(), it_lo));
  const auto i1 = static_cast<size_t>(std::distance(grid.begin(), it_hi));

  for (size_t i = i0; i < i1; ++i) {
    curve[i] += weight * evalKernel(grid[i] - center, sigma, kind);
  }
}

void accumulatePdosForState(const results::PdosWeights &pdos, const core::Cell *cell, int spin,
                            int kpt, int band, double center, double k_weight_spin,
                            const DosSettings &settings, DosResult &out) {
  const size_t n_pts = out.energies_ev.size();
  for (int orb = 0; orb < pdos.num_orbitals; ++orb) {
    const double pw = pdos.weight(spin, kpt, band, orb) * k_weight_spin;
    if (std::abs(pw) < 1e-12) {
      continue;
    }
    const std::string l_lbl =
        angularMomentumLabel(pdos.orbital_angular_momentum[static_cast<size_t>(orb)]);
    auto &orb_vec = out.orbital_pdos[l_lbl];
    if (orb_vec.empty()) {
      orb_vec.assign(n_pts, 0.0);
    }
    accumulatePeak(orb_vec, out.energies_ev, center, pw, settings.sigma_ev, settings.kernel);

    if (cell != nullptr) {
      const int atom_idx = pdos.orbital_atom_index[static_cast<size_t>(orb)];
      if (atom_idx >= 0 && static_cast<size_t>(atom_idx) < cell->atomCount()) {
        const std::string &sym = cell->atoms()[static_cast<size_t>(atom_idx)].element().symbol;
        auto &elem_vec = out.element_pdos[sym];
        if (elem_vec.empty()) {
          elem_vec.assign(n_pts, 0.0);
        }
        accumulatePeak(elem_vec, out.energies_ev, center, pw, settings.sigma_ev, settings.kernel);

        std::string key = sym;
        key += '_';
        key += l_lbl;
        auto &eo_vec = out.element_orbital_pdos[key];
        if (eo_vec.empty()) {
          eo_vec.assign(n_pts, 0.0);
        }
        accumulatePeak(eo_vec, out.energies_ev, center, pw, settings.sigma_ev, settings.kernel);
      }
    }
  }
}

void computeIntegratedDos(DosResult &out) {
  const size_t n = out.energies_ev.size();
  out.integrated_dos.assign(n, 0.0);
  for (size_t i = 1; i < n; ++i) {
    const double de = out.energies_ev[i] - out.energies_ev[i - 1];
    out.integrated_dos[i] =
        out.integrated_dos[i - 1] + 0.5 * (out.total_dos[i - 1] + out.total_dos[i]) * de;
  }
}

void accumulateSpinBands(const results::ElectronicBands &bands, const DosSettings &settings,
                         const results::PdosWeights *pdos, const core::Cell *cell, bool use_pdos,
                         double shift, double spin_factor, int spin, DosResult &out) {
  for (int k = 0; k < bands.num_kpoints; ++k) {
    const double kw = (static_cast<size_t>(k) < bands.kpoint_weights.size())
                          ? bands.kpoint_weights[static_cast<size_t>(k)]
                          : (1.0 / static_cast<double>(bands.num_kpoints));
    const double w_state = kw * spin_factor;
    for (int b = 0; b < bands.num_bands; ++b) {
      const double center = bands.eigenvalue(spin, k, b) - shift;
      accumulatePeak(out.total_dos, out.energies_ev, center, w_state, settings.sigma_ev,
                     settings.kernel);
      if (bands.num_spins == 2) {
        auto &spin_vec = (spin == 0) ? out.spin_up_dos : out.spin_down_dos;
        accumulatePeak(spin_vec, out.energies_ev, center, w_state, settings.sigma_ev,
                       settings.kernel);
      }
      if (use_pdos) {
        accumulatePdosForState(*pdos, cell, spin, k, b, center, w_state, settings, out);
      }
    }
  }
}

} // namespace

std::expected<DosResult, std::string>
DosAnalyzer::calculate(const results::ElectronicBands &bands, const DosSettings &settings,
                       const results::PdosWeights *pdos, const core::Cell *cell) {
  if (bands.num_kpoints <= 0 || bands.num_bands <= 0 || bands.num_spins <= 0) {
    return std::unexpected("DosAnalyzer: ElectronicBands has zero dimensions.");
  }
  if (settings.energy_step_ev <= 0.0 || settings.sigma_ev <= 0.0 ||
      settings.energy_max_ev <= settings.energy_min_ev) {
    return std::unexpected("DosAnalyzer: invalid energy window, step, or broadening sigma.");
  }

  const auto n_pts = static_cast<size_t>(
                         std::floor((settings.energy_max_ev - settings.energy_min_ev) /
                                    settings.energy_step_ev)) +
                     1U;

  DosResult out;
  out.fermi_energy_ev = bands.fermi_energy_ev;
  out.energies_ev.resize(n_pts);
  for (size_t i = 0; i < n_pts; ++i) {
    out.energies_ev[i] = settings.energy_min_ev + static_cast<double>(i) * settings.energy_step_ev;
  }
  out.total_dos.assign(n_pts, 0.0);
  if (bands.num_spins == 2) {
    out.spin_up_dos.assign(n_pts, 0.0);
    out.spin_down_dos.assign(n_pts, 0.0);
  }

  const double shift = settings.align_fermi ? bands.fermi_energy_ev : 0.0;
  const double spin_factor = (bands.num_spins == 1 && !bands.is_spin_orbit) ? 2.0 : 1.0;
  const bool use_pdos = (pdos != nullptr && pdos->num_kpoints == bands.num_kpoints &&
                         pdos->num_bands == bands.num_bands && pdos->num_spins == bands.num_spins);

  for (int s = 0; s < bands.num_spins; ++s) {
    accumulateSpinBands(bands, settings, pdos, cell, use_pdos, shift, spin_factor, s, out);
  }

  computeIntegratedDos(out);
  return out;
}

std::optional<double> DosAnalyzer::bandCenter(const std::vector<double> &energies_ev,
                                              const std::vector<double> &dos_values, double e_min,
                                              double e_max) {
  if (energies_ev.size() < 2 || energies_ev.size() != dos_values.size()) {
    return std::nullopt;
  }

  double num = 0.0;
  double den = 0.0;
  for (size_t i = 1; i < energies_ev.size(); ++i) {
    const double e0 = energies_ev[i - 1];
    const double e1 = energies_ev[i];
    if (e1 < e_min || e0 > e_max) {
      continue;
    }
    const double de = e1 - e0;
    const double rho0 = dos_values[i - 1];
    const double rho1 = dos_values[i];
    num += 0.5 * (e0 * rho0 + e1 * rho1) * de;
    den += 0.5 * (rho0 + rho1) * de;
  }

  if (std::abs(den) < 1e-12) {
    return std::nullopt;
  }
  return num / den;
}

} // namespace correlation::calculators::electronic
