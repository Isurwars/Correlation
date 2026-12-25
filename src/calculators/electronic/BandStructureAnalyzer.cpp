/**
 * @file BandStructureAnalyzer.cpp
 * @brief Implementation of electronic band dispersion, fat-band weights, and effective masses.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/BandStructureAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

namespace {

// hbar^2 / m_e in eV * Angstrom^2 (CODATA 2018)
constexpr double HBAR_SQ_OVER_ME_EV_A2 = 7.619964231073853;

[[nodiscard]] double recipSegmentNorm(const std::array<double, 3> &kpt_start,
                                      const std::array<double, 3> &kpt_end,
                                      const math::Matrix3<real_t> &recip) noexcept {
  const double df0 = kpt_end[0] - kpt_start[0];
  const double df1 = kpt_end[1] - kpt_start[1];
  const double df2 = kpt_end[2] - kpt_start[2];
  const double dkx = df0 * static_cast<double>(recip[0][0]) +
                     df1 * static_cast<double>(recip[1][0]) +
                     df2 * static_cast<double>(recip[2][0]);
  const double dky = df0 * static_cast<double>(recip[0][1]) +
                     df1 * static_cast<double>(recip[1][1]) +
                     df2 * static_cast<double>(recip[2][1]);
  const double dkz = df0 * static_cast<double>(recip[0][2]) +
                     df1 * static_cast<double>(recip[1][2]) +
                     df2 * static_cast<double>(recip[2][2]);
  return std::sqrt(dkx * dkx + dky * dky + dkz * dkz);
}

[[nodiscard]] std::string orbitalLabel(int l_num) {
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

[[nodiscard]] std::string matchSpecialPoint(const std::array<double, 3> &kpt,
                                            const core::kspace::KPath &kpath) {
  constexpr double KPOINT_TOL = 1e-3;
  for (const auto &[label, ref] : kpath.special_points) {
    if (std::abs(kpt[0] - ref[0]) < KPOINT_TOL && std::abs(kpt[1] - ref[1]) < KPOINT_TOL &&
        std::abs(kpt[2] - ref[2]) < KPOINT_TOL) {
      return label;
    }
  }
  return {};
}

void computeKDistancesAndTicks(const results::ElectronicBands &bands, const core::Cell &cell,
                               const core::kspace::KPath *kpath, BandStructureData &out) {
  const auto recip = core::kspace::KPathGenerator::reciprocalLattice(cell);
  const auto n_k = static_cast<size_t>(bands.num_kpoints);
  out.k_distances.assign(n_k, 0.0);

  for (size_t k = 1; k < n_k; ++k) {
    const double step = recipSegmentNorm(bands.kpoints[k - 1], bands.kpoints[k], recip);
    out.k_distances[k] = out.k_distances[k - 1] + step;
  }

  if (kpath != nullptr) {
    for (size_t k = 0; k < n_k; ++k) {
      const std::string lbl = matchSpecialPoint(bands.kpoints[k], *kpath);
      if (!lbl.empty()) {
        out.tick_positions.emplace_back(k, lbl);
      }
    }
  }
}

void populateFatBands(const results::PdosWeights &pdos, BandStructureData &out) {
  const size_t total_states = static_cast<size_t>(out.num_spins) *
                              static_cast<size_t>(out.num_kpoints) *
                              static_cast<size_t>(out.num_bands);

  for (int spin = 0; spin < out.num_spins; ++spin) {
    for (int kpt = 0; kpt < out.num_kpoints; ++kpt) {
      for (int band = 0; band < out.num_bands; ++band) {
        const size_t state_idx =
            (static_cast<size_t>(spin) * static_cast<size_t>(out.num_kpoints) +
             static_cast<size_t>(kpt)) *
                static_cast<size_t>(out.num_bands) +
            static_cast<size_t>(band);
        for (int orb = 0; orb < pdos.num_orbitals; ++orb) {
          const std::string lbl =
              orbitalLabel(pdos.orbital_angular_momentum[static_cast<size_t>(orb)]);
          auto &vec = out.fat_band_weights[lbl];
          if (vec.empty()) {
            vec.assign(total_states, 0.0);
          }
          vec[state_idx] += pdos.weight(spin, kpt, band, orb);
        }
      }
    }
  }
}

} // namespace

double BandStructureData::energy(int spin, int kpt, int band) const {
  if (spin < 0 || spin >= num_spins || kpt < 0 || kpt >= num_kpoints || band < 0 ||
      band >= num_bands) {
    throw std::out_of_range("BandStructureData::energy: index out of range.");
  }
  const size_t idx =
      (static_cast<size_t>(spin) * static_cast<size_t>(num_kpoints) + static_cast<size_t>(kpt)) *
          static_cast<size_t>(num_bands) +
      static_cast<size_t>(band);
  return energies_ev.at(idx);
}

std::expected<BandStructureData, std::string>
BandStructureAnalyzer::analyze(const results::ElectronicBands &bands, const core::Cell &cell,
                               bool align_fermi, const core::kspace::KPath *kpath,
                               const results::PdosWeights *pdos) {
  auto gap_res = BandGapCalculator::calculate(bands);
  if (!gap_res) {
    return std::unexpected(gap_res.error());
  }

  BandStructureData out;
  out.num_spins = bands.num_spins;
  out.num_kpoints = bands.num_kpoints;
  out.num_bands = bands.num_bands;
  out.fermi_energy_ev = bands.fermi_energy_ev;
  out.gap = *gap_res;

  const double shift = align_fermi ? bands.fermi_energy_ev : 0.0;
  out.energies_ev.resize(bands.eigenvalues_ev.size());
  for (size_t i = 0; i < bands.eigenvalues_ev.size(); ++i) {
    out.energies_ev[i] = bands.eigenvalues_ev[i] - shift;
  }

  computeKDistancesAndTicks(bands, cell, kpath, out);

  if (pdos != nullptr && pdos->num_spins == bands.num_spins &&
      pdos->num_kpoints == bands.num_kpoints && pdos->num_bands == bands.num_bands) {
    populateFatBands(*pdos, out);
  }

  return out;
}

std::expected<EffectiveMassResult, std::string>
BandStructureAnalyzer::effectiveMass(const BandStructureData &band_structure, int spin,
                                     int band_index, int kpoint_index) {
  if (band_structure.num_kpoints < 3) {
    return std::unexpected("BandStructureAnalyzer::effectiveMass: need at least 3 k-points.");
  }
  if (spin < 0 || spin >= band_structure.num_spins || band_index < 0 ||
      band_index >= band_structure.num_bands || kpoint_index < 0 ||
      kpoint_index >= band_structure.num_kpoints) {
    return std::unexpected("BandStructureAnalyzer::effectiveMass: index out of range.");
  }

  // Pick 3 consecutive k-points bracketing kpoint_index (handles endpoints cleanly).
  const int idx_mid = std::clamp(kpoint_index, 1, band_structure.num_kpoints - 2);
  const int idx_lo = idx_mid - 1;
  const int idx_hi = idx_mid + 1;

  const double dist_lo = band_structure.k_distances[static_cast<size_t>(idx_lo)];
  const double dist_mid = band_structure.k_distances[static_cast<size_t>(idx_mid)];
  const double dist_hi = band_structure.k_distances[static_cast<size_t>(idx_hi)];
  const double step_lo = dist_mid - dist_lo;
  const double step_hi = dist_hi - dist_mid;
  if (step_lo < 1e-10 || step_hi < 1e-10) {
    return std::unexpected("BandStructureAnalyzer::effectiveMass: degenerate k-point spacing.");
  }

  const double energy_lo = band_structure.energy(spin, idx_lo, band_index);
  const double energy_mid = band_structure.energy(spin, idx_mid, band_index);
  const double energy_hi = band_structure.energy(spin, idx_hi, band_index);

  // Exact second derivative of the quadratic interpolant through (dist_lo, dist_mid, dist_hi):
  const double d2e_dk2 =
      2.0 * ((energy_hi - energy_mid) / step_hi - (energy_mid - energy_lo) / step_lo) /
      (step_lo + step_hi);
  if (std::abs(d2e_dk2) < 1e-12) {
    return std::unexpected("BandStructureAnalyzer::effectiveMass: flat band (zero curvature).");
  }

  return EffectiveMassResult{
      .effective_mass_me = HBAR_SQ_OVER_ME_EV_A2 / d2e_dk2,
      .curvature_ev_a2 = d2e_dk2,
      .spin = spin,
      .band_index = band_index,
      .kpoint_index = kpoint_index,
  };
}

} // namespace correlation::calculators::electronic
