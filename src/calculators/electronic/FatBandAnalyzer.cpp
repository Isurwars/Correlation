/**
 * @file FatBandAnalyzer.cpp
 * @brief Implementation of FatBandAnalyzer (orbital-projected bands and PROCAR PDOS).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/FatBandAnalyzer.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <stdexcept>

namespace correlation::calculators::electronic {

namespace {

[[nodiscard]] std::string_view shellOf(std::string_view label) noexcept {
  if (label == "s") {
    return "s";
  }
  if (label.starts_with('p')) {
    return "p";
  }
  if (label.starts_with('d') || label == "x2-y2" || label == "dx2") {
    return "d";
  }
  if (label.starts_with('f')) {
    return "f";
  }
  return label;
}

[[nodiscard]] bool orbitalMatchesGroup(std::string_view orb_label,
                                       const std::vector<std::string> &group_orbs) {
  if (group_orbs.empty()) {
    return true;
  }
  const std::string_view shell = shellOf(orb_label);
  return std::ranges::any_of(
      group_orbs, [&](const std::string &req) { return req == orb_label || req == shell; });
}

struct ResolvedGroup {
  std::vector<int> ion_slots;
  std::vector<int> orb_slots;
};

[[nodiscard]] ResolvedGroup resolveGroup(const results::ProjectionStore &proj,
                                         const FatBandGroup &grp) {
  ResolvedGroup resolved{};
  for (int slot = 0; slot < proj.num_ions; ++slot) {
    const int orig_ion =
        static_cast<size_t>(slot) < proj.kept_ions.size() ? proj.kept_ions[slot] : slot;
    if (grp.ions.empty() || std::ranges::find(grp.ions, orig_ion) != grp.ions.end()) {
      resolved.ion_slots.push_back(slot);
    }
  }
  for (int slot = 0; slot < proj.num_orbitals; ++slot) {
    const auto u_slot = static_cast<size_t>(slot);
    if (u_slot < proj.orbital_labels.size() &&
        orbitalMatchesGroup(proj.orbital_labels[u_slot], grp.orbitals)) {
      resolved.orb_slots.push_back(slot);
    }
  }
  return resolved;
}

[[nodiscard]] std::vector<double> computeKDistances(const results::ElectronicBands &bands) {
  std::vector<double> dist(static_cast<size_t>(bands.num_kpoints), 0.0);
  for (size_t kpt = 1U; kpt < dist.size() && kpt < bands.kpoints.size(); ++kpt) {
    const double dkx = bands.kpoints[kpt][0] - bands.kpoints[kpt - 1U][0];
    const double dky = bands.kpoints[kpt][1] - bands.kpoints[kpt - 1U][1];
    const double dkz = bands.kpoints[kpt][2] - bands.kpoints[kpt - 1U][2];
    dist[kpt] = dist[kpt - 1U] + std::sqrt(dkx * dkx + dky * dky + dkz * dkz);
  }
  return dist;
}

[[nodiscard]] double sumGroupWeight(const results::ProjectionStore &proj,
                                    const ResolvedGroup &resolved, int spin, int kpt, int band) {
  double sum = 0.0;
  for (const int islot : resolved.ion_slots) {
    for (const int oslot : resolved.orb_slots) {
      sum += static_cast<double>(proj.at(spin, kpt, band, islot, oslot));
    }
  }
  return sum;
}

void accumulateStateGaussian(double e_state, double w_proj, double inv_2s2,
                             const std::vector<double> &energies, std::vector<double> &curve) {
  if (w_proj <= 0.0) {
    return;
  }
  for (size_t idx = 0U; idx < energies.size(); ++idx) {
    const double diff = energies[idx] - e_state;
    curve[idx] += w_proj * std::exp(-diff * diff * inv_2s2);
  }
}

void accumulateGroupChannelDos(const results::ElectronicBands &bands, const FatBandResult &fat,
                               size_t group, int spin, double norm_kw, double scale, double inv_2s2,
                               const std::vector<double> &energies, std::vector<double> &curve) {
  for (int kpt = 0; kpt < bands.num_kpoints; ++kpt) {
    const double kweight =
        (static_cast<size_t>(kpt) < bands.kpoint_weights.size() ? bands.kpoint_weights[kpt] : 1.0) /
        norm_kw;
    for (int band = 0; band < bands.num_bands; ++band) {
      const double e_state = bands.eigenvalue(spin, kpt, band) - bands.fermi_energy_ev;
      const double w_proj = fat.weight(group, spin, kpt, band) * kweight * scale;
      accumulateStateGaussian(e_state, w_proj, inv_2s2, energies, curve);
    }
  }
}

} // namespace

double FatBandResult::weight(size_t group, int spin, int kpt, int band) const {
  if (group >= group_names.size() || spin < 0 || spin >= num_spins || kpt < 0 ||
      kpt >= num_kpoints || band < 0 || band >= num_bands) {
    throw std::out_of_range("FatBandResult::weight: index out of range.");
  }
  const size_t idx = (((group * static_cast<size_t>(num_spins) + static_cast<size_t>(spin)) *
                           static_cast<size_t>(num_kpoints) +
                       static_cast<size_t>(kpt)) *
                      static_cast<size_t>(num_bands)) +
                     static_cast<size_t>(band);
  return weights.at(idx);
}

std::expected<FatBandResult, std::string>
FatBandAnalyzer::computeFatBands(const results::ElectronicBands &bands,
                                 const results::ProjectionStore &projections,
                                 std::span<const FatBandGroup> groups) {
  if (groups.empty()) {
    return std::unexpected("FatBandAnalyzer: at least one FatBandGroup is required.");
  }
  if (bands.num_spins <= 0 || bands.num_kpoints <= 0 || bands.num_bands <= 0 ||
      projections.num_ions < 0 || projections.num_orbitals < 0) {
    return std::unexpected("FatBandAnalyzer: ElectronicBands or ProjectionStore has non-positive "
                           "or negative dimensions.");
  }
  if (projections.orbital_labels.size() < static_cast<size_t>(projections.num_orbitals)) {
    return std::unexpected("FatBandAnalyzer: ProjectionStore orbital_labels shorter than "
                           "num_orbitals.");
  }
  if (bands.num_spins != projections.num_spins || bands.num_kpoints != projections.num_kpoints ||
      bands.num_bands != projections.num_bands) {
    return std::unexpected(
        "FatBandAnalyzer: ElectronicBands and ProjectionStore dimensions differ.");
  }

  FatBandResult out{};
  out.num_spins = bands.num_spins;
  out.num_kpoints = bands.num_kpoints;
  out.num_bands = bands.num_bands;
  out.fermi_energy_ev = bands.fermi_energy_ev;
  out.k_distances = computeKDistances(bands);
  out.energies_ev.resize(bands.eigenvalues_ev.size());
  for (size_t idx = 0U; idx < bands.eigenvalues_ev.size(); ++idx) {
    out.energies_ev[idx] = bands.eigenvalues_ev[idx] - bands.fermi_energy_ev;
  }

  const size_t state_count = static_cast<size_t>(bands.num_spins) *
                             static_cast<size_t>(bands.num_kpoints) *
                             static_cast<size_t>(bands.num_bands);
  out.weights.assign(groups.size() * state_count, 0.0);

  for (size_t grp = 0U; grp < groups.size(); ++grp) {
    out.group_names.push_back(groups[grp].name);
    const ResolvedGroup resolved = resolveGroup(projections, groups[grp]);
    for (int spin = 0; spin < bands.num_spins; ++spin) {
      for (int kpt = 0; kpt < bands.num_kpoints; ++kpt) {
        for (int band = 0; band < bands.num_bands; ++band) {
          const size_t idx =
              (((grp * static_cast<size_t>(bands.num_spins) + static_cast<size_t>(spin)) *
                    static_cast<size_t>(bands.num_kpoints) +
                static_cast<size_t>(kpt)) *
               static_cast<size_t>(bands.num_bands)) +
              static_cast<size_t>(band);
          out.weights[idx] = sumGroupWeight(projections, resolved, spin, kpt, band);
        }
      }
    }
  }
  return out;
}

std::expected<ProjectedDosResult, std::string>
FatBandAnalyzer::computeProjectedDos(const results::ElectronicBands &bands,
                                     const results::ProjectionStore &projections,
                                     std::span<const FatBandGroup> groups, double sigma_ev,
                                     double emin_ev, double emax_ev, size_t num_points) {
  if (sigma_ev <= 0.0 || emax_ev <= emin_ev || num_points < 2U) {
    return std::unexpected("FatBandAnalyzer::computeProjectedDos: invalid energy grid or sigma.");
  }
  auto fat_res = computeFatBands(bands, projections, groups);
  if (!fat_res) {
    return std::unexpected(fat_res.error());
  }

  ProjectedDosResult out{};
  out.group_names = fat_res->group_names;
  out.energies_ev.resize(num_points);
  const double delta_e = (emax_ev - emin_ev) / static_cast<double>(num_points - 1U);
  for (size_t idx = 0U; idx < num_points; ++idx) {
    out.energies_ev[idx] = emin_ev + static_cast<double>(idx) * delta_e;
  }

  double kw_sum = 0.0;
  for (const double weight : bands.kpoint_weights) {
    kw_sum += weight;
  }
  const double norm_kw = kw_sum > 0.0 ? kw_sum : static_cast<double>(bands.num_kpoints);
  const double spin_deg = (bands.num_spins == 1 && !bands.is_spin_orbit) ? 2.0 : 1.0;
  const double gauss_pref = 1.0 / (sigma_ev * std::sqrt(2.0 * std::numbers::pi));
  const double inv_2s2 = 0.5 / (sigma_ev * sigma_ev);

  out.dos.assign(groups.size(),
                 std::vector<std::vector<double>>(static_cast<size_t>(bands.num_spins),
                                                  std::vector<double>(num_points, 0.0)));

  const double scale = spin_deg * gauss_pref;
  for (size_t grp = 0U; grp < groups.size(); ++grp) {
    for (int spin = 0; spin < bands.num_spins; ++spin) {
      accumulateGroupChannelDos(bands, *fat_res, grp, spin, norm_kw, scale, inv_2s2,
                                out.energies_ev, out.dos[grp][static_cast<size_t>(spin)]);
    }
  }
  return out;
}

} // namespace correlation::calculators::electronic
