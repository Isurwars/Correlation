/**
 * @file VolumetricAlgebra.cpp
 * @brief Implementation of volumetric grid algebra (EDD), ESP color mapping, and HOMO/LUMO analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/VolumetricAlgebra.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <span>
#include <string>
#include <vector>

namespace correlation::calculators::volumetric {

namespace {

struct DensityDifferenceStats {
  std::vector<double> delta;
  double net_integral{0.0};
  double accumulation_e{0.0};
  double depletion_e{0.0};
};

[[nodiscard]] DensityDifferenceStats
computeDensityDifferenceStats(std::span<const double> rho_ab, std::span<const double> rho_a,
                              std::span<const double> rho_b, double voxel_volume) {
  constexpr std::size_t SLOT_NET = 0U;
  constexpr std::size_t SLOT_ACCR = 1U;
  constexpr std::size_t SLOT_DEPL = 2U;
  const std::size_t voxel_count = std::min({rho_ab.size(), rho_a.size(), rho_b.size()});

  DensityDifferenceStats stats;
  stats.delta.reserve(voxel_count);

  std::array<double, 3> sums{0.0, 0.0, 0.0};
  std::array<double, 3> comps{0.0, 0.0, 0.0};

  const auto kahan_add = [&](std::size_t slot, double value) {
    const double addend = value - comps.at(slot);
    const double next_sum = sums.at(slot) + addend;
    comps.at(slot) = (next_sum - sums.at(slot)) - addend;
    sums.at(slot) = next_sum;
  };

  for (std::size_t voxel_idx = 0U; voxel_idx < voxel_count; ++voxel_idx) {
    const double diff_val = rho_ab[voxel_idx] - rho_a[voxel_idx] - rho_b[voxel_idx];
    stats.delta.push_back(diff_val);
    kahan_add(SLOT_NET, diff_val);
    if (diff_val > 0.0) {
      kahan_add(SLOT_ACCR, diff_val);
    } else if (diff_val < 0.0) {
      kahan_add(SLOT_DEPL, diff_val);
    }
  }

  stats.net_integral = sums.at(SLOT_NET) * voxel_volume;
  stats.accumulation_e = sums.at(SLOT_ACCR) * voxel_volume;
  stats.depletion_e = sums.at(SLOT_DEPL) * voxel_volume;
  return stats;
}

} // namespace

std::expected<ChargeDensityDifferenceResult, std::string>
VolumetricAlgebra::chargeDensityDifference(const core::VolumetricGrid &rho_ab,
                                           const core::VolumetricGrid &rho_a,
                                           const core::VolumetricGrid &rho_b) {
  if (rho_ab.empty() || rho_a.empty() || rho_b.empty()) {
    return std::unexpected("VolumetricAlgebra::chargeDensityDifference: input grids must be non-empty.");
  }
  if (rho_ab.dims() != rho_a.dims() || rho_ab.dims() != rho_b.dims()) {
    return std::unexpected(
        "VolumetricAlgebra::chargeDensityDifference: grid dimensions must match across AB, A, B.");
  }

  auto stats = computeDensityDifferenceStats(rho_ab.span(), rho_a.span(), rho_b.span(),
                                             rho_ab.voxelVolume());
  core::VolumetricGrid delta_grid(rho_ab.cell(), rho_ab.dims(), std::move(stats.delta),
                                  "charge_density_difference", rho_ab.units());
  auto planar_c = delta_grid.planarAverage(2);

  return ChargeDensityDifferenceResult{
      .delta_grid = std::move(delta_grid),
      .net_integral_e = stats.net_integral,
      .accumulation_e = stats.accumulation_e,
      .depletion_e = stats.depletion_e,
      .planar_average_c = std::move(planar_c),
  };
}

std::expected<core::VolumetricGrid, std::string>
VolumetricAlgebra::linearCombination(const core::VolumetricGrid &grid_a, double weight_a,
                                     const core::VolumetricGrid &grid_b, double weight_b,
                                     std::string name) {
  if (grid_a.empty() || grid_b.empty()) {
    return std::unexpected("VolumetricAlgebra::linearCombination: input grids must be non-empty.");
  }
  if (grid_a.dims() != grid_b.dims()) {
    return std::unexpected("VolumetricAlgebra::linearCombination: grid dimensions must match.");
  }
  if (!std::isfinite(weight_a) || !std::isfinite(weight_b)) {
    return std::unexpected("VolumetricAlgebra::linearCombination: weights must be finite.");
  }

  const auto span_a = grid_a.span();
  const auto span_b = grid_b.span();
  std::vector<double> combined(span_a.size());
  for (std::size_t idx = 0U; idx < span_a.size(); ++idx) {
    combined[idx] = (weight_a * span_a[idx]) + (weight_b * span_b[idx]);
  }
  return core::VolumetricGrid(grid_a.cell(), grid_a.dims(), std::move(combined), std::move(name),
                              grid_a.units());
}

std::array<float, 3> VolumetricAlgebra::mapScalarToDivergingRgb(double value, double min_val,
                                                                double max_val) noexcept {
  constexpr std::array<float, 3> BLUE{0.15F, 0.30F, 0.85F};
  constexpr std::array<float, 3> WHITE{0.96F, 0.96F, 0.96F};
  constexpr std::array<float, 3> RED{0.85F, 0.18F, 0.18F};

  if (!std::isfinite(value) || !std::isfinite(min_val) || !std::isfinite(max_val) ||
      max_val <= min_val) {
    return WHITE;
  }
  const double norm = std::clamp((value - min_val) / (max_val - min_val), 0.0, 1.0);
  const bool is_cold = (norm <= 0.5);
  const auto &endpoint_lo = is_cold ? BLUE : WHITE;
  const auto &endpoint_hi = is_cold ? WHITE : RED;
  const double blend = is_cold ? (norm * 2.0) : ((norm * 2.0) - 1.0);

  std::array<float, 3> result{};
  for (std::size_t idx = 0U; idx < result.size(); ++idx) {
    const double span =
        static_cast<double>(endpoint_hi.at(idx)) - static_cast<double>(endpoint_lo.at(idx));
    result.at(idx) = static_cast<float>(static_cast<double>(endpoint_lo.at(idx)) + (span * blend));
  }
  return result;
}

std::vector<std::array<float, 3>>
VolumetricAlgebra::sampleMappedColors(const IsosurfaceMesh &iso,
                                      const core::VolumetricGrid &scalar_field, double min_val,
                                      double max_val) {
  std::vector<std::array<float, 3>> colors;
  colors.reserve(iso.vertices.size());
  for (const auto &vtx : iso.vertices) {
    const math::Vector3<real_t> pos{static_cast<real_t>(vtx[0]), static_cast<real_t>(vtx[1]),
                                    static_cast<real_t>(vtx[2])};
    const double sampled = scalar_field.sampleCartesian(pos);
    colors.push_back(mapScalarToDivergingRgb(sampled, min_val, max_val));
  }
  return colors;
}

std::expected<FrontierOrbitalSummary, std::string>
VolumetricAlgebra::extractFrontierOrbitals(const results::ElectronicBands &bands) {
  if (bands.num_kpoints <= 0 || bands.num_bands <= 0 || bands.eigenvalues_ev.empty()) {
    return std::unexpected("VolumetricAlgebra::extractFrontierOrbitals: empty band structure.");
  }

  FrontierOrbitalSummary summary{};
  double max_occ = -std::numeric_limits<double>::infinity();
  double min_unocc = std::numeric_limits<double>::infinity();

  for (int spin = 0; spin < bands.num_spins; ++spin) {
    for (int kpt = 0; kpt < bands.num_kpoints; ++kpt) {
      for (int bnd = 0; bnd < bands.num_bands; ++bnd) {
        const double eig = bands.eigenvalue(spin, kpt, bnd);
        const bool is_occ = !bands.occupations.empty() ? (bands.occupation(spin, kpt, bnd) > 0.5)
                                                       : (eig <= bands.fermi_energy_ev);
        if (is_occ && eig > max_occ) {
          max_occ = eig;
          summary.homo_band_index = bnd;
        } else if (!is_occ && eig < min_unocc) {
          min_unocc = eig;
          summary.lumo_band_index = bnd;
        }
      }
    }
  }

  if (!std::isfinite(max_occ) || !std::isfinite(min_unocc)) {
    return std::unexpected(
        "VolumetricAlgebra::extractFrontierOrbitals: could not bracket Fermi level.");
  }
  summary.homo_ev = max_occ;
  summary.lumo_ev = min_unocc;
  summary.gap_ev = std::max(0.0, min_unocc - max_occ);
  summary.is_metallic = (summary.gap_ev < 1e-3);
  return summary;
}

} // namespace correlation::calculators::volumetric
