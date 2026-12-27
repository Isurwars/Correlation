/**
 * @file SpatialBinner.cpp
 * @brief Implementation of 1D spatial binning along a crystallographic axis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/SpatialBinner.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <cmath>

namespace correlation::analysis::thermo {

namespace {

constexpr double AVOGADRO_NUMBER = 6.02214076e23;
constexpr double ANG3_TO_CM3 = 1e-24;
constexpr double AMU_PER_ANG3_TO_G_PER_CM3 = 1.0 / (AVOGADRO_NUMBER * ANG3_TO_CM3);

} // namespace

std::expected<SpatialBinProfile, std::string>
SpatialBinner::bin1D(const core::Cell &cell, size_t axis, size_t num_bins,
                     std::span<const double> per_atom_property) {
  if (cell.isEmpty()) {
    return std::unexpected("SpatialBinner: cell is empty.");
  }
  if (axis > 2U) {
    return std::unexpected("SpatialBinner: axis must be 0, 1, or 2.");
  }
  if (num_bins == 0U) {
    return std::unexpected("SpatialBinner: num_bins must be >= 1.");
  }
  if (!per_atom_property.empty() && per_atom_property.size() != cell.atomCount()) {
    return std::unexpected(
        "SpatialBinner: per_atom_property size must match cell.atomCount() or be empty.");
  }

  const auto &lat = cell.latticeVectors();
  const auto axis_len = static_cast<double>(math::norm(lat[axis]));
  const double total_vol = cell.volume();
  if (axis_len <= 0.0 || total_vol <= 0.0) {
    return std::unexpected("SpatialBinner: degenerate cell geometry.");
  }

  SpatialBinProfile profile;
  profile.axis = axis;
  profile.num_bins = num_bins;
  profile.axis_length_a = axis_len;
  profile.bin_volume_a3 = total_vol / static_cast<double>(num_bins);
  profile.bin_centers_a.resize(num_bins, 0.0);
  profile.counts.assign(num_bins, 0U);
  profile.number_density_a3.assign(num_bins, 0.0);
  profile.mass_density_g_cm3.assign(num_bins, 0.0);
  if (!per_atom_property.empty()) {
    profile.property_mean.assign(num_bins, 0.0);
  }

  const double bin_width = axis_len / static_cast<double>(num_bins);
  for (size_t bin = 0U; bin < num_bins; ++bin) {
    profile.bin_centers_a[bin] = (static_cast<double>(bin) + 0.5) * bin_width;
  }

  std::vector<double> bin_mass_amu(num_bins, 0.0);
  const auto &inv_lat = cell.inverseLatticeVectors();
  const auto &atoms = cell.atoms();
  for (size_t idx = 0U; idx < atoms.size(); ++idx) {
    const auto frac = inv_lat * atoms[idx].position();
    const std::array<double, 3> frac_coords{static_cast<double>(frac.x()),
                                            static_cast<double>(frac.y()),
                                            static_cast<double>(frac.z())};
    const double raw_coord = frac_coords.at(axis);
    const double wrapped = raw_coord - std::floor(raw_coord);
    const size_t bin_idx = std::min(
        static_cast<size_t>(std::floor(wrapped * static_cast<double>(num_bins))), num_bins - 1U);

    profile.counts[bin_idx] += 1U;
    bin_mass_amu[bin_idx] += physics::getAtomicMass(atoms[idx].element().symbol);
    if (!per_atom_property.empty()) {
      profile.property_mean[bin_idx] += per_atom_property[idx];
    }
  }

  const double inv_bin_vol = 1.0 / profile.bin_volume_a3;
  for (size_t bin = 0U; bin < num_bins; ++bin) {
    profile.number_density_a3[bin] = static_cast<double>(profile.counts[bin]) * inv_bin_vol;
    profile.mass_density_g_cm3[bin] =
        bin_mass_amu[bin] * inv_bin_vol * AMU_PER_ANG3_TO_G_PER_CM3;
    if (!per_atom_property.empty() && profile.counts[bin] > 0U) {
      profile.property_mean[bin] /= static_cast<double>(profile.counts[bin]);
    }
  }

  return profile;
}

} // namespace correlation::analysis::thermo
