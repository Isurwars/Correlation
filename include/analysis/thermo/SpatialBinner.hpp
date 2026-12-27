/**
 * @file SpatialBinner.hpp
 * @brief 1D spatial binning for number density, mass density, and per-atom property profiles
 *        along a crystallographic axis (replaces OVITO Spatial Binning).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief 1D binned density and property profile along a crystallographic axis.
 */
struct SpatialBinProfile {
  size_t axis{2};                        ///< Crystallographic axis (0=a, 1=b, 2=c).
  size_t num_bins{0};                    ///< Number of uniform fractional bins.
  double axis_length_a{0.0};             ///< Total axis length in Angstroms.
  double bin_volume_a3{0.0};             ///< Volume of each slab bin in cubic Angstroms.
  std::vector<double> bin_centers_a;     ///< Bin center positions along axis (Angstroms).
  std::vector<size_t> counts;            ///< Atom count in each bin.
  std::vector<double> number_density_a3; ///< Number density per bin (atoms / A^3).
  std::vector<double> mass_density_g_cm3; ///< Mass density per bin (g / cm^3).
  std::vector<double> property_mean;     ///< Mean of optional per-atom property in each bin.
};

/**
 * @brief Stateless 1D spatial binner over a periodic Cell.
 */
class SpatialBinner {
public:
  /**
   * @brief Bins atoms along a crystallographic axis into uniform fractional slabs.
   * @param[in] cell Simulation cell containing atoms.
   * @param[in] axis Axis index (0=a, 1=b, 2=c).
   * @param[in] num_bins Number of bins (>= 1).
   * @param[in] per_atom_property Optional per-atom scalar array (empty or size == cell.atomCount()).
   * @return SpatialBinProfile or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<SpatialBinProfile, std::string>
  bin1D(const core::Cell &cell, size_t axis, size_t num_bins,
        std::span<const double> per_atom_property = {});
};

} // namespace correlation::analysis::thermo
