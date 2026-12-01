/**
 * @file SDFCalculator.cpp
 * @brief Implementation of the Spatial Distribution Function calculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/SDFCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "math/Precision.hpp"

#include <cmath>
#include <limits>
#include <vector>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED = CalculatorFactory::registerTypeSafe<SDFCalculator>("SDFCalculator");
} // namespace

void SDFCalculator::calculateFrame(correlation::analysis::DistributionFunctions &dists,
                                   const correlation::analysis::AnalysisSettings &settings) const {

  const auto &cell = dists.cell();
  // SDF is a 3D grid and requires a coarser resolution than 1D radial distributions.
  // We enforce a minimum grid spacing of 0.5 Å to prevent memory explosion.
  const real_t d_x =
      static_cast<real_t>(std::max(settings.r_bin_width > 0.0 ? settings.r_bin_width : 0.5, 0.5));

  // For a general implementation, we build a 3D grid based on the cell
  // dimensions
  real_t const l_x = cell.latticeParameters()[0];
  real_t const l_y = cell.latticeParameters()[1];
  real_t const l_z = cell.latticeParameters()[2];

  if (l_x <= 0 || l_y <= 0 || l_z <= 0 ||
      cell.volume() <= std::numeric_limits<real_t>::epsilon()) {
    return;
  }

  constexpr size_t K_MAX_SDF_BINS = 1000000U;
  real_t eff_dx = d_x;
  auto n_x = std::max<size_t>(1U, static_cast<size_t>(std::ceil(l_x / eff_dx)));
  auto n_y = std::max<size_t>(1U, static_cast<size_t>(std::ceil(l_y / eff_dx)));
  auto n_z = std::max<size_t>(1U, static_cast<size_t>(std::ceil(l_z / eff_dx)));
  if (static_cast<double>(n_x) * static_cast<double>(n_y) * static_cast<double>(n_z) >
      static_cast<double>(K_MAX_SDF_BINS)) {
    // Auto-coarsen grid spacing for large simulation boxes instead of silently dropping SDF.
    const double box_prod =
        static_cast<double>(l_x) * static_cast<double>(l_y) * static_cast<double>(l_z);
    eff_dx = static_cast<real_t>(std::cbrt(box_prod / static_cast<double>(K_MAX_SDF_BINS)) * 1.05);
    n_x = std::max<size_t>(1U, static_cast<size_t>(std::ceil(l_x / eff_dx)));
    n_y = std::max<size_t>(1U, static_cast<size_t>(std::ceil(l_y / eff_dx)));
    n_z = std::max<size_t>(1U, static_cast<size_t>(std::ceil(l_z / eff_dx)));
  }
  size_t const total_bins = n_x * n_y * n_z;

  if (total_bins == 0 || total_bins > K_MAX_SDF_BINS) {
    return;
  }

  correlation::analysis::Histogram sdf_hist;
  sdf_hist.x_label = "Flattened 3D Index";
  sdf_hist.title = "Spatial Distribution Function (3D)";
  sdf_hist.y_label = "Density";
  sdf_hist.x_unit = "-";
  sdf_hist.y_unit = "atoms/A^3";
  sdf_hist.description = "Flattened 3D Spatial Distribution Grid (" + std::to_string(n_x) + "x" +
                         std::to_string(n_y) + "x" + std::to_string(n_z) + ")";
  sdf_hist.file_suffix = "_sdf";

  // Dummy bins to satisfy dimensions
  sdf_hist.bins.resize(total_bins, 0.0);
  // Optional: store nx, ny, nz in the first 3 bins just to preserve them across
  // frames Since we accumulate/scale, this is tricky. We'll rely on the
  // description string.

  // Voxel volume = total cell volume / number of voxels (correct for triclinic).
  const real_t inv_dv = static_cast<real_t>(total_bins) / cell.volume();
  const auto &inv_lv = cell.inverseLatticeVectors();

  for (const auto &atom : cell.atoms()) {
    // Convert Cartesian → fractional coordinates (correct for non-orthogonal cells)
    auto frac = inv_lv * atom.position();
    if (!std::isfinite(frac.x()) || !std::isfinite(frac.y()) || !std::isfinite(frac.z())) {
      continue;
    }

    std::string const sym = atom.element().symbol;
    if (!sdf_hist.partials.contains(sym)) {
      sdf_hist.partials[sym].assign(total_bins, 0.0);
    }

    // Wrap to [0, 1) fractional
    real_t const f_x = frac.x() - std::floor(frac.x());
    real_t const f_y = frac.y() - std::floor(frac.y());
    real_t const f_z = frac.z() - std::floor(frac.z());

    size_t const i_x = static_cast<size_t>(f_x * static_cast<real_t>(n_x)) % n_x;
    size_t const i_y = static_cast<size_t>(f_y * static_cast<real_t>(n_y)) % n_y;
    size_t const i_z = static_cast<size_t>(f_z * static_cast<real_t>(n_z)) % n_z;

    size_t const idx = i_x * (n_y * n_z) + i_y * n_z + i_z;
    sdf_hist.partials[sym][idx] += inv_dv; // Density contribution per frame

    // Also accumulate to total
    if (!sdf_hist.partials.contains("Total")) {
      sdf_hist.partials["Total"].assign(total_bins, 0.0);
    }
    sdf_hist.partials["Total"][idx] += inv_dv;
  }

  if (!sdf_hist.partials.contains("Total")) {
    sdf_hist.partials["Total"].assign(total_bins, 0.0);
  }

  dists.addHistogram("SDF", std::move(sdf_hist));
}

} // namespace correlation::calculators
