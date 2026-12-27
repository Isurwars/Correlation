/**
 * @file PlanarAverageCalculator.cpp
 * @brief Implementation of planar/macroscopic averaging, 2D slicing, and density difference.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/volumetric/PlanarAverageCalculator.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>

namespace correlation::calculators::volumetric {

namespace {

[[nodiscard]] size_t wrapPeriodicIndex(int64_t idx, size_t count) noexcept {
  const auto scount = static_cast<int64_t>(count);
  int64_t rem = idx % scount;
  if (rem < 0) {
    rem += scount;
  }
  return static_cast<size_t>(rem);
}

/**
 * @brief Periodic Baldereschi box-filter macroscopic average with exact fractional-bin edges.
 */
[[nodiscard]] std::vector<double> computePeriodicMacroAverage(const std::vector<double> &planar,
                                                              double window_bins) {
  const size_t nbins = planar.size();
  if (nbins == 0 || window_bins <= 0.0) {
    return planar;
  }

  const double eff_window = std::min(window_bins, static_cast<double>(nbins));
  if (eff_window <= 1.0) {
    return planar;
  }

  // Center bin covers [-0.5, +0.5]; remaining half-width outside center bin is (W - 1) / 2.
  const double rem_half = 0.5 * (eff_window - 1.0);
  const auto full_half = static_cast<int64_t>(std::floor(rem_half));
  const double edge_frac = rem_half - static_cast<double>(full_half);

  std::vector<double> macro(nbins, 0.0);
  for (size_t idx = 0; idx < nbins; ++idx) {
    const auto center = static_cast<int64_t>(idx);
    double accum = planar[idx];
    double weight_sum = 1.0;

    for (int64_t offset = 1; offset <= full_half; ++offset) {
      const size_t plus_idx = wrapPeriodicIndex(center + offset, nbins);
      const size_t minus_idx = wrapPeriodicIndex(center - offset, nbins);
      accum += planar[plus_idx] + planar[minus_idx];
      weight_sum += 2.0;
    }

    if (edge_frac > 1e-12) {
      const int64_t edge_off = full_half + 1;
      const size_t plus_idx = wrapPeriodicIndex(center + edge_off, nbins);
      const size_t minus_idx = wrapPeriodicIndex(center - edge_off, nbins);
      accum += edge_frac * (planar[plus_idx] + planar[minus_idx]);
      weight_sum += 2.0 * edge_frac;
    }

    macro[idx] = accum / weight_sum;
  }
  return macro;
}

[[nodiscard]] std::pair<double, double> computeMinMax(const std::vector<double> &values) noexcept {
  if (values.empty()) {
    return {0.0, 0.0};
  }
  const auto [min_it, max_it] = std::ranges::minmax_element(values);
  return {*min_it, *max_it};
}

} // namespace

std::expected<PlanarAverageResult, std::string>
PlanarAverageCalculator::compute(const core::VolumetricGrid &grid, size_t axis,
                                 double macro_window_a, std::optional<double> fermi_energy_ev) {
  if (grid.empty()) {
    return std::unexpected("PlanarAverageCalculator: grid is empty.");
  }
  if (axis > 2U) {
    return std::unexpected("PlanarAverageCalculator: axis must be 0, 1, or 2.");
  }
  if (macro_window_a < 0.0) {
    return std::unexpected("PlanarAverageCalculator: macro_window_a must be >= 0.");
  }

  const auto &lat = grid.cell().latticeVectors();
  const auto axis_len = static_cast<double>(math::norm(lat[axis]));
  const size_t nbins = grid.dims().at(axis);
  if (nbins == 0 || axis_len <= 0.0) {
    return std::unexpected("PlanarAverageCalculator: degenerate grid axis.");
  }

  PlanarAverageResult result;
  result.axis = axis;
  result.axis_length_a = axis_len;
  result.positions_a.resize(nbins);
  const double step_a = axis_len / static_cast<double>(nbins);
  for (size_t idx = 0; idx < nbins; ++idx) {
    result.positions_a[idx] = static_cast<double>(idx) * step_a;
  }

  result.planar_average = grid.planarAverage(axis);
  const double window_bins = (macro_window_a > 0.0) ? (macro_window_a / step_a) : 0.0;
  result.macroscopic_average = computePeriodicMacroAverage(result.planar_average, window_bins);

  const auto [min_val, max_val] = computeMinMax(result.macroscopic_average);
  result.bulk_level = min_val;
  result.vacuum_level = max_val;
  if (fermi_energy_ev.has_value()) {
    result.work_function_ev = result.vacuum_level - fermi_energy_ev.value();
  }

  return result;
}

std::expected<Slice2D, std::string>
PlanarAverageCalculator::sliceOrthogonal(const core::VolumetricGrid &grid, size_t axis,
                                         double frac_position) {
  if (grid.empty()) {
    return std::unexpected("PlanarAverageCalculator::sliceOrthogonal: grid is empty.");
  }
  if (axis > 2U) {
    return std::unexpected("PlanarAverageCalculator::sliceOrthogonal: axis must be 0, 1, or 2.");
  }

  const size_t u_axis = (axis + 1U) % 3U;
  const size_t v_axis = (axis + 2U) % 3U;
  const size_t num_u = grid.dims().at(u_axis);
  const size_t num_v = grid.dims().at(v_axis);
  const auto &lat = grid.cell().latticeVectors();

  Slice2D slice;
  slice.nu = num_u;
  slice.nv = num_v;
  slice.width_a = static_cast<double>(math::norm(lat[u_axis]));
  slice.height_a = static_cast<double>(math::norm(lat[v_axis]));
  slice.values.resize(num_u * num_v);

  const double wrapped_frac = frac_position - std::floor(frac_position);
  for (size_t iu = 0; iu < num_u; ++iu) {
    const double frac_u = static_cast<double>(iu) / static_cast<double>(num_u);
    for (size_t iv = 0; iv < num_v; ++iv) {
      const double frac_v = static_cast<double>(iv) / static_cast<double>(num_v);
      std::array<double, 3> frac_coords{0.0, 0.0, 0.0};
      frac_coords.at(axis) = wrapped_frac;
      frac_coords.at(u_axis) = frac_u;
      frac_coords.at(v_axis) = frac_v;
      slice.values[iu * num_v + iv] =
          grid.sampleFractional(frac_coords[0], frac_coords[1], frac_coords[2]);
    }
  }

  const auto [min_val, max_val] = computeMinMax(slice.values);
  slice.min_value = min_val;
  slice.max_value = max_val;
  return slice;
}

std::expected<Slice2D, std::string>
PlanarAverageCalculator::slicePlane(const core::VolumetricGrid &grid,
                                    const std::array<double, 3> &origin_cart,
                                    const std::array<double, 3> &u_vec_cart,
                                    const std::array<double, 3> &v_vec_cart, size_t num_u,
                                    size_t num_v) {
  if (grid.empty()) {
    return std::unexpected("PlanarAverageCalculator::slicePlane: grid is empty.");
  }
  if (num_u < 2U || num_v < 2U) {
    return std::unexpected("PlanarAverageCalculator::slicePlane: num_u and num_v must be >= 2.");
  }

  const double width_a = std::sqrt(u_vec_cart[0] * u_vec_cart[0] + u_vec_cart[1] * u_vec_cart[1] +
                                   u_vec_cart[2] * u_vec_cart[2]);
  const double height_a = std::sqrt(v_vec_cart[0] * v_vec_cart[0] + v_vec_cart[1] * v_vec_cart[1] +
                                    v_vec_cart[2] * v_vec_cart[2]);
  if (width_a <= 0.0 || height_a <= 0.0) {
    return std::unexpected("PlanarAverageCalculator::slicePlane: span vectors must be non-zero.");
  }

  Slice2D slice;
  slice.nu = num_u;
  slice.nv = num_v;
  slice.width_a = width_a;
  slice.height_a = height_a;
  slice.values.resize(num_u * num_v);

  const double inv_nu = 1.0 / static_cast<double>(num_u - 1U);
  const double inv_nv = 1.0 / static_cast<double>(num_v - 1U);

  for (size_t iu = 0; iu < num_u; ++iu) {
    const double coeff_u = static_cast<double>(iu) * inv_nu;
    for (size_t iv = 0; iv < num_v; ++iv) {
      const double coeff_v = static_cast<double>(iv) * inv_nv;
      const math::Vector3<real_t> pos{
          static_cast<real_t>(origin_cart[0] + coeff_u * u_vec_cart[0] + coeff_v * v_vec_cart[0]),
          static_cast<real_t>(origin_cart[1] + coeff_u * u_vec_cart[1] + coeff_v * v_vec_cart[1]),
          static_cast<real_t>(origin_cart[2] + coeff_u * u_vec_cart[2] + coeff_v * v_vec_cart[2]),
      };
      slice.values[iu * num_v + iv] = grid.sampleCartesian(pos);
    }
  }

  const auto [min_val, max_val] = computeMinMax(slice.values);
  slice.min_value = min_val;
  slice.max_value = max_val;
  return slice;
}

std::expected<core::VolumetricGrid, std::string>
PlanarAverageCalculator::chargeDensityDifference(const core::VolumetricGrid &total,
                                                 std::span<const core::VolumetricGrid> subsystems,
                                                 std::string_view result_name) {
  if (total.empty()) {
    return std::unexpected("PlanarAverageCalculator::chargeDensityDifference: total grid is empty.");
  }
  if (subsystems.empty()) {
    return std::unexpected(
        "PlanarAverageCalculator::chargeDensityDifference: at least one subsystem grid required.");
  }

  std::vector<double> diff = total.data();
  for (const auto &sub : subsystems) {
    if (sub.dims() != total.dims()) {
      return std::unexpected(
          "PlanarAverageCalculator::chargeDensityDifference: subsystem grid dimensions mismatch.");
    }
    const auto &sub_data = sub.data();
    for (size_t idx = 0; idx < diff.size(); ++idx) {
      diff[idx] -= sub_data[idx];
    }
  }

  return core::VolumetricGrid(total.cell(), total.dims(), std::move(diff), std::string(result_name),
                              total.units());
}

} // namespace correlation::calculators::volumetric
