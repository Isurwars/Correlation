/**
 * @file PlanarAverageCalculator.hpp
 * @brief Planar/macroscopic averaging, work function estimation, 2D slicing,
 *        and charge-density difference tools for VolumetricGrid data.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/VolumetricGrid.hpp"

#include <array>
#include <expected>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::calculators::volumetric {

/**
 * @brief Result of planar and macroscopic averaging along a crystallographic axis.
 */
struct PlanarAverageResult {
  size_t axis{2};                            ///< Axis index (0=a, 1=b, 2=c).
  double axis_length_a{0.0};                 ///< Total lattice vector length along axis (Angstrom).
  std::vector<double> positions_a;           ///< Coordinate along axis (Angstrom).
  std::vector<double> planar_average;        ///< Plane-averaged field values.
  std::vector<double> macroscopic_average;   ///< Periodic sliding-window macroscopic average.
  double vacuum_level{0.0};                  ///< Estimated vacuum plateau (max of macroscopic avg).
  double bulk_level{0.0};                    ///< Estimated bulk minimum (min of macroscopic avg).
  std::optional<double> work_function_ev;    ///< Vacuum level minus Fermi energy (eV), if given.
};

/**
 * @brief 2D scalar slice sampled from a 3D VolumetricGrid.
 */
struct Slice2D {
  size_t nu{0};              ///< Number of samples along local U axis.
  size_t nv{0};              ///< Number of samples along local V axis.
  double width_a{0.0};       ///< Physical width along U (Angstrom).
  double height_a{0.0};      ///< Physical height along V (Angstrom).
  std::vector<double> values; ///< Row-major values of size nu * nv: values[iu * nv + iv].
  double min_value{0.0};     ///< Minimum value in the slice.
  double max_value{0.0};     ///< Maximum value in the slice.
};

/**
 * @brief Stateless calculator for planar/macroscopic averages, 2D slices, and grid differences.
 */
class PlanarAverageCalculator {
public:
  /**
   * @brief Computes planar average, optional periodic macroscopic average, and work function.
   * @param[in] grid Input volumetric grid (e.g. electrostatic potential or charge density).
   * @param[in] axis Crystallographic axis index (0=a, 1=b, 2=c).
   * @param[in] macro_window_a Macroscopic averaging window width in Angstroms (0 disables smoothing).
   * @param[in] fermi_energy_ev Optional Fermi energy in eV for work-function calculation.
   * @return PlanarAverageResult or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<PlanarAverageResult, std::string>
  compute(const core::VolumetricGrid &grid, size_t axis = 2, double macro_window_a = 0.0,
          std::optional<double> fermi_energy_ev = std::nullopt);

  /**
   * @brief Extracts a 2D slice perpendicular to a crystallographic axis at fractional coordinate.
   * @param[in] grid Input volumetric grid.
   * @param[in] axis Normal crystallographic axis (0=a, 1=b, 2=c).
   * @param[in] frac_position Fractional coordinate along `axis` (wrapped into [0, 1)).
   * @return Slice2D or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<Slice2D, std::string>
  sliceOrthogonal(const core::VolumetricGrid &grid, size_t axis, double frac_position);

  /**
   * @brief Samples an arbitrary 2D parallelogram plane in Cartesian space using periodic
   *        trilinear interpolation.
   * @param[in] grid Input volumetric grid.
   * @param[in] origin_cart Plane origin in Cartesian Angstroms.
   * @param[in] u_vec_cart In-plane U span vector in Angstroms.
   * @param[in] v_vec_cart In-plane V span vector in Angstroms.
   * @param[in] num_u Number of sample points along U (>= 2).
   * @param[in] num_v Number of sample points along V (>= 2).
   * @return Slice2D or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<Slice2D, std::string>
  slicePlane(const core::VolumetricGrid &grid, const std::array<double, 3> &origin_cart,
             const std::array<double, 3> &u_vec_cart, const std::array<double, 3> &v_vec_cart,
             size_t num_u, size_t num_v);

  /**
   * @brief Computes charge-density difference: total - sum(subsystems).
   * @param[in] total Combined system grid.
   * @param[in] subsystems Subsystem grids with identical dimensions to `total`.
   * @param[in] result_name Semantic name for the output grid.
   * @return Difference VolumetricGrid or an error string if dimensions mismatch.
   */
  [[nodiscard]] static std::expected<core::VolumetricGrid, std::string>
  chargeDensityDifference(const core::VolumetricGrid &total,
                          std::span<const core::VolumetricGrid> subsystems,
                          std::string_view result_name = "charge_density_difference");
};

} // namespace correlation::calculators::volumetric
