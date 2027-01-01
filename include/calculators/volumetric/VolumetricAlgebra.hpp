/**
 * @file VolumetricAlgebra.hpp
 * @brief Volumetric grid arithmetic (Charge Density Difference delta-rho, linear combinations),
 *        ESP-to-isosurface scalar color mapping, and HOMO/LUMO frontier orbital extraction.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/volumetric/IsosurfaceExtractor.hpp"
#include "core/VolumetricGrid.hpp"
#include "results/CalculationResult.hpp"

#include <array>
#include <expected>
#include <string>
#include <vector>

namespace correlation::calculators::volumetric {

/**
 * @brief Result of a Charge Density Difference calculation: delta_rho = rho_AB - rho_A - rho_B.
 */
struct ChargeDensityDifferenceResult {
  core::VolumetricGrid delta_grid;
  double net_integral_e{0.0};
  double accumulation_e{0.0};
  double depletion_e{0.0};
  std::vector<double> planar_average_c;
};

/**
 * @brief Frontier molecular/crystal orbital summary (HOMO, LUMO, and gap).
 */
struct FrontierOrbitalSummary {
  int homo_band_index{-1};
  int lumo_band_index{-1};
  double homo_ev{0.0};
  double lumo_ev{0.0};
  double gap_ev{0.0};
  bool is_metallic{false};
};

/**
 * @brief Stateless volumetric grid algebra, ESP color mapping, and frontier orbital analyzer.
 */
class VolumetricAlgebra {
public:
  /**
   * @brief Computes charge density difference delta_rho = rho_ab - rho_a - rho_b with
   *        Kahan-compensated charge conservation integrals and c-axis planar average.
   * @param[in] rho_ab Combined system charge density grid.
   * @param[in] rho_a Fragment A (e.g. slab) charge density grid.
   * @param[in] rho_b Fragment B (e.g. adsorbate) charge density grid.
   * @return ChargeDensityDifferenceResult or error if grid dimensions mismatch.
   */
  [[nodiscard]] static std::expected<ChargeDensityDifferenceResult, std::string>
  chargeDensityDifference(const core::VolumetricGrid &rho_ab, const core::VolumetricGrid &rho_a,
                          const core::VolumetricGrid &rho_b);

  /**
   * @brief Computes a weighted linear combination `weight_a * grid_a + weight_b * grid_b`.
   * @param[in] grid_a First volumetric grid.
   * @param[in] weight_a Scalar weight for `grid_a`.
   * @param[in] grid_b Second volumetric grid (must match `grid_a` dimensions).
   * @param[in] weight_b Scalar weight for `grid_b`.
   * @param[in] name Output grid semantic name.
   * @return Resulting VolumetricGrid or error string.
   */
  [[nodiscard]] static std::expected<core::VolumetricGrid, std::string>
  linearCombination(const core::VolumetricGrid &grid_a, double weight_a,
                    const core::VolumetricGrid &grid_b, double weight_b,
                    std::string name = "combined");

  /**
   * @brief Maps a scalar value in [min_val, max_val] to a blue-white-red diverging RGB triple.
   * @param[in] value Scalar value (e.g. electrostatic potential).
   * @param[in] min_val Lower color-scale bound (maps to blue).
   * @param[in] max_val Upper color-scale bound (maps to red).
   * @return Clamped RGB color in [0, 1].
   */
  [[nodiscard]] static std::array<float, 3>
  mapScalarToDivergingRgb(double value, double min_val, double max_val) noexcept;

  /**
   * @brief Samples a scalar field (e.g. ESP) at each vertex of an extracted isosurface mesh
   *        and returns per-vertex diverging RGB colors for 3D rendering.
   * @param[in] iso Extracted isosurface mesh (e.g. electron density isosurface).
   * @param[in] scalar_field Secondary volumetric field (e.g. LOCPOT / ESP).
   * @param[in] min_val Lower color-scale bound.
   * @param[in] max_val Upper color-scale bound.
   * @return Per-vertex RGB color array matching `iso.vertices.size()`.
   */
  [[nodiscard]] static std::vector<std::array<float, 3>>
  sampleMappedColors(const IsosurfaceMesh &iso, const core::VolumetricGrid &scalar_field,
                     double min_val, double max_val);

  /**
   * @brief Extracts HOMO, LUMO, and energy gap from parsed ElectronicBands.
   * @param[in] bands Electronic Kohn-Sham eigenvalues and Fermi energy.
   * @return FrontierOrbitalSummary or error string if bands are empty.
   */
  [[nodiscard]] static std::expected<FrontierOrbitalSummary, std::string>
  extractFrontierOrbitals(const results::ElectronicBands &bands);
};

} // namespace correlation::calculators::volumetric
