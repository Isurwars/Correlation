/**
 * @file SurfaceMeshCalculator.hpp
 * @brief Surface mesh generation (Connolly SES, Solvent-Accessible SAS, Gaussian Density) and
 * porous volume/surface area characterization (gravimetric/volumetric area, open/closed porosity,
 * bulk/skeletal density).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "core/Cell.hpp"
#include "render3d/Scene3D.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <unordered_map>

namespace correlation::calculators {

/**
 * @enum SurfaceMeshMode
 * @brief Surface definition used for mesh extraction and porous volume integration.
 */
enum class SurfaceMeshMode : std::uint8_t {
  ConnollySES = 0,          ///< Connolly Solvent-Excluded Surface (rolling-probe closing).
  SolventAccessibleSAS = 1, ///< Solvent-Accessible Surface (probe-center envelope R_i + r_p).
  GaussianDensity = 2,      ///< Smooth Gaussian atomic density isosurface (OVITO parity).
};

/**
 * @enum ProbeGas
 * @brief Standard physisorption probe gas presets for porous materials characterization.
 */
enum class ProbeGas : std::uint8_t {
  Custom = 0,
  Helium = 1,   ///< He kinetic radius 1.28 A (Helium void fraction).
  Hydrogen = 2, ///< H2 kinetic radius 1.45 A.
  CO2 = 3,      ///< CO2 kinetic radius 1.65 A.
  Argon = 4,    ///< Ar kinetic radius 1.70 A.
  Nitrogen = 5, ///< N2 kinetic radius 1.86 A (BET/NLDFT standard).
};

/**
 * @struct SurfaceMeshParams
 * @brief Configuration for Connolly SES/SAS and Gaussian Density surface analysis.
 */
struct SurfaceMeshParams {
  SurfaceMeshMode mode{SurfaceMeshMode::ConnollySES};
  ProbeGas probe_gas{ProbeGas::Custom};
  float probe_radius{1.28F};     ///< Rolling probe radius r_p in Angstroms (used if Custom).
  float grid_spacing{0.35F};     ///< Target voxel spacing in Angstroms (clamped to grid limits).
  std::size_t max_grid_dim{96U}; ///< Maximum voxels per lattice axis (bounds memory/runtime).
  float radius_scale{1.0F};      ///< Uniform scaling multiplier for atomic vdW radii.
  float gaussian_isolevel{0.6F}; ///< Isosurface threshold for GaussianDensity mode.
  float mesh_opacity{0.65F};     ///< Visual opacity of generated render3d::MeshInstance.
  bool extract_mesh{true};       ///< Set false for fast volume/area-only batch screening.
  std::unordered_map<std::string, float>
      custom_radii; ///< Optional per-element vdW radius overrides.
};

/**
 * @struct SurfaceMeshResult
 * @brief Quantitative porous surface/volume metrics and watertight 3D MeshInstance.
 */
struct SurfaceMeshResult {
  // Surface areas
  double surface_area_ang2{0.0};             ///< Extracted surface area (A^2).
  double gravimetric_surface_area_m2g{0.0};  ///< Surface area per unit framework mass (m^2/g).
  double volumetric_surface_area_m2cm3{0.0}; ///< Surface area per unit cell volume (m^2/cm^3).

  // Volumes (Angstroms^3)
  double cell_volume_ang3{0.0};       ///< Total periodic simulation cell volume (A^3).
  double solid_volume_ang3{0.0};      ///< Skeletal / solid framework volume (A^3).
  double void_volume_ang3{0.0};       ///< Total void (Connolly POV or Gaussian void) volume (A^3).
  double accessible_volume_ang3{0.0}; ///< Percolating/open probe-center accessible volume (A^3).
  double inaccessible_volume_ang3{0.0};    ///< Closed/isolated probe-center cavity volume (A^3).
  double connolly_open_volume_ang3{0.0};   ///< Open Connolly probe-occupiable volume (A^3).
  double connolly_closed_volume_ang3{0.0}; ///< Closed Connolly probe-occupiable volume (A^3).

  // Porosity & Densities
  double total_porosity{0.0};           ///< void_volume / cell_volume in [0, 1].
  double open_porosity{0.0};            ///< connolly_open_volume / cell_volume in [0, 1].
  double closed_porosity{0.0};          ///< connolly_closed_volume / cell_volume in [0, 1].
  double bulk_density_gcm3{0.0};        ///< Framework mass / cell_volume (g/cm^3).
  double skeletal_density_gcm3{0.0};    ///< Framework mass / solid_volume (g/cm^3).
  std::size_t open_pore_channels{0U};   ///< Number of percolating open pore components.
  std::size_t closed_pore_cavities{0U}; ///< Number of isolated closed void pockets.

  // 3D Geometry (ready for Scene3D::addMesh in Vulkan & CPU renderers)
  render3d::MeshInstance mesh;
};

/**
 * @class SurfaceMeshCalculator
 * @brief Computes Connolly Solvent-Excluded Surfaces (SES), Solvent-Accessible Surfaces (SAS),
 * and Gaussian Density isosurfaces with exact open/closed pore partitioning and porous metrics.
 */
class SurfaceMeshCalculator : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "SurfaceMesh"; }
  [[nodiscard]] std::string_view getShortName() const override { return "surface"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kTopologyPorosity; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes Connolly SES/SAS and Gaussian surface meshes, accessible/inaccessible "
           "volumes, and porous densities.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Returns standard kinetic probe radius (Angstroms) for a ProbeGas preset.
   */
  [[nodiscard]] static float probeRadiusForGas(ProbeGas gas, float custom_radius = 1.28F) noexcept;

  /**
   * @brief Returns standard Bondi/UFF van der Waals radius (Angstroms) for an element symbol.
   */
  [[nodiscard]] static float getVdwRadius(std::string_view symbol) noexcept;

  /**
   * @brief Computes surface mesh and porous volume/surface metrics for cell.
   * @param[in] cell Periodic simulation cell.
   * @param[in] params Surface mode, probe gas/radius, voxel spacing, and mesh options.
   * @return SurfaceMeshResult with areas, volumes, porosities, densities, and MeshInstance.
   */
  [[nodiscard]] static SurfaceMeshResult analyze(const correlation::core::Cell &cell,
                                                 const SurfaceMeshParams &params = {});

  /**
   * @brief Computes a 3-bin summary histogram (Solid, Open Void, Closed Void fractions).
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell, const SurfaceMeshParams &params = {});
};

} // namespace correlation::calculators
