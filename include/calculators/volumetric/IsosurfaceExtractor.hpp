/**
 * @file IsosurfaceExtractor.hpp
 * @brief Watertight Marching-Tetrahedra isosurface mesh extraction on VolumetricGrid.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/VolumetricGrid.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace correlation::calculators::volumetric {

/**
 * @brief Indexed triangle mesh representing an extracted volumetric isosurface.
 */
struct IsosurfaceMesh {
  std::vector<std::array<float, 3>> vertices;  ///< Vertex positions in Cartesian Angstroms.
  std::vector<std::array<float, 3>> normals;   ///< Outward unit normals (from high to low density).
  std::vector<std::array<uint32_t, 3>> triangles; ///< Counter-clockwise triangle vertex indices.
  double isovalue{0.0};                        ///< Scalar isovalue used for extraction.
  double surface_area_a2{0.0};                 ///< Total surface area in square Angstroms.
  double enclosed_volume_a3{0.0};              ///< Signed enclosed volume in cubic Angstroms.
};

/**
 * @brief Stateless watertight isosurface extractor using Kuhn 6-tetrahedra decomposition.
 *
 * Unlike standard Marching Cubes, Marching Tetrahedra has zero face-saddle ambiguities,
 * guarantees a watertight manifold mesh, and maps fractional voxel coordinates directly
 * through arbitrary triclinic cell lattice vectors.
 */
class IsosurfaceExtractor {
public:
  /**
   * @brief Extracts an indexed isosurface mesh at the specified scalar isovalue.
   * @param[in] grid Periodic 3D volumetric scalar field.
   * @param[in] isovalue Target scalar threshold.
   * @return IsosurfaceMesh (empty if isovalue is outside [min, max]) or an error string.
   */
  [[nodiscard]] static std::expected<IsosurfaceMesh, std::string>
  extract(const core::VolumetricGrid &grid, double isovalue);
};

} // namespace correlation::calculators::volumetric
