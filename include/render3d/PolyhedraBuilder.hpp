/**
 * @file PolyhedraBuilder.hpp
 * @brief Convex hull coordination polyhedra builder for 3D molecular scenes.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "render3d/Scene3D.hpp"
#include <cstdint>
#include <vector>

namespace correlation::render3d {

/**
 * @struct PolyhedraConfig
 * @brief Controls coordination shell bounds and visual opacity for polyhedron generation.
 */
struct PolyhedraConfig {
  double bond_cutoff_scale{1.15};  ///< Covalent cutoff multiplier for 1st-shell neighbors.
  std::size_t min_coordination{4}; ///< Minimum neighbor count to form a 3D polyhedron.
  std::size_t max_coordination{8}; ///< Maximum neighbor count to include.
  std::uint8_t face_alpha{110};    ///< Translucent alpha [0, 255] for Vulkan shaded faces.
};

/**
 * @brief Builds convex hull coordination polyhedron faces around visible atoms in a Scene3D.
 * @param[in] scene Source 3D scene with atom positions, covalent radii, and optional lattice.
 * @param[in] config Coordination count bounds and opacity configuration.
 * @return Vector of outward-oriented triangular polyhedron faces.
 */
[[nodiscard]] std::vector<PolyhedronFace> buildCoordinationPolyhedra(
    const Scene3D &scene, const PolyhedraConfig &config = {});

} // namespace correlation::render3d
