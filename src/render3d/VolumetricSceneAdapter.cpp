/**
 * @file VolumetricSceneAdapter.cpp
 * @brief Implementation of VolumetricSceneAdapter bridging VolumetricGrid isosurfaces to Scene3D.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/VolumetricSceneAdapter.hpp"

#include <algorithm>
#include <cmath>
#include <utility>

namespace correlation::render3d {

MeshInstance VolumetricSceneAdapter::toMeshInstance(
    const calculators::volumetric::IsosurfaceMesh &iso, std::string name, RgbaColor color,
    float opacity, bool wireframe) {
  MeshInstance mesh{};
  mesh.name = std::move(name);
  mesh.opacity = std::clamp(opacity, 0.0F, 1.0F);
  mesh.visible = true;
  mesh.double_sided = true;
  mesh.wireframe = wireframe;

  mesh.vertices.reserve(iso.vertices.size());
  for (size_t i = 0U; i < iso.vertices.size(); ++i) {
    MeshVertex vtx{};
    vtx.position = {iso.vertices[i][0], iso.vertices[i][1], iso.vertices[i][2]};
    if (i < iso.normals.size()) {
      vtx.normal = {iso.normals[i][0], iso.normals[i][1], iso.normals[i][2]};
    }
    vtx.color = color;
    mesh.vertices.push_back(vtx);
  }

  mesh.indices.reserve(iso.triangles.size() * 3U);
  for (const auto &tri : iso.triangles) {
    mesh.indices.push_back(tri[0]);
    mesh.indices.push_back(tri[1]);
    mesh.indices.push_back(tri[2]);
  }

  if (iso.normals.size() != iso.vertices.size() && !mesh.indices.empty()) {
    mesh.computeSmoothNormals();
  }
  return mesh;
}

std::expected<size_t, std::string>
VolumetricSceneAdapter::attachIsosurface(Scene3D &scene, const core::VolumetricGrid &grid,
                                         const VolumetricVisualOptions &opts) {
  const auto pos_iso = calculators::volumetric::IsosurfaceExtractor::extract(grid, opts.isovalue);
  if (!pos_iso) {
    return std::unexpected(pos_iso.error());
  }

  size_t attached = 0U;
  if (!pos_iso->triangles.empty()) {
    scene.addMesh(toMeshInstance(*pos_iso, opts.name_prefix + "_pos", opts.positive_color,
                                 opts.opacity, opts.wireframe));
    ++attached;
  }

  if (opts.symmetric_negative && std::abs(opts.isovalue) > 0.0) {
    const auto neg_iso =
        calculators::volumetric::IsosurfaceExtractor::extract(grid, -opts.isovalue);
    if (!neg_iso) {
      return std::unexpected(neg_iso.error());
    }
    if (!neg_iso->triangles.empty()) {
      scene.addMesh(toMeshInstance(*neg_iso, opts.name_prefix + "_neg", opts.negative_color,
                                   opts.opacity, opts.wireframe));
      ++attached;
    }
  }

  return attached;
}

} // namespace correlation::render3d
