/**
 * @file MeshExporter.hpp
 * @brief 3D geometry exporters (VTK Legacy ASCII, Wavefront OBJ, and self-contained glTF 2.0) for
 * Connolly/Gaussian Surface Meshes and DXA/Porous 3D line/tube networks.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "render3d/Scene3D.hpp"

#include <expected>
#include <filesystem>
#include <span>
#include <string>

namespace correlation::writers {

/**
 * @class MeshExporter
 * @brief Exports 3D triangle meshes and line/tube networks to VTK, OBJ, and glTF 2.0 formats.
 */
class MeshExporter {
public:
  /**
   * @brief Writes a MeshInstance as a ParaView-compatible VTK Legacy ASCII POLYDATA file (.vtk).
   */
  [[nodiscard]] static std::expected<void, std::string>
  writeVtkMesh(const std::filesystem::path &file_path, const render3d::MeshInstance &mesh);

  /**
   * @brief Writes ArrowInstance segments (DXA dislocation lines, porous skeletons) as VTK POLYDATA
   * LINES (.vtk).
   */
  [[nodiscard]] static std::expected<void, std::string>
  writeVtkLines(const std::filesystem::path &file_path,
                std::span<const render3d::ArrowInstance> arrows);

  /**
   * @brief Writes a MeshInstance as a Wavefront OBJ file (.obj) with vertex normals.
   */
  [[nodiscard]] static std::expected<void, std::string>
  writeObjMesh(const std::filesystem::path &file_path, const render3d::MeshInstance &mesh);

  /**
   * @brief Writes a MeshInstance as a self-contained glTF 2.0 (.gltf) JSON with embedded base64
   * binary buffer.
   */
  [[nodiscard]] static std::expected<void, std::string>
  writeGltfMesh(const std::filesystem::path &file_path, const render3d::MeshInstance &mesh);
};

} // namespace correlation::writers
