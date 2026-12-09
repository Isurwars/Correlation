/**
 * @file MeshExporter.cpp
 * @brief VTK Legacy ASCII, Wavefront OBJ, and self-contained glTF 2.0 3D mesh/line exporters.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "writers/MeshExporter.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::writers {

namespace {

[[nodiscard]] std::string base64Encode(std::span<const std::uint8_t> bytes) {
  constexpr std::string_view K_ALPHA =
      "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
  std::string out;
  out.reserve(((bytes.size() + 2U) / 3U) * 4U);
  for (std::size_t idx = 0U; idx < bytes.size(); idx += 3U) {
    const std::uint32_t oct0 = bytes[idx];
    const std::uint32_t oct1 = (idx + 1U < bytes.size()) ? bytes[idx + 1U] : 0U;
    const std::uint32_t oct2 = (idx + 2U < bytes.size()) ? bytes[idx + 2U] : 0U;
    const std::uint32_t triple = (oct0 << 16U) | (oct1 << 8U) | oct2;
    out.push_back(K_ALPHA[(triple >> 18U) & 0x3FU]);
    out.push_back(K_ALPHA[(triple >> 12U) & 0x3FU]);
    out.push_back((idx + 1U < bytes.size()) ? K_ALPHA[(triple >> 6U) & 0x3FU] : '=');
    out.push_back((idx + 2U < bytes.size()) ? K_ALPHA[triple & 0x3FU] : '=');
  }
  return out;
}

template <typename T> void appendPodBytes(std::vector<std::uint8_t> &buf, const T &val) {
  const std::size_t old_size = buf.size();
  buf.resize(old_size + sizeof(T));
  std::memcpy(buf.data() + old_size, &val, sizeof(T));
}

} // namespace

std::expected<void, std::string> MeshExporter::writeVtkMesh(const std::filesystem::path &file_path,
                                                            const render3d::MeshInstance &mesh) {
  std::ofstream out(file_path, std::ios::trunc);
  if (!out) {
    return std::unexpected("Failed to open VTK mesh file for writing: " + file_path.string());
  }
  const std::size_t n_verts = mesh.vertices.size();
  const std::size_t n_tris = mesh.indices.size() / 3U;

  out << "# vtk DataFile Version 3.0\n";
  out << (mesh.name.empty() ? "Correlation Surface Mesh" : mesh.name) << "\n";
  out << "ASCII\nDATASET POLYDATA\n";
  out << std::fixed << std::setprecision(6);
  out << "POINTS " << n_verts << " float\n";
  for (const auto &vert : mesh.vertices) {
    out << vert.position.x() << " " << vert.position.y() << " " << vert.position.z() << "\n";
  }
  out << "POLYGONS " << n_tris << " " << (n_tris * 4U) << "\n";
  for (std::size_t idx = 0U; idx < n_tris; ++idx) {
    out << "3 " << mesh.indices[(idx * 3U) + 0U] << " " << mesh.indices[(idx * 3U) + 1U] << " "
        << mesh.indices[(idx * 3U) + 2U] << "\n";
  }
  out << "POINT_DATA " << n_verts << "\nNORMALS normals float\n";
  for (const auto &vert : mesh.vertices) {
    out << vert.normal.x() << " " << vert.normal.y() << " " << vert.normal.z() << "\n";
  }
  return {};
}

std::expected<void, std::string>
MeshExporter::writeVtkLines(const std::filesystem::path &file_path,
                            std::span<const render3d::ArrowInstance> arrows) {
  std::ofstream out(file_path, std::ios::trunc);
  if (!out) {
    return std::unexpected("Failed to open VTK lines file for writing: " + file_path.string());
  }
  const std::size_t n_segs = arrows.size();
  out << "# vtk DataFile Version 3.0\nCorrelation 3D Line Network\nASCII\nDATASET POLYDATA\n";
  out << std::fixed << std::setprecision(6);
  out << "POINTS " << (n_segs * 2U) << " float\n";
  for (const auto &arr : arrows) {
    const auto end_pt = arr.origin + arr.vector;
    out << arr.origin.x() << " " << arr.origin.y() << " " << arr.origin.z() << "\n";
    out << end_pt.x() << " " << end_pt.y() << " " << end_pt.z() << "\n";
  }
  out << "LINES " << n_segs << " " << (n_segs * 3U) << "\n";
  for (std::size_t idx = 0U; idx < n_segs; ++idx) {
    out << "2 " << (idx * 2U) << " " << ((idx * 2U) + 1U) << "\n";
  }
  out << "CELL_DATA " << n_segs << "\nSCALARS radius float 1\nLOOKUP_TABLE default\n";
  for (const auto &arr : arrows) {
    out << arr.shaft_radius << "\n";
  }
  return {};
}

std::expected<void, std::string> MeshExporter::writeObjMesh(const std::filesystem::path &file_path,
                                                            const render3d::MeshInstance &mesh) {
  std::ofstream out(file_path, std::ios::trunc);
  if (!out) {
    return std::unexpected("Failed to open OBJ mesh file for writing: " + file_path.string());
  }
  out << "# Wavefront OBJ exported by Correlation\n";
  if (!mesh.name.empty()) {
    out << "o " << mesh.name << "\n";
  }
  out << std::fixed << std::setprecision(6);
  for (const auto &vert : mesh.vertices) {
    out << "v " << vert.position.x() << " " << vert.position.y() << " " << vert.position.z()
        << "\n";
  }
  for (const auto &vert : mesh.vertices) {
    out << "vn " << vert.normal.x() << " " << vert.normal.y() << " " << vert.normal.z() << "\n";
  }
  const std::size_t n_tris = mesh.indices.size() / 3U;
  for (std::size_t idx = 0U; idx < n_tris; ++idx) {
    const std::uint32_t idx0 = mesh.indices[(idx * 3U) + 0U] + 1U;
    const std::uint32_t idx1 = mesh.indices[(idx * 3U) + 1U] + 1U;
    const std::uint32_t idx2 = mesh.indices[(idx * 3U) + 2U] + 1U;
    out << "f " << idx0 << "//" << idx0 << " " << idx1 << "//" << idx1 << " " << idx2 << "//"
        << idx2 << "\n";
  }
  return {};
}

std::expected<void, std::string> MeshExporter::writeGltfMesh(const std::filesystem::path &file_path,
                                                             const render3d::MeshInstance &mesh) {
  if (mesh.vertices.empty() || mesh.indices.size() < 3U) {
    return std::unexpected("Cannot export empty mesh to glTF 2.0");
  }
  std::ofstream out(file_path, std::ios::trunc);
  if (!out) {
    return std::unexpected("Failed to open glTF file for writing: " + file_path.string());
  }

  std::array<float, 3> pmin{std::numeric_limits<float>::max(), std::numeric_limits<float>::max(),
                            std::numeric_limits<float>::max()};
  std::array<float, 3> pmax{std::numeric_limits<float>::lowest(),
                            std::numeric_limits<float>::lowest(),
                            std::numeric_limits<float>::lowest()};

  std::vector<std::uint8_t> bin;
  const std::size_t pos_bytes = mesh.vertices.size() * 3U * sizeof(float);
  const std::size_t norm_bytes = pos_bytes;
  const std::size_t idx_bytes = mesh.indices.size() * sizeof(std::uint32_t);
  bin.reserve(pos_bytes + norm_bytes + idx_bytes);

  for (const auto &vert : mesh.vertices) {
    const std::array<float, 3> pos{vert.position.x(), vert.position.y(), vert.position.z()};
    for (std::size_t axis = 0U; axis < 3U; ++axis) {
      pmin.at(axis) = std::min(pmin.at(axis), pos.at(axis));
      pmax.at(axis) = std::max(pmax.at(axis), pos.at(axis));
      appendPodBytes(bin, pos.at(axis));
    }
  }
  for (const auto &vert : mesh.vertices) {
    appendPodBytes(bin, vert.normal.x());
    appendPodBytes(bin, vert.normal.y());
    appendPodBytes(bin, vert.normal.z());
  }
  for (const std::uint32_t idx_val : mesh.indices) {
    appendPodBytes(bin, idx_val);
  }

  const std::string b64 = base64Encode(bin);
  out << std::fixed << std::setprecision(6);
  out << "{\n"
      << R"(  "asset": {"version": "2.0", "generator": "Correlation"},)" << "\n"
      << R"(  "scene": 0,)" << "\n"
      << R"(  "scenes": [{"nodes": [0]}],)" << "\n"
      << R"(  "nodes": [{"mesh": 0}],)" << "\n"
      << R"(  "meshes": [{"primitives": [{"attributes": {"POSITION": 0, "NORMAL": 1}, "indices": 2}]}],)"
      << "\n"
      << R"(  "buffers": [{"byteLength": )" << bin.size()
      << R"(, "uri": "data:application/octet-stream;base64,)" << b64 << R"("}],)" << "\n"
      << R"(  "bufferViews": [)" << "\n"
      << R"(    {"buffer": 0, "byteOffset": 0, "byteLength": )" << pos_bytes
      << R"(, "target": 34962},)" << "\n"
      << R"(    {"buffer": 0, "byteOffset": )" << pos_bytes << R"(, "byteLength": )" << norm_bytes
      << R"(, "target": 34962},)" << "\n"
      << R"(    {"buffer": 0, "byteOffset": )" << (pos_bytes + norm_bytes) << R"(, "byteLength": )"
      << idx_bytes << R"(, "target": 34963})" << "\n"
      << "  ],\n"
      << R"(  "accessors": [)" << "\n"
      << R"(    {"bufferView": 0, "componentType": 5126, "count": )" << mesh.vertices.size()
      << R"(, "type": "VEC3", "min": [)" << pmin[0] << ", " << pmin[1] << ", " << pmin[2]
      << R"(], "max": [)" << pmax[0] << ", " << pmax[1] << ", " << pmax[2] << "]},\n"
      << R"(    {"bufferView": 1, "componentType": 5126, "count": )" << mesh.vertices.size()
      << R"(, "type": "VEC3"},)" << "\n"
      << R"(    {"bufferView": 2, "componentType": 5125, "count": )" << mesh.indices.size()
      << R"(, "type": "SCALAR"})" << "\n"
      << "  ]\n"
      << "}\n";
  return {};
}

} // namespace correlation::writers
