/**
 * @file M4IoExportersTests.cpp
 * @brief Unit tests for M4.1 readers (LammpsDataReader, DcdReader) and writers (LammpsDataWriter,
 * LammpsDumpWriter, ExtXyzWriter, VTK/OBJ/glTF MeshExporter).
 */

#include "core/Cell.hpp"
#include "core/PropertyTable.hpp"
#include "readers/DcdReader.hpp"
#include "readers/LammpsDataReader.hpp"
#include "render3d/Scene3D.hpp"
#include "writers/MeshExporter.hpp"
#include "writers/structure/ExtXyzWriter.hpp"
#include "writers/structure/LammpsDataWriter.hpp"
#include "writers/structure/LammpsDumpWriter.hpp"

#include <gtest/gtest.h>

#include <array>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

using namespace correlation;
using namespace correlation::core;

namespace {

math::Vector3<real_t> vec3r(double val_x, double val_y, double val_z) {
  return {static_cast<real_t>(val_x), static_cast<real_t>(val_y), static_cast<real_t>(val_z)};
}

[[nodiscard]] std::filesystem::path uniqueTempPath(const std::string &suffix) {
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  return std::filesystem::temp_directory_path() /
         ("correlation_m4_" + std::to_string(stamp) + suffix);
}

void writeFortranRecord(std::ofstream &out, const void *data, std::uint32_t byte_len) {
  out.write(reinterpret_cast<const char *>(&byte_len), sizeof(byte_len));
  if (byte_len > 0U) {
    out.write(reinterpret_cast<const char *>(data), static_cast<std::streamsize>(byte_len));
  }
  out.write(reinterpret_cast<const char *>(&byte_len), sizeof(byte_len));
}

void writeMinimalDcdFile(const std::filesystem::path &path) {
  std::ofstream out(path, std::ios::binary | std::ios::trunc);
  std::array<char, 84> hdr{};
  std::memcpy(hdr.data(), "CORD", 4U);
  const std::uint32_t n_frames = 2U;
  const std::uint32_t has_cell = 1U;
  std::memcpy(hdr.data() + 4U, &n_frames, 4U);
  std::memcpy(hdr.data() + 44U, &has_cell, 4U);
  writeFortranRecord(out, hdr.data(), static_cast<std::uint32_t>(hdr.size()));

  const std::uint32_t n_title = 0U;
  writeFortranRecord(out, &n_title, 4U);
  const std::uint32_t n_atoms = 2U;
  writeFortranRecord(out, &n_atoms, 4U);

  for (int frame = 0; frame < 2; ++frame) {
    const std::array<double, 6> cell_blk{12.0, 90.0, 12.0, 90.0, 90.0, 12.0};
    writeFortranRecord(out, cell_blk.data(), static_cast<std::uint32_t>(sizeof(cell_blk)));
    const std::array<float, 2> x_coords{1.0F + static_cast<float>(frame), 4.0F};
    const std::array<float, 2> y_coords{2.0F, 5.0F};
    const std::array<float, 2> z_coords{3.0F, 6.0F};
    writeFortranRecord(out, x_coords.data(), static_cast<std::uint32_t>(sizeof(x_coords)));
    writeFortranRecord(out, y_coords.data(), static_cast<std::uint32_t>(sizeof(y_coords)));
    writeFortranRecord(out, z_coords.data(), static_cast<std::uint32_t>(sizeof(z_coords)));
  }
}

[[nodiscard]] std::string readWholeFile(const std::filesystem::path &path) {
  const std::ifstream input(path);
  std::ostringstream buf;
  buf << input.rdbuf();
  return buf.str();
}

} // namespace

TEST(M4IoExportersTests, LammpsDataRoundTripPreservesBoxSpeciesChargesAndVelocities) {
  Cell cell(vec3r(10.0, 0.0, 0.0), vec3r(0.0, 11.0, 0.0), vec3r(0.0, 0.0, 12.0));
  cell.addAtom("Cu", vec3r(1.5, 2.5, 3.5));
  cell.addAtom("O", vec3r(5.0, 6.0, 7.0));
  cell.setAtomVelocity(0U, vec3r(0.1, -0.2, 0.3));
  cell.setAtomVelocity(1U, vec3r(-0.4, 0.5, -0.6));
  auto &q_col = cell.properties().addColumn("charge", PropertyType::Float32, 2U);
  q_col.asFloat32()[0] = 0.75F;
  q_col.asFloat32()[1] = -0.75F;

  const auto path = uniqueTempPath(".data");
  const writers::structure::LammpsDataWriter writer;
  writer.write(path.string(), cell);

  readers::LammpsDataReader reader;
  const Cell loaded = reader.readStructure(path.string());
  std::filesystem::remove(path);

  ASSERT_EQ(loaded.atomCount(), 2U);
  EXPECT_EQ(loaded.atoms()[0].element().symbol, "Cu");
  EXPECT_EQ(loaded.atoms()[1].element().symbol, "O");
  EXPECT_NEAR(static_cast<double>(loaded.atoms()[0].position().x()), 1.5, 1e-4);
  EXPECT_NEAR(static_cast<double>(loaded.atomVelocity(0U).x()), 0.1, 1e-4);
  ASSERT_TRUE(loaded.properties().contains("charge"));
  EXPECT_NEAR(loaded.properties().find("charge")->asFloat32()[0], 0.75F, 1e-4F);
}

TEST(M4IoExportersTests, DcdReaderLoadsBinaryMultiFrameTrajectory) {
  const auto path = uniqueTempPath(".dcd");
  writeMinimalDcdFile(path);

  readers::DcdReader reader;
  const Trajectory traj = reader.readTrajectory(path.string());
  std::filesystem::remove(path);

  ASSERT_EQ(traj.getFrameCount(), 2U);
  EXPECT_EQ(traj.getFrames()[0].atomCount(), 2U);
  EXPECT_NEAR(static_cast<double>(traj.getFrames()[0].atoms()[0].position().x()), 1.0, 1e-4);
  EXPECT_NEAR(static_cast<double>(traj.getFrames()[1].atoms()[0].position().x()), 2.0, 1e-4);
  EXPECT_NEAR(static_cast<double>(traj.getFrames()[0].latticeParameters()[0]), 12.0, 1e-3);
}

TEST(M4IoExportersTests, LammpsDumpAndExtXyzSerializePropertyTableColumns) {
  Cell cell(vec3r(10.0, 0.0, 0.0), vec3r(0.0, 10.0, 0.0), vec3r(0.0, 0.0, 10.0));
  cell.addAtom("Si", vec3r(1.0, 2.0, 3.0));
  cell.addAtom("O", vec3r(4.0, 5.0, 6.0));
  auto &csp = cell.properties().addColumn("csp", PropertyType::Float32, 2U);
  csp.asFloat32()[0] = 0.25F;
  csp.asFloat32()[1] = 4.50F;

  const auto dump_path = uniqueTempPath(".dump");
  const auto xyz_path = uniqueTempPath(".extxyz");
  const writers::structure::LammpsDumpWriter dump_writer;
  const writers::structure::ExtXyzWriter xyz_writer;
  dump_writer.write(dump_path.string(), cell);
  xyz_writer.write(xyz_path.string(), cell);

  const std::string dump_txt = readWholeFile(dump_path);
  const std::string xyz_txt = readWholeFile(xyz_path);
  std::filesystem::remove(dump_path);
  std::filesystem::remove(xyz_path);

  EXPECT_NE(dump_txt.find("ITEM: ATOMS id type element x y z csp"), std::string::npos);
  EXPECT_NE(xyz_txt.find("Properties=species:S:1:pos:R:3:csp:R:1"), std::string::npos);
}

TEST(M4IoExportersTests, MeshExporterWritesValidVtkObjAndGltfFiles) {
  render3d::MeshInstance mesh;
  mesh.name = "test_tri";
  mesh.vertices = {
      {.position = {0.0F, 0.0F, 0.0F}, .normal = {0.0F, 0.0F, 1.0F}},
      {.position = {1.0F, 0.0F, 0.0F}, .normal = {0.0F, 0.0F, 1.0F}},
      {.position = {0.0F, 1.0F, 0.0F}, .normal = {0.0F, 0.0F, 1.0F}},
  };
  mesh.indices = {0U, 1U, 2U};

  const std::vector<render3d::ArrowInstance> arrows{
      {.origin = {0.0F, 0.0F, 0.0F}, .vector = {0.0F, 0.0F, 5.0F}, .shaft_radius = 0.35F},
  };

  const auto vtk_mesh_path = uniqueTempPath("_mesh.vtk");
  const auto vtk_line_path = uniqueTempPath("_lines.vtk");
  const auto obj_path = uniqueTempPath(".obj");
  const auto gltf_path = uniqueTempPath(".gltf");

  ASSERT_TRUE(writers::MeshExporter::writeVtkMesh(vtk_mesh_path, mesh).has_value());
  ASSERT_TRUE(writers::MeshExporter::writeVtkLines(vtk_line_path, arrows).has_value());
  ASSERT_TRUE(writers::MeshExporter::writeObjMesh(obj_path, mesh).has_value());
  ASSERT_TRUE(writers::MeshExporter::writeGltfMesh(gltf_path, mesh).has_value());

  EXPECT_NE(readWholeFile(vtk_mesh_path).find("POLYGONS 1 4"), std::string::npos);
  EXPECT_NE(readWholeFile(vtk_line_path).find("LINES 1 3"), std::string::npos);
  EXPECT_NE(readWholeFile(obj_path).find("f 1//1 2//2 3//3"), std::string::npos);
  EXPECT_NE(readWholeFile(gltf_path).find("\"version\": \"2.0\""), std::string::npos);

  std::filesystem::remove(vtk_mesh_path);
  std::filesystem::remove(vtk_line_path);
  std::filesystem::remove(obj_path);
  std::filesystem::remove(gltf_path);
}
