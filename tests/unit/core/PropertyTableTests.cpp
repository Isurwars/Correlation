/**
 * @file PropertyTableTests.cpp
 * @brief Unit tests for cache-aligned SoA PropertyTable, Cell integration, Scene3D coloring, and
 * CSV export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "core/PropertyTable.hpp"
#include "plotters/ColormapService.hpp"
#include "render3d/Scene3D.hpp"
#include "writers/CSVWriter.hpp"

#include <gtest/gtest.h>

#include <cstdint>
#include <sstream>

using namespace correlation::core;
using namespace correlation::math;
using namespace correlation::plotters;
using namespace correlation::render3d;

TEST(PropertyTableTests, EmptyTableHasZeroColumnsAndRows) {
  const PropertyTable table;
  EXPECT_TRUE(table.empty());
  EXPECT_EQ(table.columnCount(), 0U);
  EXPECT_EQ(table.rowCount(), 0U);
  EXPECT_FALSE(table.contains("csp"));
  EXPECT_EQ(table.find("csp"), nullptr);
}

TEST(PropertyTableTests, ColumnsAre64ByteAlignedAndTyped) {
  PropertyTable table;
  auto &csp = table.addColumn("csp", PropertyType::Float32, 16U, {}, "A^2");
  auto &strain = table.addColumn("strain", PropertyType::SymTensor6f, 16U);
  auto &struct_id = table.addColumn("structure_type", PropertyType::UInt8, 16U);
  auto &grain_id = table.addColumn("grain_id", PropertyType::Int32, 16U);
  auto &energy = table.addColumn("energy", PropertyType::Float64, 16U, {}, "eV");

  EXPECT_EQ(reinterpret_cast<std::uintptr_t>(csp.asFloat32().data()) % 64U, 0U);
  EXPECT_EQ(reinterpret_cast<std::uintptr_t>(strain.asFloat32().data()) % 64U, 0U);
  EXPECT_EQ(reinterpret_cast<std::uintptr_t>(struct_id.asUInt8().data()) % 64U, 0U);
  EXPECT_EQ(reinterpret_cast<std::uintptr_t>(grain_id.asInt32().data()) % 64U, 0U);
  EXPECT_EQ(reinterpret_cast<std::uintptr_t>(energy.asFloat64().data()) % 64U, 0U);

  EXPECT_EQ(strain.componentCount(), 6U);
  EXPECT_EQ(strain.componentNames().size(), 6U);
  EXPECT_EQ(strain.componentNames()[0], "xx");
  EXPECT_EQ(csp.unit(), "A^2");
  EXPECT_THROW((void)csp.asInt32(), std::invalid_argument);
  EXPECT_FALSE(csp.tryAs<std::int32_t>().has_value());
  EXPECT_TRUE(csp.tryAs<float>().has_value());
}

TEST(PropertyTableTests, ExtractScalarValuesHandlesNormsAndComponents) {
  PropertyTable table;
  auto &disp = table.addColumn("displacement", PropertyType::Vec3f, 2U);
  const auto span = disp.asFloat32();
  span[0] = 3.0F;
  span[1] = 4.0F;
  span[2] = 0.0F;
  span[3] = 0.0F;
  span[4] = 0.0F;
  span[5] = 2.5F;

  std::vector<float> norms;
  disp.extractScalarValues(norms, -1);
  ASSERT_EQ(norms.size(), 2U);
  EXPECT_NEAR(norms[0], 5.0F, 1e-5F);
  EXPECT_NEAR(norms[1], 2.5F, 1e-5F);

  std::vector<float> y_comp;
  disp.extractScalarValues(y_comp, 1);
  ASSERT_EQ(y_comp.size(), 2U);
  EXPECT_FLOAT_EQ(y_comp[0], 4.0F);
  EXPECT_FLOAT_EQ(y_comp[1], 0.0F);

  EXPECT_THROW(disp.extractScalarValues(y_comp, 3), std::out_of_range);
}

TEST(PropertyTableTests, DeepCopyAndRemovalPreserveIntegrity) {
  PropertyTable original;
  auto &col = original.addColumn("q6", PropertyType::Float32, 4U);
  col.asFloat32()[2] = 0.575F;

  PropertyTable copy = original;
  copy.at("q6").asFloat32()[2] = 0.123F;
  EXPECT_FLOAT_EQ(original.at("q6").asFloat32()[2], 0.575F);
  EXPECT_FLOAT_EQ(copy.at("q6").asFloat32()[2], 0.123F);

  EXPECT_TRUE(copy.remove("q6"));
  EXPECT_FALSE(copy.remove("q6"));
  EXPECT_TRUE(copy.empty());
}

TEST(PropertyTableTests, CellReplicatePreservesAndTilesProperties) {
  Cell cell(Vector3<correlation::real_t>(4.0, 0.0, 0.0),
            Vector3<correlation::real_t>(0.0, 4.0, 0.0),
            Vector3<correlation::real_t>(0.0, 0.0, 4.0));
  cell.addAtom("Cu", {0.0, 0.0, 0.0});
  cell.addAtom("Cu", {2.0, 2.0, 2.0});

  EXPECT_FALSE(cell.hasProperties());
  auto &col = cell.properties().addColumn("csp", PropertyType::Float32, 2U);
  col.asFloat32()[0] = 0.1F;
  col.asFloat32()[1] = 4.2F;
  EXPECT_TRUE(cell.hasProperties());

  const Cell supercell = cell.replicate(2, 1, 1);
  ASSERT_EQ(supercell.atomCount(), 4U);
  ASSERT_TRUE(supercell.properties().contains("csp"));
  const auto vals = supercell.properties().at("csp").asFloat32();
  ASSERT_EQ(vals.size(), 4U);
  EXPECT_FLOAT_EQ(vals[0], 0.1F);
  EXPECT_FLOAT_EQ(vals[1], 4.2F);
  EXPECT_FLOAT_EQ(vals[2], 0.1F);
  EXPECT_FLOAT_EQ(vals[3], 4.2F);
}

TEST(PropertyTableTests, Scene3DApplyPropertyColoringMapsEndpoints) {
  Cell cell(Vector3<correlation::real_t>(10.0, 0.0, 0.0),
            Vector3<correlation::real_t>(0.0, 10.0, 0.0),
            Vector3<correlation::real_t>(0.0, 0.0, 10.0));
  cell.addAtom("Si", {1.0, 1.0, 1.0});
  cell.addAtom("Si", {5.0, 5.0, 5.0});

  auto &col = cell.properties().addColumn("strain_vm", PropertyType::Float32, 2U);
  col.asFloat32()[0] = 0.0F;
  col.asFloat32()[1] = 1.0F;

  const auto scene = Scene3D::fromCell(cell, 1.05, false, false);
  const auto lut = ColormapService::getLut(ColormapType::Viridis);
  scene->applyPropertyColoring(col, lut, {.min_val = 0.0F, .max_val = 1.0F});

  EXPECT_EQ(scene->atoms()[0].color.r, lut[0].r);
  EXPECT_EQ(scene->atoms()[0].color.g, lut[0].g);
  EXPECT_EQ(scene->atoms()[1].color.r, lut[255].r);
  EXPECT_EQ(scene->atoms()[1].color.b, lut[255].b);
}

TEST(PropertyTableTests, CsvWriterExportsPerAtomProperties) {
  Cell cell(Vector3<correlation::real_t>(5.0, 0.0, 0.0),
            Vector3<correlation::real_t>(0.0, 5.0, 0.0),
            Vector3<correlation::real_t>(0.0, 0.0, 5.0));
  cell.addAtom("Fe", {1.0, 2.0, 3.0});
  auto &csp = cell.properties().addColumn("csp", PropertyType::Float32, 1U);
  csp.asFloat32()[0] = 1.5F;
  auto &vec = cell.properties().addColumn("disp", PropertyType::Vec3f, 1U);
  vec.asFloat32()[0] = 0.1F;
  vec.asFloat32()[1] = 0.2F;
  vec.asFloat32()[2] = 0.3F;

  std::ostringstream oss;
  correlation::writers::CSVWriter::writePropertiesToStream(oss, cell);
  const std::string csv = oss.str();

  EXPECT_NE(csv.find("atom_id,element,x,y,z,csp,disp.x,disp.y,disp.z\n"), std::string::npos);
  EXPECT_NE(csv.find("0,Fe,1.000000,2.000000,3.000000,1.5,0.1,0.2,0.3\n"), std::string::npos);
}
