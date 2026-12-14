/**
 * @file Scene3DTests.cpp
 * @brief Unit tests for Scene3D geometry extraction, unit cell wireframe, and CPK coloring.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "render3d/Camera3D.hpp"
#include "render3d/ElementColors.hpp"
#include "render3d/PolyhedraBuilder.hpp"
#include "render3d/Scene3D.hpp"
#include "render3d/cpu/SoftwareFramebuffer.hpp"
#include "render3d/cpu/SoftwareRasterizer.hpp"
#include <gtest/gtest.h>

namespace correlation::render3d {

using correlation::real_t;

TEST(Scene3DTests, ElementColoringPalette) {
  // Hydrogen (Z = 1) - ASE/Jmol white
  const auto c_h = getElementColor(1);
  EXPECT_EQ(c_h.r, 255);
  EXPECT_EQ(c_h.g, 255);
  EXPECT_EQ(c_h.b, 255);

  // Carbon (Z = 6) - ASE/Jmol gray (#909090)
  const auto c_c = getElementColor("C");
  EXPECT_EQ(c_c.r, 144);
  EXPECT_EQ(c_c.g, 144);
  EXPECT_EQ(c_c.b, 144);

  // Oxygen (Z = 8) - ASE/Jmol red
  const auto c_o = getElementColor("O");
  EXPECT_EQ(c_o.r, 255);
  EXPECT_EQ(c_o.g, 13);
  EXPECT_EQ(c_o.b, 13);

  // Gold (Z = 79)
  const auto c_au = getElementColor("Au");
  EXPECT_EQ(c_au.r, 255);
  EXPECT_EQ(c_au.g, 209);
  EXPECT_EQ(c_au.b, 35);

  // Superheavy: Oganesson (Z = 118)
  const auto c_og = getElementColor("Og");
  EXPECT_EQ(c_og.r, 252);
  EXPECT_EQ(c_og.g, 0);
  EXPECT_EQ(c_og.b, 0);
  EXPECT_EQ(c_og, getElementColor(118));

  // Symbol to atomic number mapping
  EXPECT_EQ(getAtomicNumber("H"), 1);
  EXPECT_EQ(getAtomicNumber("C"), 6);
  EXPECT_EQ(getAtomicNumber("Og"), 118);
  EXPECT_EQ(getAtomicNumber("UnknownX"), 0);

  // Out-of-bounds and unknown fallback (Deep Pink #FF1493)
  const auto c_unknown = getElementColor("UnknownX");
  EXPECT_EQ(c_unknown.r, 255);
  EXPECT_EQ(c_unknown.g, 20);
  EXPECT_EQ(c_unknown.b, 147);

  const auto c_zero = getElementColor(0);
  EXPECT_EQ(c_zero, c_unknown);

  const auto c_oob = getElementColor(119);
  EXPECT_EQ(c_oob, c_unknown);

  const float r_c = getElementDisplayRadius("C");
  EXPECT_GT(r_c, 0.1F);
  EXPECT_LT(r_c, 2.0F);

  // Numeric LAMMPS type strings ("1".."4") receive distinct categorical colors
  const auto c_t1 = getElementColor("1");
  const auto c_t2 = getElementColor("2");
  const auto c_t3 = getElementColor("3");
  const auto c_t4 = getElementColor("4");
  EXPECT_NE(c_t1, c_unknown);
  EXPECT_NE(c_t1, c_t2);
  EXPECT_NE(c_t2, c_t3);
  EXPECT_NE(c_t3, c_t4);
}

TEST(Scene3DTests, EmptySceneBounds) {
  Scene3D scene;
  scene.updateBounds();
  EXPECT_LE(scene.boundsMin().x(), scene.boundsMax().x());
  EXPECT_LE(scene.boundsMin().y(), scene.boundsMax().y());
  EXPECT_LE(scene.boundsMin().z(), scene.boundsMax().z());
}

TEST(Scene3DTests, BuildSceneFromCell) {
  core::Cell cell;
  const math::Matrix3<real_t> lattice(math::Vector3<real_t>(10.0, 0.0, 0.0),
                                      math::Vector3<real_t>(0.0, 10.0, 0.0),
                                      math::Vector3<real_t>(0.0, 0.0, 10.0));
  cell.updateLattice(lattice);

  cell.addAtom("C", math::Vector3<real_t>(5.0, 5.0, 5.0));
  cell.addAtom("H",
               math::Vector3<real_t>(5.0, 5.0, static_cast<real_t>(6.09))); // 1.09 A bond distance

  const auto scene = Scene3D::fromCell(cell, 1.2, true);
  ASSERT_NE(scene, nullptr);

  // Validate atoms
  EXPECT_EQ(scene->atoms().size(), 2);
  EXPECT_EQ(scene->atoms()[0].color, getElementColor("C"));
  EXPECT_EQ(scene->atoms()[1].color, getElementColor("H"));

  // Validate unit cell wireframe (12 edges)
  EXPECT_EQ(scene->unitCellLines().size(), 12);

  // Validate C-H bond was generated
  EXPECT_EQ(scene->bonds().size(), 1);

  // Validate bounds enclose both unit cell and atoms
  EXPECT_LE(scene->boundsMin().x(), 0.0F);
  EXPECT_GE(scene->boundsMax().x(), 10.0F);
}

TEST(Scene3DTests, BuildSceneInCellFoldAtoms) {
  core::Cell cell;
  const math::Matrix3<real_t> lattice(math::Vector3<real_t>(10.0, 0.0, 0.0),
                                      math::Vector3<real_t>(0.0, 10.0, 0.0),
                                      math::Vector3<real_t>(0.0, 0.0, 10.0));
  cell.updateLattice(lattice);

  // Add atom outside unit cell
  cell.addAtom("C", math::Vector3<real_t>(12.5, -2.5, 23.5));

  // In Standard mode (in_cell = false), coordinates remain unwrapped
  const auto standard_scene = Scene3D::fromCell(cell, 1.2, false, false);
  ASSERT_NE(standard_scene, nullptr);
  EXPECT_FLOAT_EQ(standard_scene->atoms()[0].position.x(), 12.5F);
  EXPECT_FLOAT_EQ(standard_scene->atoms()[0].position.y(), -2.5F);
  EXPECT_FLOAT_EQ(standard_scene->atoms()[0].position.z(), 23.5F);

  // In In-Cell mode (in_cell = true), coordinates are folded into [0, 10)
  const auto in_cell_scene = Scene3D::fromCell(cell, 1.2, false, true);
  ASSERT_NE(in_cell_scene, nullptr);
  EXPECT_NEAR(in_cell_scene->atoms()[0].position.x(), 2.5F, 1e-4F);
  EXPECT_NEAR(in_cell_scene->atoms()[0].position.y(), 7.5F, 1e-4F);
  EXPECT_NEAR(in_cell_scene->atoms()[0].position.z(), 3.5F, 1e-4F);
}

TEST(Scene3DTests, BuildSceneInCellPeriodicBondsAndClipping) {
  core::Cell cell;
  const math::Matrix3<real_t> lattice(math::Vector3<real_t>(10.0, 0.0, 0.0),
                                      math::Vector3<real_t>(0.0, 10.0, 0.0),
                                      math::Vector3<real_t>(0.0, 0.0, 10.0));
  cell.updateLattice(lattice);

  // Two C atoms near opposite x faces: x=0.5 and x=9.5.
  // Direct Euclidean distance is 9.0 A (no bond without PBC).
  // Under PBC, distance is 1.0 A (well within covalent bond cutoff).
  cell.addAtom("C", math::Vector3<real_t>(0.5, 5.0, 5.0));
  cell.addAtom("C", math::Vector3<real_t>(9.5, 5.0, 5.0));

  // Standard mode: no bond
  const auto standard_scene = Scene3D::fromCell(cell, 1.2, true, false);
  ASSERT_NE(standard_scene, nullptr);
  EXPECT_EQ(standard_scene->bonds().size(), 0);

  // In-Cell mode: bond crosses x=0 and x=10 boundary faces, resulting in 2 boundary stubs
  const auto in_cell_scene = Scene3D::fromCell(cell, 1.2, true, true);
  ASSERT_NE(in_cell_scene, nullptr);
  EXPECT_EQ(in_cell_scene->bonds().size(), 2);

  // Verify stub 1 goes from x=0.5 to x=0.0
  const auto &bond_stub1 = in_cell_scene->bonds()[0];
  EXPECT_NEAR(bond_stub1.start.x(), 0.5F, 1e-4F);
  EXPECT_NEAR(bond_stub1.end.x(), 0.0F, 1e-4F);

  // Verify stub 2 goes from x=9.5 to x=10.0
  const auto &bond_stub2 = in_cell_scene->bonds()[1];
  EXPECT_NEAR(bond_stub2.start.x(), 9.5F, 1e-4F);
  EXPECT_NEAR(bond_stub2.end.x(), 10.0F, 1e-4F);
}

TEST(Scene3DTests, SetAtomScaleUpdatesRadiiAndClamps) {
  core::Cell cell;
  cell.addAtom("C", math::Vector3<real_t>(1.0, 2.0, 3.0));

  const auto scene = Scene3D::fromCell(cell, 1.15, false, false);
  ASSERT_NE(scene, nullptr);
  ASSERT_EQ(scene->atoms().size(), 1UL);
  EXPECT_FLOAT_EQ(scene->atomScale(), 0.35F);

  const float cov_r = scene->atoms()[0].covalent_radius;
  EXPECT_NEAR(scene->atoms()[0].radius, cov_r * 0.35F, 1e-5F);

  scene->setAtomScale(0.85F);
  EXPECT_FLOAT_EQ(scene->atomScale(), 0.85F);
  EXPECT_NEAR(scene->atoms()[0].radius, cov_r * 0.85F, 1e-5F);

  // Clamp upper bound to 2.0F and lower bound to 0.05F
  scene->setAtomScale(5.0F);
  EXPECT_FLOAT_EQ(scene->atomScale(), 2.0F);
  scene->setAtomScale(0.01F);
  EXPECT_FLOAT_EQ(scene->atomScale(), 0.05F);
}

namespace {

void verifyLicoricePresetRadii(Scene3D &scene) {
  scene.applyRepresentationPreset(RepresentationPreset::Licorice);
  EXPECT_FLOAT_EQ(scene.atoms()[0].radius, 0.16F);
  EXPECT_FLOAT_EQ(scene.bondRadius(), 0.16F);
  if (!scene.bonds().empty()) {
    EXPECT_FLOAT_EQ(scene.bonds()[0].radius, 0.16F);
  }
}

} // namespace

TEST(Scene3DTests, RepresentationPresetsUpdateRadii) {
  core::Cell cell;
  cell.addAtom("Si", math::Vector3<real_t>(0.0F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(1.6F, 0.0F, 0.0F));
  const auto scene = Scene3D::fromCell(cell, 1.15, true, false);
  ASSERT_NE(scene, nullptr);

  scene->applyRepresentationPreset(RepresentationPreset::SpaceFilling);
  EXPECT_FLOAT_EQ(scene->atomScale(), 1.0F);

  verifyLicoricePresetRadii(*scene);

  scene->applyRepresentationPreset(RepresentationPreset::Polyhedra);
  EXPECT_FLOAT_EQ(scene->bondRadius(), 0.10F);

  scene->applyRepresentationPreset(RepresentationPreset::BallAndStick);
  EXPECT_FLOAT_EQ(scene->atomScale(), 0.35F);
  EXPECT_FLOAT_EQ(scene->bondRadius(), 0.12F);
}

TEST(Scene3DTests, BiColoredHalfBondsMatchAtomColorsAndBondRadius) {
  core::Cell cell;
  cell.addAtom("Si", math::Vector3<real_t>(0.0F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(1.6F, 0.0F, 0.0F));
  const auto scene = Scene3D::fromCell(cell, 1.05, true, false);
  ASSERT_NE(scene, nullptr);
  ASSERT_EQ(scene->bonds().size(), 1UL);

  const auto &bond = scene->bonds()[0];
  EXPECT_FLOAT_EQ(bond.radius, 0.12F);
  EXPECT_FLOAT_EQ(bond.split_ratio, 0.5F);
  EXPECT_EQ(bond.color.r, scene->atoms()[0].color.r);
  EXPECT_EQ(bond.color.g, scene->atoms()[0].color.g);
  EXPECT_EQ(bond.color.b, scene->atoms()[0].color.b);
  EXPECT_EQ(bond.color_end.r, scene->atoms()[1].color.r);
  EXPECT_EQ(bond.color_end.g, scene->atoms()[1].color.g);
  EXPECT_EQ(bond.color_end.b, scene->atoms()[1].color.b);

  scene->setBondRadius(0.22F);
  EXPECT_FLOAT_EQ(scene->bondRadius(), 0.22F);
  EXPECT_FLOAT_EQ(scene->bonds()[0].radius, 0.22F);

  scene->setBondRadius(5.0F);
  EXPECT_FLOAT_EQ(scene->bondRadius(), 0.40F);
  scene->setBondRadius(0.001F);
  EXPECT_FLOAT_EQ(scene->bondRadius(), 0.02F);
}

TEST(Scene3DTests, BondCutoffMatrixOverridesCovalentFallback) {
  core::Cell cell;
  cell.addAtom("Si", math::Vector3<real_t>(0.0F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(1.6F, 0.0F, 0.0F));

  const auto id_si = static_cast<std::size_t>(cell.atoms()[0].element().id.value);
  const auto id_o = static_cast<std::size_t>(cell.atoms()[1].element().id.value);
  const std::size_t mat_dim = std::max(id_si, id_o) + 1;

  // Tight matrix excluding 1.6 A Si-O bond
  analysis::BondCutoffMatrix tight_cutoffs(
      mat_dim, std::vector<analysis::BondCutoffRange>(mat_dim, {.min_sq = 0.0, .max_sq = 0.0}));
  tight_cutoffs[id_si][id_o] = {.min_sq = static_cast<real_t>(0.25),
                                .max_sq = static_cast<real_t>(1.4 * 1.4)};
  tight_cutoffs[id_o][id_si] = tight_cutoffs[id_si][id_o];

  const auto scene_none = Scene3D::fromCell(cell, 1.05, true, false, &tight_cutoffs);
  ASSERT_NE(scene_none, nullptr);
  EXPECT_TRUE(scene_none->bonds().empty());

  // Matrix allowing 1.6 A Si-O bond
  tight_cutoffs[id_si][id_o] = {.min_sq = static_cast<real_t>(0.25),
                                .max_sq = static_cast<real_t>(1.8 * 1.8)};
  tight_cutoffs[id_o][id_si] = tight_cutoffs[id_si][id_o];

  scene_none->recomputeBonds(1.05, false, &tight_cutoffs);
  EXPECT_EQ(scene_none->bonds().size(), 1UL);
}

TEST(Scene3DTests, SpatialGridBuildsBondsForLargeSystemsOver5000Atoms) {
  core::Cell cell;
  // 5,040 atoms arranged as 2,520 isolated dimers spaced 5.0 A apart
  constexpr int K_DIMERS = 2520;
  for (int idx = 0; idx < K_DIMERS; ++idx) {
    const int x_idx = idx % 30;
    const int y_idx = (idx / 30) % 12;
    const int z_idx = idx / 360;
    const auto x_base = static_cast<real_t>(x_idx) * static_cast<real_t>(5.0);
    const auto y_base = static_cast<real_t>(y_idx) * static_cast<real_t>(5.0);
    const auto z_base = static_cast<real_t>(z_idx) * static_cast<real_t>(5.0);
    cell.addAtom("C", math::Vector3<real_t>(x_base, y_base, z_base));
    cell.addAtom("C", math::Vector3<real_t>(x_base + static_cast<real_t>(1.4), y_base, z_base));
  }

  const auto scene = Scene3D::fromCell(cell, 1.05, true, false);
  ASSERT_NE(scene, nullptr);
  EXPECT_EQ(scene->atoms().size(), static_cast<std::size_t>(K_DIMERS) * 2);
  EXPECT_EQ(scene->bonds().size(), static_cast<std::size_t>(K_DIMERS));
}

TEST(Scene3DTests, PolyhedraBuilderGeneratesFourFacesForIdealTetrahedron) {
  core::Cell cell;
  cell.addAtom("Si", math::Vector3<real_t>(0.0F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(0.9F, 0.9F, 0.9F));
  cell.addAtom("O", math::Vector3<real_t>(0.9F, -0.9F, -0.9F));
  cell.addAtom("O", math::Vector3<real_t>(-0.9F, 0.9F, -0.9F));
  cell.addAtom("O", math::Vector3<real_t>(-0.9F, -0.9F, 0.9F));

  const auto scene = Scene3D::fromCell(cell, 1.25, true, false);
  ASSERT_NE(scene, nullptr);
  const auto faces = buildCoordinationPolyhedra(*scene, PolyhedraConfig{
                                                            .bond_cutoff_scale = 1.25,
                                                            .min_coordination = 4,
                                                            .max_coordination = 8,
                                                            .face_alpha = 110,
                                                        });
  // Central Si has CN=4 -> 4 triangular faces; O atoms have CN=1 -> skipped
  EXPECT_EQ(faces.size(), 4UL);
  for (const auto &face : faces) {
    EXPECT_EQ(face.color.a, 110U);
    EXPECT_NEAR(math::norm(face.normal), 1.0F, 1e-4F);
  }
}

TEST(Scene3DTests, PolyhedraBuilderGeneratesEightFacesForIdealOctahedron) {
  core::Cell cell;
  cell.addAtom("Ti", math::Vector3<real_t>(0.0F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(1.8F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(-1.8F, 0.0F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(0.0F, 1.8F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(0.0F, -1.8F, 0.0F));
  cell.addAtom("O", math::Vector3<real_t>(0.0F, 0.0F, 1.8F));
  cell.addAtom("O", math::Vector3<real_t>(0.0F, 0.0F, -1.8F));

  const auto scene = Scene3D::fromCell(cell, 1.2, true, false);
  ASSERT_NE(scene, nullptr);
  const auto faces = buildCoordinationPolyhedra(*scene, PolyhedraConfig{
                                                            .bond_cutoff_scale = 1.2,
                                                            .min_coordination = 4,
                                                            .max_coordination = 8,
                                                            .face_alpha = 110,
                                                        });
  EXPECT_EQ(faces.size(), 8UL);
}

TEST(Scene3DTests, SlicePlaneMillerIndicesAndSlabVisibility) {
  const core::Cell cubic(math::Vector3<real_t>(4.0, 0.0, 0.0), math::Vector3<real_t>(0.0, 4.0, 0.0),
                         math::Vector3<real_t>(0.0, 0.0, 4.0));
  const SlicePlaneConfig plane_111 =
      SlicePlaneConfig::fromMillerIndices({1, 1, 1}, cubic.inverseLatticeVectors(), 0.0F, 2.0F);
  const float inv_sqrt3 = 1.0F / std::sqrt(3.0F);
  EXPECT_NEAR(plane_111.normal.x(), inv_sqrt3, 1e-5F);
  EXPECT_NEAR(plane_111.normal.y(), inv_sqrt3, 1e-5F);
  EXPECT_NEAR(plane_111.normal.z(), inv_sqrt3, 1e-5F);
  EXPECT_TRUE(plane_111.isPointVisible({0.0F, 0.0F, 0.0F}));
  EXPECT_FALSE(plane_111.isPointVisible({2.0F, 2.0F, 2.0F}));

  SlicePlaneConfig inverted = plane_111;
  inverted.invert = true;
  EXPECT_FALSE(inverted.isPointVisible({0.0F, 0.0F, 0.0F}));
  EXPECT_TRUE(inverted.isPointVisible({2.0F, 2.0F, 2.0F}));
}

TEST(Scene3DTests, MeshSmoothNormalsAndArrowTessellation) {
  MeshInstance mesh;
  mesh.name = "unit_tri";
  mesh.vertices = {
      MeshVertex{.position = {0.0F, 0.0F, 0.0F}, .normal = {0.0F, 0.0F, 0.0F}},
      MeshVertex{.position = {2.0F, 0.0F, 0.0F}, .normal = {0.0F, 0.0F, 0.0F}},
      MeshVertex{.position = {0.0F, 2.0F, 0.0F}, .normal = {0.0F, 0.0F, 0.0F}},
  };
  mesh.indices = {0U, 1U, 2U};
  mesh.computeSmoothNormals();
  for (const auto &vert : mesh.vertices) {
    EXPECT_NEAR(vert.normal.z(), 1.0F, 1e-5F);
  }

  std::vector<MeshVertex> arrow_verts;
  std::vector<std::uint32_t> arrow_indices;
  const ArrowInstance arrow{.origin = {0.0F, 0.0F, 0.0F}, .vector = {0.0F, 0.0F, 3.0F}};
  tessellateArrowGlyph(arrow, arrow_verts, arrow_indices, 8U);
  EXPECT_GT(arrow_verts.size(), 16U);
  EXPECT_EQ(arrow_indices.size() % 3U, 0U);
  EXPECT_GT(arrow_indices.size(), 24U);
}

TEST(Scene3DTests, BuildArrowsFromVec3fPropertyColumn) {
  core::Cell cell;
  cell.addAtom("Cu", {0.0, 0.0, 0.0});
  cell.addAtom("Cu", {2.0, 0.0, 0.0});
  auto &disp = cell.properties().addColumn("disp", core::PropertyType::Vec3f, 2U);
  const auto span = disp.asFloat32();
  span[0] = 1.0F;
  span[1] = 0.0F;
  span[2] = 0.0F;
  // Second atom has zero displacement -> skipped
  const auto scene = Scene3D::fromCell(cell, 1.05, false, false);
  scene->buildArrowsFromProperty(disp, {.scale = 2.0F});
  ASSERT_EQ(scene->arrows().size(), 1U);
  EXPECT_FLOAT_EQ(scene->arrows()[0].vector.x(), 2.0F);
}

TEST(Scene3DTests, PropertyOverridesAndTranslucentAtomBlending) {
  core::Cell cell;
  cell.addAtom("Cu", {0.0, 0.0, 0.0}); // Back opaque red atom
  cell.addAtom("Cu", {0.0, 0.0, 2.0}); // Front 50%-transparent blue atom

  auto &col = cell.properties().addColumn("Color", core::PropertyType::Vec3f, 2U);
  const auto rgb = col.asFloat32();
  rgb[0] = 1.0F;
  rgb[1] = 0.0F;
  rgb[2] = 0.0F;
  rgb[3] = 0.0F;
  rgb[4] = 0.0F;
  rgb[5] = 1.0F;

  auto &rad = cell.properties().addColumn("Radius", core::PropertyType::Float32, 2U);
  rad.asFloat32()[0] = 1.2F;
  rad.asFloat32()[1] = 1.2F;

  auto &trans = cell.properties().addColumn("Transparency", core::PropertyType::Float32, 2U);
  trans.asFloat32()[0] = 0.0F; // opaque
  trans.asFloat32()[1] = 0.5F; // 50% translucent

  const auto scene = Scene3D::fromCell(cell, 1.05, false, false);
  scene->applyPropertyOverrides(cell);
  ASSERT_EQ(scene->atoms().size(), 2U);
  EXPECT_EQ(scene->atoms()[0].color.r, 255U);
  EXPECT_EQ(scene->atoms()[0].color.a, 255U);
  EXPECT_EQ(scene->atoms()[1].color.b, 255U);
  EXPECT_NEAR(static_cast<double>(scene->atoms()[1].color.a), 128.0, 2.0);
  EXPECT_FLOAT_EQ(scene->atoms()[0].radius, 1.2F);

  scene->addAnnotation(ViewportAnnotation{
      .kind = ViewportAnnotation::Kind::DistanceCallout,
      .world_position = {0.0F, 0.0F, 1.0F},
      .text = "2.00 A",
  });
  EXPECT_EQ(scene->annotations().size(), 1U);

  // CPU depth-sorted translucent atom blends blue over red at center pixel
  Camera3D cam;
  cam.setTarget({0.0F, 0.0F, 1.0F});
  cam.setDistance(8.0F);
  cam.setViewport(64.0F, 64.0F);

  SoftwareFramebuffer framebuffer(64U, 64U);
  RasterizerOptions opts;
  opts.background_color = {.r = 0, .g = 0, .b = 0, .a = 255};
  opts.render_wireframe = false;
  opts.render_bonds = false;
  const SoftwareRasterizer rast(opts);
  rast.render(*scene, cam, framebuffer);

  const auto *pixels = framebuffer.colorBuffer().data();
  const std::size_t center_off = ((std::size_t{32U} * std::size_t{64U}) + std::size_t{32U}) * 4U;
  // Both red (background opaque) and blue (foreground translucent) channels must be visible!
  EXPECT_GT(pixels[center_off + 0U], 30U);
  EXPECT_GT(pixels[center_off + 2U], 30U);
}

} // namespace correlation::render3d
