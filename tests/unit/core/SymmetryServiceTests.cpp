/**
 * @file SymmetryServiceTests.cpp
 * @brief Unit tests for SymmetryService (space groups, standardization, Niggli, k-mesh).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/symmetry/SymmetryService.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <numeric>

namespace correlation::core::symmetry {

namespace {

Cell makeDiamondSilicon(double a = 5.431) {
  Cell cell({static_cast<real_t>(a), static_cast<real_t>(a), static_cast<real_t>(a),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr double kFrac[8][3] = {
      {0.0, 0.0, 0.0},   {0.0, 0.5, 0.5},   {0.5, 0.0, 0.5},   {0.5, 0.5, 0.0},
      {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75}, {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25},
  };
  for (const auto &f : kFrac) {
    cell.addAtom("Si", cell.latticeVectors() *
                           math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                 static_cast<real_t>(f[1]),
                                                 static_cast<real_t>(f[2])});
  }
  return cell;
}

Cell makeRocksaltMgO(double a = 4.212) {
  Cell cell({static_cast<real_t>(a), static_cast<real_t>(a), static_cast<real_t>(a),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr double kMg[4][3] = {{0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  constexpr double kO[4][3] = {{0.5, 0.5, 0.5}, {0.5, 0.0, 0.0}, {0.0, 0.5, 0.0}, {0.0, 0.0, 0.5}};
  for (const auto &f : kMg) {
    cell.addAtom("Mg", cell.latticeVectors() *
                           math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                 static_cast<real_t>(f[1]),
                                                 static_cast<real_t>(f[2])});
  }
  for (const auto &f : kO) {
    cell.addAtom("O", cell.latticeVectors() *
                          math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                static_cast<real_t>(f[1]),
                                                static_cast<real_t>(f[2])});
  }
  return cell;
}

Cell makeZincblendeGaAs(double a = 5.653) {
  Cell cell({static_cast<real_t>(a), static_cast<real_t>(a), static_cast<real_t>(a),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr double kGa[4][3] = {{0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  constexpr double kAs[4][3] = {
      {0.25, 0.25, 0.25}, {0.25, 0.75, 0.75}, {0.75, 0.25, 0.75}, {0.75, 0.75, 0.25}};
  for (const auto &f : kGa) {
    cell.addAtom("Ga", cell.latticeVectors() *
                           math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                 static_cast<real_t>(f[1]),
                                                 static_cast<real_t>(f[2])});
  }
  for (const auto &f : kAs) {
    cell.addAtom("As", cell.latticeVectors() *
                           math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                 static_cast<real_t>(f[1]),
                                                 static_cast<real_t>(f[2])});
  }
  return cell;
}

Cell makeFccMetal(const std::string &symbol, double a) {
  Cell cell({static_cast<real_t>(a), static_cast<real_t>(a), static_cast<real_t>(a),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr double kFrac[4][3] = {
      {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  for (const auto &f : kFrac) {
    cell.addAtom(symbol, cell.latticeVectors() *
                             math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                   static_cast<real_t>(f[1]),
                                                   static_cast<real_t>(f[2])});
  }
  return cell;
}

Cell makeRhombohedralBismuth() {
  constexpr real_t kA = static_cast<real_t>(4.7458);
  constexpr real_t kAlpha = static_cast<real_t>(57.23);
  constexpr real_t kU = static_cast<real_t>(0.2339);
  Cell cell({kA, kA, kA, kAlpha, kAlpha, kAlpha});
  cell.addAtom("Bi", cell.latticeVectors() * math::Vector3<real_t>{kU, kU, kU});
  cell.addAtom("Bi", cell.latticeVectors() *
                         math::Vector3<real_t>{static_cast<real_t>(1.0) - kU,
                                               static_cast<real_t>(1.0) - kU,
                                               static_cast<real_t>(1.0) - kU});
  return cell;
}

} // namespace

TEST(SymmetryServiceTests, DiamondSiliconIsFd3m) {
  const Cell si = makeDiamondSilicon();
  const auto res = SymmetryService::analyze(si, 1e-4);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->spacegroup_number, 227);
  EXPECT_EQ(res->international_symbol, "Fd-3m");
  EXPECT_EQ(res->crystal_system, CrystalSystem::Cubic);
  EXPECT_EQ(res->bravais_lattice, BravaisLattice::CubicF);
  EXPECT_EQ(res->operations.size(), 192U);
  ASSERT_EQ(res->wyckoffs.size(), 8U);
  EXPECT_EQ(res->wyckoffs[0], "a");

  const auto prim = SymmetryService::findPrimitive(si, 1e-4);
  ASSERT_TRUE(prim.has_value()) << prim.error();
  EXPECT_EQ(prim->atomCount(), 2U);
  EXPECT_NEAR(static_cast<double>(prim->volume()), static_cast<double>(si.volume()) / 4.0, 1e-2);
}

TEST(SymmetryServiceTests, ReferenceCrystalsMatchSpaceGroups) {
  const auto mgo = SymmetryService::analyze(makeRocksaltMgO(), 1e-4);
  ASSERT_TRUE(mgo.has_value()) << mgo.error();
  EXPECT_EQ(mgo->spacegroup_number, 225);
  EXPECT_EQ(mgo->international_symbol, "Fm-3m");

  const auto gaas = SymmetryService::analyze(makeZincblendeGaAs(), 1e-4);
  ASSERT_TRUE(gaas.has_value()) << gaas.error();
  EXPECT_EQ(gaas->spacegroup_number, 216);
  EXPECT_EQ(gaas->international_symbol, "F-43m");

  const auto al = SymmetryService::analyze(makeFccMetal("Al", 4.0495), 1e-4);
  ASSERT_TRUE(al.has_value()) << al.error();
  EXPECT_EQ(al->spacegroup_number, 225);

  const auto cu = SymmetryService::analyze(makeFccMetal("Cu", 3.6149), 1e-4);
  ASSERT_TRUE(cu.has_value()) << cu.error();
  EXPECT_EQ(cu->spacegroup_number, 225);

  const auto bi = SymmetryService::analyze(makeRhombohedralBismuth(), 1e-3);
  ASSERT_TRUE(bi.has_value()) << bi.error();
  EXPECT_EQ(bi->spacegroup_number, 166);
  EXPECT_EQ(bi->international_symbol, "R-3m");
  EXPECT_EQ(bi->crystal_system, CrystalSystem::Trigonal);
  EXPECT_EQ(bi->bravais_lattice, BravaisLattice::RhombohedralR);
}

TEST(SymmetryServiceTests, NiggliReducePreservesVolumeAndAtomCount) {
  const math::Vector3<real_t> a{static_cast<real_t>(4.0), static_cast<real_t>(0.0),
                                static_cast<real_t>(0.0)};
  const math::Vector3<real_t> b{static_cast<real_t>(8.0), static_cast<real_t>(4.0),
                                static_cast<real_t>(0.0)};
  const math::Vector3<real_t> c{static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                                static_cast<real_t>(4.0)};
  Cell sheared(a, b, c);
  sheared.addAtom("Cu", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                         static_cast<real_t>(0.0)});

  const auto reduced = SymmetryService::niggliReduce(sheared, 1e-4);
  ASSERT_TRUE(reduced.has_value()) << reduced.error();
  EXPECT_EQ(reduced->atomCount(), 1U);
  EXPECT_NEAR(static_cast<double>(reduced->volume()), static_cast<double>(sheared.volume()), 1e-3);
  EXPECT_NEAR(static_cast<double>(reduced->latticeParameters()[1]), 4.0, 1e-3);
}

TEST(SymmetryServiceTests, IrreducibleKMeshWeightsSumToOne) {
  const auto prim_si = SymmetryService::findPrimitive(makeDiamondSilicon(), 1e-4);
  ASSERT_TRUE(prim_si.has_value()) << prim_si.error();

  const auto kmesh = SymmetryService::getIrreducibleKMesh(*prim_si, {4, 4, 4}, {0, 0, 0}, true, 1e-4);
  ASSERT_TRUE(kmesh.has_value()) << kmesh.error();
  EXPECT_EQ(kmesh->total_grid_points, 64);
  EXPECT_EQ(kmesh->kpoints.size(), 8U);

  const double weight_sum = std::accumulate(kmesh->weights.begin(), kmesh->weights.end(), 0.0);
  const int mult_sum =
      std::accumulate(kmesh->multiplicities.begin(), kmesh->multiplicities.end(), 0);
  EXPECT_NEAR(weight_sum, 1.0, 1e-12);
  EXPECT_EQ(mult_sum, 64);
}

TEST(SymmetryServiceTests, RejectsEmptyCellAndInvalidMesh) {
  Cell empty;
  EXPECT_FALSE(SymmetryService::analyze(empty).has_value());
  EXPECT_FALSE(SymmetryService::getIrreducibleKMesh(makeDiamondSilicon(), {0, 4, 4}).has_value());
}

} // namespace correlation::core::symmetry
