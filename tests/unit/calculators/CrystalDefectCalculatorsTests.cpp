/**
 * @file CrystalDefectCalculatorsTests.cpp
 * @brief Physical invariant and literature benchmark tests for CSP, Ackland-Jones, Diamond ID,
 * and Atomic Strain calculators.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/AcklandJonesCalculator.hpp"
#include "calculators/order/AtomicStrainCalculator.hpp"
#include "calculators/order/CSPCalculator.hpp"
#include "calculators/order/DiamondIDCalculator.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>

using namespace correlation::calculators;
using namespace correlation::core;
using namespace correlation::math;
using correlation::real_t;

namespace {

[[nodiscard]] Vector3<real_t> vec3r(double x_val, double y_val, double z_val) noexcept {
  return {static_cast<real_t>(x_val), static_cast<real_t>(y_val), static_cast<real_t>(z_val)};
}

[[nodiscard]] Cell makeFccCu(int reps, double lattice_a = 3.615) {
  Cell unit(vec3r(lattice_a, 0.0, 0.0), vec3r(0.0, lattice_a, 0.0), vec3r(0.0, 0.0, lattice_a));
  const double half = 0.5 * lattice_a;
  unit.addAtom("Cu", vec3r(0.0, 0.0, 0.0));
  unit.addAtom("Cu", vec3r(half, half, 0.0));
  unit.addAtom("Cu", vec3r(half, 0.0, half));
  unit.addAtom("Cu", vec3r(0.0, half, half));
  return unit.replicate(reps, reps, reps);
}

[[nodiscard]] Cell makeBccFe(int reps, double lattice_a = 2.866) {
  Cell unit(vec3r(lattice_a, 0.0, 0.0), vec3r(0.0, lattice_a, 0.0), vec3r(0.0, 0.0, lattice_a));
  const double half = 0.5 * lattice_a;
  unit.addAtom("Fe", vec3r(0.0, 0.0, 0.0));
  unit.addAtom("Fe", vec3r(half, half, half));
  return unit.replicate(reps, reps, reps);
}

[[nodiscard]] Cell makeHcpMg(int reps, double lattice_a = 3.209) {
  const double lattice_c = lattice_a * std::sqrt(8.0 / 3.0);
  const Vector3<real_t> vec_a = vec3r(lattice_a, 0.0, 0.0);
  const Vector3<real_t> vec_b = vec3r(0.5 * lattice_a, 0.5 * std::sqrt(3.0) * lattice_a, 0.0);
  const Vector3<real_t> vec_c = vec3r(0.0, 0.0, lattice_c);
  Cell unit(vec_a, vec_b, vec_c);
  unit.addAtom("Mg", vec3r(0.0, 0.0, 0.0));
  const Vector3<real_t> second = (vec_a * static_cast<real_t>(1.0 / 3.0)) +
                                 (vec_b * static_cast<real_t>(1.0 / 3.0)) +
                                 (vec_c * static_cast<real_t>(0.5));
  unit.addAtom("Mg", second);
  return unit.replicate(reps, reps, reps);
}

[[nodiscard]] Cell makeCubicDiamondSi(int reps, double lattice_a = 5.431) {
  Cell unit(vec3r(lattice_a, 0.0, 0.0), vec3r(0.0, lattice_a, 0.0), vec3r(0.0, 0.0, lattice_a));
  const std::array<std::array<double, 3>, 8> frac{{
      {0.0, 0.0, 0.0},
      {0.0, 0.5, 0.5},
      {0.5, 0.0, 0.5},
      {0.5, 0.5, 0.0},
      {0.25, 0.25, 0.25},
      {0.25, 0.75, 0.75},
      {0.75, 0.25, 0.75},
      {0.75, 0.75, 0.25},
  }};
  for (const auto &coord : frac) {
    unit.addAtom("Si", vec3r(coord[0] * lattice_a, coord[1] * lattice_a, coord[2] * lattice_a));
  }
  return unit.replicate(reps, reps, reps);
}

[[nodiscard]] Cell makeHexDiamond(int reps, double lattice_a = 3.84) {
  const double lattice_c = lattice_a * std::sqrt(8.0 / 3.0);
  const Vector3<real_t> vec_a = vec3r(lattice_a, 0.0, 0.0);
  const Vector3<real_t> vec_b = vec3r(0.5 * lattice_a, 0.5 * std::sqrt(3.0) * lattice_a, 0.0);
  const Vector3<real_t> vec_c = vec3r(0.0, 0.0, lattice_c);
  Cell unit(vec_a, vec_b, vec_c);
  const std::array<std::array<double, 3>, 4> frac{{
      {1.0 / 3.0, 1.0 / 3.0, 0.0},
      {2.0 / 3.0, 2.0 / 3.0, 0.5},
      {1.0 / 3.0, 1.0 / 3.0, 0.375},
      {2.0 / 3.0, 2.0 / 3.0, 0.875},
  }};
  for (const auto &coord : frac) {
    const Vector3<real_t> pos = (vec_a * static_cast<real_t>(coord[0])) +
                                (vec_b * static_cast<real_t>(coord[1])) +
                                (vec_c * static_cast<real_t>(coord[2]));
    unit.addAtom("C", pos);
  }
  return unit.replicate(reps, reps, reps);
}

} // namespace

TEST(CrystalDefectCalculatorsTests, FactoryRegistersAllM13Calculators) {
  const auto &factory = CalculatorFactory::instance();
  EXPECT_NE(factory.getCalculator("Centrosymmetry"), nullptr);
  EXPECT_NE(factory.getCalculator("AcklandJones"), nullptr);
  EXPECT_NE(factory.getCalculator("DiamondID"), nullptr);
  EXPECT_NE(factory.getCalculator("AtomicStrain"), nullptr);
}

TEST(CrystalDefectCalculatorsTests, CspIsZeroForIdealFccAndBccAndPositiveForDefect) {
  Cell fcc = makeFccCu(2);
  CSPCalculator::writeToPropertyTable(fcc, {.num_neighbors = 12U});
  ASSERT_TRUE(fcc.properties().contains("csp"));
  for (const float val : fcc.properties().at("csp").asFloat32()) {
    EXPECT_NEAR(val, 0.0F, 1e-4F);
  }

  // Perturb atom 0 -> breaks centrosymmetry
  const auto orig = fcc.atoms()[0].position();
  fcc.atoms()[0].setPosition(orig + vec3r(0.4, 0.0, 0.0));
  const auto perturbed = CSPCalculator::calculatePerAtom(fcc, {.num_neighbors = 12U});
  EXPECT_GT(perturbed[0], static_cast<real_t>(0.5));

  const Cell bcc = makeBccFe(2);
  const auto bcc_csp = CSPCalculator::calculatePerAtom(bcc, {.num_neighbors = 8U});
  for (const real_t val : bcc_csp) {
    EXPECT_NEAR(val, static_cast<real_t>(0.0), static_cast<real_t>(1e-4));
  }
}

TEST(CrystalDefectCalculatorsTests, AcklandJonesClassifiesFccBccAndHcp) {
  Cell fcc = makeFccCu(2);
  AcklandJonesCalculator::writeToPropertyTable(fcc);
  ASSERT_TRUE(fcc.properties().contains("aj.structure_type"));
  for (const std::uint8_t label : fcc.properties().at("aj.structure_type").asUInt8()) {
    EXPECT_EQ(label, static_cast<std::uint8_t>(AcklandJonesType::FCC));
  }

  const Cell bcc = makeBccFe(2);
  for (const auto label : AcklandJonesCalculator::calculatePerAtom(bcc)) {
    EXPECT_EQ(label, AcklandJonesType::BCC);
  }

  const Cell hcp = makeHcpMg(2);
  for (const auto label : AcklandJonesCalculator::calculatePerAtom(hcp)) {
    EXPECT_EQ(label, AcklandJonesType::HCP);
  }
}

TEST(CrystalDefectCalculatorsTests, DiamondIdDistinguishesCubicAndHexagonalDiamond) {
  Cell cubic_si = makeCubicDiamondSi(2);
  DiamondIDCalculator::writeToPropertyTable(cubic_si);
  ASSERT_TRUE(cubic_si.properties().contains("diamond.structure_type"));
  for (const std::uint8_t label : cubic_si.properties().at("diamond.structure_type").asUInt8()) {
    EXPECT_EQ(label, static_cast<std::uint8_t>(DiamondStructureType::CubicDiamond));
  }

  const Cell hex_c = makeHexDiamond(2);
  for (const auto label : DiamondIDCalculator::calculatePerAtom(hex_c)) {
    EXPECT_EQ(label, DiamondStructureType::HexDiamond);
  }
}

namespace {

void verifyAtomStrainTensor(const AtomicStrainResult &res, std::size_t idx, float expected_exx,
                            float expected_eyy, float expected_exy) {
  ASSERT_EQ(res.valid[idx], 1U);
  EXPECT_NEAR(res.strain_tensors[idx][0], expected_exx, 1e-4F);
  EXPECT_NEAR(res.strain_tensors[idx][1], expected_eyy, 1e-4F);
  EXPECT_NEAR(res.strain_tensors[idx][2], 0.0F, 1e-4F);
  EXPECT_NEAR(res.strain_tensors[idx][3], expected_exy, 1e-4F);
}

void verifyAffineStrainComponents(const AtomicStrainResult &res, std::size_t atom_count,
                                  float expected_exx, float expected_eyy, float expected_exy,
                                  float expected_vol) {
  for (std::size_t idx = 0U; idx < atom_count; ++idx) {
    verifyAtomStrainTensor(res, idx, expected_exx, expected_eyy, expected_exy);
    EXPECT_NEAR(res.volumetric_strain[idx], expected_vol, 1e-4F);
    EXPECT_NEAR(res.d2_min[idx], 0.0F, 1e-5F);
  }
}

} // namespace

TEST(CrystalDefectCalculatorsTests, AtomicStrainRecoversExactAffineTensorAndZeroD2Min) {
  const Cell ref = makeFccCu(3);
  // Apply uniform affine deformation F = [[1.05, 0.10, 0], [0, 1.0, 0], [0, 0, 1.0]]
  const auto &ref_lat = ref.latticeVectors();
  const auto deform = [](const Vector3<real_t> &vec) {
    return Vector3<real_t>((vec.x() * static_cast<real_t>(1.05)) +
                               (vec.y() * static_cast<real_t>(0.10)),
                           vec.y(), vec.z());
  };
  Cell cur(deform(ref_lat[0]), deform(ref_lat[1]), deform(ref_lat[2]));
  for (const auto &atom : ref.atoms()) {
    cur.addAtom(atom.element().symbol, deform(atom.position()));
  }

  const auto res =
      AtomicStrainCalculator::writeToPropertyTable(ref, cur, {.cutoff = static_cast<real_t>(3.0)});

  ASSERT_TRUE(cur.properties().contains("strain.tensor"));
  ASSERT_TRUE(cur.properties().contains("strain.von_mises"));
  ASSERT_TRUE(cur.properties().contains("strain.d2min"));
  ASSERT_TRUE(cur.properties().contains("displacement"));

  // Analytical E = 0.5 * (F^T * F - I):
  // F^T * F = [[1.1025, 0.105, 0], [0.105, 1.01, 0], [0, 0, 1.0]]
  const float expected_exx = 0.5F * (1.1025F - 1.0F);
  const float expected_eyy = 0.5F * (1.01F - 1.0F);
  const float expected_exy = 0.5F * 0.105F;
  const float expected_vol = (expected_exx + expected_eyy) / 3.0F;
  verifyAffineStrainComponents(res, ref.atomCount(), expected_exx, expected_eyy, expected_exy,
                               expected_vol);
}
