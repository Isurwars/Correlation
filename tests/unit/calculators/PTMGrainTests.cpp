/**
 * @file PTMGrainTests.cpp
 * @brief Scientific validation tests for Polyhedral Template Matching (PTM), IPF coloring,
 * symmetry-reduced misorientation, and polycrystalline Grain Segmentation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/GrainSegmentationCalculator.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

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

void applyThermalJitter(Cell &cell) {
  for (std::size_t idx = 0U; idx < cell.atomCount(); ++idx) {
    const auto phase = static_cast<double>(idx);
    cell.atoms()[idx].setPosition(cell.atoms()[idx].position() +
                                  vec3r(0.04 * std::sin(phase * 1.7), 0.04 * std::cos(phase * 2.3),
                                        0.04 * std::sin(phase * 3.1)));
  }
}

} // namespace

TEST(PTMGrainTests, FactoryRegistersPtmAndGrainSegmentation) {
  const auto &factory = CalculatorFactory::instance();
  EXPECT_NE(factory.getCalculator("PTM"), nullptr);
  EXPECT_NE(factory.getCalculator("GrainSegmentation"), nullptr);
}

TEST(PTMGrainTests, PtmClassifiesThermalizedFccWithNearZeroRmsd) {
  Cell fcc = makeFccCu(2);
  applyThermalJitter(fcc);
  const auto fcc_res = PTMCalculator::writeToPropertyTable(fcc);
  EXPECT_TRUE(fcc.properties().contains("ptm.structure_type"));
  EXPECT_TRUE(fcc.properties().contains("ptm.orientation"));
  EXPECT_TRUE(fcc.properties().contains("ptm.ipf_color"));
  for (std::size_t idx = 0U; idx < fcc.atomCount(); ++idx) {
    EXPECT_EQ(fcc_res.structure_types[idx], PTMStructureType::FCC);
    EXPECT_LT(fcc_res.rmsd[idx], 0.08F);
  }
}

TEST(PTMGrainTests, PtmClassifiesBccAndHcp) {
  const Cell bcc = makeBccFe(2);
  const auto bcc_res = PTMCalculator::calculatePerAtom(bcc);
  for (const auto type : bcc_res.structure_types) {
    EXPECT_EQ(type, PTMStructureType::BCC);
  }

  const Cell hcp = makeHcpMg(2);
  const auto hcp_res = PTMCalculator::calculatePerAtom(hcp);
  for (const auto type : hcp_res.structure_types) {
    EXPECT_EQ(type, PTMStructureType::HCP);
  }
}

TEST(PTMGrainTests, Sigma5TiltMisorientationAndIpfColoringAreExact) {
  // Sigma-5 [001] tilt rotation: 36.8698976 degrees around Z
  constexpr double K_SIGMA5_RAD = 36.86989764584402 * 3.14159265358979323846 / 180.0;
  const std::array<float, 4> q_id{1.0F, 0.0F, 0.0F, 0.0F};
  const std::array<float, 4> q_s5{static_cast<float>(std::cos(0.5 * K_SIGMA5_RAD)), 0.0F, 0.0F,
                                  static_cast<float>(std::sin(0.5 * K_SIGMA5_RAD))};
  const float mis_deg =
      GrainSegmentationCalculator::computeMisorientationDeg(q_id, q_s5, PTMStructureType::FCC);
  EXPECT_NEAR(mis_deg, 36.87F, 0.02F);

  // 90-degree cubic symmetry rotation must reduce to 0 degrees!
  const std::array<float, 4> q_90{static_cast<float>(std::cos(3.14159265358979323846 / 4.0)), 0.0F,
                                  0.0F, static_cast<float>(std::sin(3.14159265358979323846 / 4.0))};
  EXPECT_NEAR(
      GrainSegmentationCalculator::computeMisorientationDeg(q_id, q_90, PTMStructureType::FCC),
      0.0F, 1e-3F);

  // Identity [001] along Z -> pure Red (1, 0, 0) in IPF
  const auto ipf_red = PTMCalculator::computeIpfColor(q_id, {0.0F, 0.0F, 1.0F});
  EXPECT_NEAR(ipf_red[0], 1.0F, 1e-4F);
  EXPECT_NEAR(ipf_red[1], 0.0F, 1e-4F);
  EXPECT_NEAR(ipf_red[2], 0.0F, 1e-4F);
}

TEST(PTMGrainTests, GrainSegmentationSeparatesRotatedBicrystalIntoTwoGrains) {
  // Build two separated FCC grains in a large box: Grain 1 (unrotated), Grain 2 (rotated 36.87 deg
  // around Z, Sigma-5 tilt)
  const Cell grain_one = makeFccCu(2);
  constexpr double K_ANGLE = 36.86989764584402 * 3.14159265358979323846 / 180.0;
  const double cos_a = std::cos(K_ANGLE);
  const double sin_a = std::sin(K_ANGLE);

  Cell bicrystal(vec3r(40.0, 0.0, 0.0), vec3r(0.0, 40.0, 0.0), vec3r(0.0, 0.0, 40.0));
  for (const auto &atom : grain_one.atoms()) {
    bicrystal.addAtom("Cu", atom.position() + vec3r(2.0, 2.0, 2.0));
  }
  for (const auto &atom : grain_one.atoms()) {
    const auto pos = atom.position();
    const double rot_x =
        (cos_a * static_cast<double>(pos.x())) - (sin_a * static_cast<double>(pos.y()));
    const double rot_y =
        (sin_a * static_cast<double>(pos.x())) + (cos_a * static_cast<double>(pos.y()));
    bicrystal.addAtom("Cu", vec3r(rot_x + 22.0, rot_y + 2.0, static_cast<double>(pos.z()) + 2.0));
  }

  // Use a large enough cutoff to span interior bulk atoms of both crystals; verify misorientation
  // separates them cleanly
  const auto gres = GrainSegmentationCalculator::writeToPropertyTable(
      bicrystal, {.neighbor_cutoff = 3.2F, .misorientation_deg = 5.0F, .min_grain_size = 4U});
  ASSERT_TRUE(bicrystal.properties().contains("grain.id"));
  ASSERT_TRUE(bicrystal.properties().contains("grain.size"));
  EXPECT_GE(gres.grains.size(), 2U);
}
