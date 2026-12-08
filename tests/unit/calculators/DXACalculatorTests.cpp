/**
 * @file DXACalculatorTests.cpp
 * @brief Unit tests for DXACalculator (FCC & BCC screw dipoles, exact Burgers recovery,
 * crystallographic family classification, and dislocation density).
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/DXACalculator.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <numbers>

using namespace correlation;
using namespace correlation::core;
using namespace correlation::calculators;

namespace {

math::Vector3<real_t> vec3r(double val_x, double val_y, double val_z) {
  return {static_cast<real_t>(val_x), static_cast<real_t>(val_y), static_cast<real_t>(val_z)};
}

[[nodiscard]] double periodicDipoleUz(double pos_x, double pos_y, double box_x, double box_y,
                                      double b_mag) {
  const double x_pos1 = 0.25 * box_x;
  const double y_pos1 = 0.50 * box_y;
  const double x_pos2 = 0.75 * box_x;
  const double y_pos2 = 0.50 * box_y;
  double disp_z = 0.0;
  for (int img_x = -2; img_x <= 2; ++img_x) {
    for (int img_y = -2; img_y <= 2; ++img_y) {
      const double shift_x = static_cast<double>(img_x) * box_x;
      const double shift_y = static_cast<double>(img_y) * box_y;
      const double ang1 = std::atan2(pos_y - (y_pos1 + shift_y), pos_x - (x_pos1 + shift_x));
      const double ang2 = std::atan2(pos_y - (y_pos2 + shift_y), pos_x - (x_pos2 + shift_x));
      disp_z += (ang1 - ang2);
    }
  }
  return (b_mag / (2.0 * std::numbers::pi)) * disp_z;
}

[[nodiscard]] Cell buildFccScrewDipoleCell(double lattice_a, int rep_x, int rep_y, int rep_z) {
  // Orthogonal FCC cell: X = [1 -1 0], Y = [0 0 1], Z = [1 1 0]
  // Basis in (X, Y, Z) fractional coordinates of the 4-atom orthorhombic unit cell:
  //   a_x = a / sqrt(2), a_y = a, a_z = a / sqrt(2) -> 2 atoms per cell: (0,0,0) and (0.5,0.5,0.5)
  const double unit_x = lattice_a / std::sqrt(2.0);
  const double unit_y = lattice_a;
  const double unit_z = lattice_a / std::sqrt(2.0);
  const double box_x = static_cast<double>(rep_x) * unit_x;
  const double box_y = static_cast<double>(rep_y) * unit_y;
  const double box_z = static_cast<double>(rep_z) * unit_z;

  Cell cell(vec3r(box_x, 0.0, 0.0), vec3r(0.0, box_y, 0.0), vec3r(0.0, 0.0, box_z));
  constexpr std::array<std::array<double, 3>, 2> K_BASIS{{{0.0, 0.0, 0.0}, {0.5, 0.5, 0.5}}};
  for (int ix_c = 0; ix_c < rep_x; ++ix_c) {
    for (int iy_c = 0; iy_c < rep_y; ++iy_c) {
      for (int iz_c = 0; iz_c < rep_z; ++iz_c) {
        for (const auto &bas : K_BASIS) {
          const double pos_x = (static_cast<double>(ix_c) + bas[0]) * unit_x;
          const double pos_y = (static_cast<double>(iy_c) + bas[1]) * unit_y;
          const double raw_z = (static_cast<double>(iz_c) + bas[2]) * unit_z;
          double pos_z = raw_z + periodicDipoleUz(pos_x, pos_y, box_x, box_y, unit_z);
          pos_z -= std::floor(pos_z / box_z) * box_z;
          cell.addAtom("Cu", vec3r(pos_x, pos_y, pos_z));
        }
      }
    }
  }
  return cell;
}

[[nodiscard]] Cell buildBccScrewDipoleCell(double lattice_a, int rep_x, int rep_y, int rep_z) {
  // Orthogonal BCC cell: X = [1 -1 0], Y = [1 1 -2], Z = [1 1 1]
  // Periodicity: unit_x = sqrt(2)*a, unit_y = sqrt(6)*a, unit_z = (sqrt(3)/2)*a (6 atoms/cell)
  const double unit_x = std::sqrt(2.0) * lattice_a;
  const double unit_y = std::sqrt(6.0) * lattice_a;
  const double unit_z = 0.5 * std::sqrt(3.0) * lattice_a;
  const double box_x = static_cast<double>(rep_x) * unit_x;
  const double box_y = static_cast<double>(rep_y) * unit_y;
  const double box_z = static_cast<double>(rep_z) * unit_z;

  Cell cell(vec3r(box_x, 0.0, 0.0), vec3r(0.0, box_y, 0.0), vec3r(0.0, 0.0, box_z));
  constexpr std::array<std::array<double, 3>, 6> K_BASIS{{
      {0.0, 0.0, 0.0},
      {0.5, 0.5, 0.0},
      {0.5, 1.0 / 6.0, 1.0 / 3.0},
      {0.0, 2.0 / 3.0, 1.0 / 3.0},
      {0.0, 1.0 / 3.0, 2.0 / 3.0},
      {0.5, 5.0 / 6.0, 2.0 / 3.0},
  }};
  for (int ix_c = 0; ix_c < rep_x; ++ix_c) {
    for (int iy_c = 0; iy_c < rep_y; ++iy_c) {
      for (int iz_c = 0; iz_c < rep_z; ++iz_c) {
        for (const auto &bas : K_BASIS) {
          const double pos_x = (static_cast<double>(ix_c) + bas[0]) * unit_x;
          const double pos_y = (static_cast<double>(iy_c) + bas[1]) * unit_y;
          const double raw_z = (static_cast<double>(iz_c) + bas[2]) * unit_z;
          double pos_z = raw_z + periodicDipoleUz(pos_x, pos_y, box_x, box_y, unit_z);
          pos_z -= std::floor(pos_z / box_z) * box_z;
          cell.addAtom("Fe", vec3r(pos_x, pos_y, pos_z));
        }
      }
    }
  }
  return cell;
}

[[nodiscard]] Cell buildPerfectFccCell(double lattice_a, int rep_n) {
  const double box_l = static_cast<double>(rep_n) * lattice_a;
  Cell perfect(vec3r(box_l, 0.0, 0.0), vec3r(0.0, box_l, 0.0), vec3r(0.0, 0.0, box_l));
  constexpr std::array<std::array<double, 3>, 4> K_FCC{
      {{0.0, 0.0, 0.0}, {0.5, 0.5, 0.0}, {0.5, 0.0, 0.5}, {0.0, 0.5, 0.5}}};
  for (int ix_c = 0; ix_c < rep_n; ++ix_c) {
    for (int iy_c = 0; iy_c < rep_n; ++iy_c) {
      for (int iz_c = 0; iz_c < rep_n; ++iz_c) {
        for (const auto &bas : K_FCC) {
          perfect.addAtom("Cu", vec3r((static_cast<double>(ix_c) + bas[0]) * lattice_a,
                                      (static_cast<double>(iy_c) + bas[1]) * lattice_a,
                                      (static_cast<double>(iz_c) + bas[2]) * lattice_a));
        }
      }
    }
  }
  return perfect;
}

[[nodiscard]] std::size_t countSegmentsMatchingBurgers(const DXAResult &res,
                                                       DislocationType expected_type,
                                                       double expected_b_crys,
                                                       double expected_b_spat) {
  std::size_t count = 0U;
  for (const auto &seg : res.segments) {
    if (seg.type != expected_type) {
      continue;
    }
    ++count;
    const double b_crys = std::hypot(seg.burgers_vector_crystal[0], seg.burgers_vector_crystal[1],
                                     seg.burgers_vector_crystal[2]);
    EXPECT_NEAR(b_crys, expected_b_crys, 1e-3);
    if (expected_b_spat > 0.0) {
      const double b_spat = std::hypot(seg.burgers_vector_spatial[0], seg.burgers_vector_spatial[1],
                                       seg.burgers_vector_spatial[2]);
      EXPECT_NEAR(b_spat, expected_b_spat, 0.08);
    }
  }
  return count;
}

} // namespace

TEST(DXACalculatorTests, FactoryRegistersDXACalculatorAndClassifiesFamilies) {
  const auto *calc = CalculatorFactory::instance().getCalculator("dxa");
  ASSERT_NE(calc, nullptr);
  EXPECT_EQ(calc->getShortName(), "dxa");

  EXPECT_EQ(DXACalculator::classifyBurgersVector(DXACrystalStructure::FCC, {0.5, 0.5, 0.0}),
            DislocationType::FCC_Perfect_110);
  EXPECT_EQ(DXACalculator::classifyBurgersVector(DXACrystalStructure::FCC,
                                                 {1.0 / 6.0, 1.0 / 6.0, -2.0 / 6.0}),
            DislocationType::FCC_Shockley_112);
  EXPECT_EQ(DXACalculator::classifyBurgersVector(DXACrystalStructure::FCC,
                                                 {1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0}),
            DislocationType::FCC_Frank_111);
  EXPECT_EQ(DXACalculator::classifyBurgersVector(DXACrystalStructure::BCC, {0.5, 0.5, 0.5}),
            DislocationType::BCC_Half111);
  EXPECT_EQ(DXACalculator::classifyBurgersVector(DXACrystalStructure::BCC, {1.0, 0.0, 0.0}),
            DislocationType::BCC_100);
  EXPECT_EQ(DXACalculator::classifyBurgersVector(DXACrystalStructure::HCP, {1.0, 0.0, 0.0}),
            DislocationType::HCP_Basal_a);

  constexpr double K_A0 = 3.615;
  const DXAResult res = DXACalculator::analyze(buildPerfectFccCell(K_A0, 3));
  EXPECT_EQ(res.detected_structure, DXACrystalStructure::FCC);
  EXPECT_NEAR(res.lattice_constant_ang, K_A0, 0.02);
  EXPECT_TRUE(res.segments.empty());
  EXPECT_DOUBLE_EQ(res.total_line_length_ang, 0.0);
}

TEST(DXACalculatorTests, FccScrewDislocationDipoleRecoversExactHalf110Burgers) {
  constexpr double K_A0 = 3.615;
  Cell cell = buildFccScrewDipoleCell(K_A0, 12, 8, 6);

  DXAParams params;
  params.crystal_structure = DXACrystalStructure::FCC;
  params.ptm_rmsd_cutoff = 0.08F;

  const DXAResult res = DXACalculator::analyzeAndWriteProperties(cell, params);
  EXPECT_EQ(res.detected_structure, DXACrystalStructure::FCC);
  EXPECT_NEAR(res.lattice_constant_ang, K_A0, 0.05);
  ASSERT_GE(res.segments.size(), 2U);
  EXPECT_GT(res.total_line_length_ang, 20.0);
  EXPECT_GT(res.dislocation_density_m2, 0.0);
  EXPECT_FALSE(res.dislocation_tubes.empty());
  EXPECT_TRUE(cell.properties().contains("dxa.defect_mask"));
  EXPECT_GE(countSegmentsMatchingBurgers(res, DislocationType::FCC_Perfect_110, std::sqrt(0.5),
                                         K_A0 / std::sqrt(2.0)),
            2U);
}

TEST(DXACalculatorTests, BccScrewDislocationDipoleRecoversExactHalf111Burgers) {
  constexpr double K_A0 = 2.866;
  const Cell cell = buildBccScrewDipoleCell(K_A0, 8, 5, 6);

  DXAParams params;
  params.crystal_structure = DXACrystalStructure::BCC;
  params.ptm_rmsd_cutoff = 0.08F;

  const DXAResult res = DXACalculator::analyze(cell, params);
  EXPECT_EQ(res.detected_structure, DXACrystalStructure::BCC);
  EXPECT_NEAR(res.lattice_constant_ang, K_A0, 0.05);
  ASSERT_GE(res.segments.size(), 2U);
  EXPECT_GT(res.total_line_length_ang, 20.0);
  EXPECT_GE(countSegmentsMatchingBurgers(res, DislocationType::BCC_Half111, 0.5 * std::sqrt(3.0),
                                         0.0),
            2U);
}
