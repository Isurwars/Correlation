/**
 * @file KPathGeneratorTests.cpp
 * @brief Unit tests for Setyawan-Curtarolo high-symmetry Brillouin-zone k-paths.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/kspace/KPathGenerator.hpp"
#include "math/Constants.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>

namespace correlation::core::kspace {

namespace {

Cell makeFccAl(double a = 4.05) {
  Cell cell({static_cast<real_t>(a), static_cast<real_t>(a), static_cast<real_t>(a),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr double kFrac[4][3] = {
      {0.0, 0.0, 0.0}, {0.0, 0.5, 0.5}, {0.5, 0.0, 0.5}, {0.5, 0.5, 0.0}};
  for (const auto &f : kFrac) {
    cell.addAtom("Al", cell.latticeVectors() *
                           math::Vector3<real_t>{static_cast<real_t>(f[0]),
                                                 static_cast<real_t>(f[1]),
                                                 static_cast<real_t>(f[2])});
  }
  return cell;
}

} // namespace

TEST(KPathGeneratorTests, ReciprocalLatticeSatisfiesOrthogonality) {
  const Cell cell({static_cast<real_t>(4.0), static_cast<real_t>(5.0), static_cast<real_t>(6.0),
                   static_cast<real_t>(85.0), static_cast<real_t>(95.0),
                   static_cast<real_t>(105.0)});
  const auto &a_mat = cell.latticeVectors();
  const auto b_mat = KPathGenerator::reciprocalLattice(cell);

  for (size_t i = 0; i < 3; ++i) {
    for (size_t j = 0; j < 3; ++j) {
      const double dot_val = static_cast<double>(math::dot(a_mat[i], b_mat[j]));
      const double expected = (i == j) ? (2.0 * math::PI) : 0.0;
      EXPECT_NEAR(dot_val, expected, 1e-4);
    }
  }
}

TEST(KPathGeneratorTests, FccPathMatchesSetyawanCurtarolo) {
  const Cell al = makeFccAl(4.05);
  const auto res = KPathGenerator::generate(al, 10, 1e-4);
  ASSERT_TRUE(res.has_value()) << res.error();

  EXPECT_EQ(res->bravais_lattice, symmetry::BravaisLattice::CubicF);
  EXPECT_EQ(res->extended_label, "FCC");
  ASSERT_TRUE(res->special_points.contains("G"));
  ASSERT_TRUE(res->special_points.contains("X"));
  ASSERT_TRUE(res->special_points.contains("L"));
  ASSERT_TRUE(res->special_points.contains("W"));
  ASSERT_TRUE(res->special_points.contains("K"));
  ASSERT_TRUE(res->special_points.contains("U"));

  EXPECT_EQ(res->segments.size(), 10U);
  EXPECT_EQ(res->sampled_kpoints.size(), res->cumulative_distances.size());
  EXPECT_TRUE(std::ranges::is_sorted(res->cumulative_distances));

  const bool has_discontinuity =
      std::ranges::any_of(res->tick_positions, [](const auto &tick) { return tick.second == "K|U"; });
  EXPECT_TRUE(has_discontinuity);
}

TEST(KPathGeneratorTests, AllFourteenBravaisLatticesGenerateValidPaths) {
  const Cell dummy({static_cast<real_t>(4.0), static_cast<real_t>(5.0), static_cast<real_t>(6.0),
                    static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                    static_cast<real_t>(90.0)});
  const auto recip = KPathGenerator::reciprocalLattice(dummy);
  const std::array<double, 6> params{4.0, 5.0, 6.0, 75.0, 90.0, 90.0};

  constexpr symmetry::BravaisLattice kAll[] = {
      symmetry::BravaisLattice::TriclinicP,    symmetry::BravaisLattice::MonoclinicP,
      symmetry::BravaisLattice::MonoclinicC,   symmetry::BravaisLattice::OrthorhombicP,
      symmetry::BravaisLattice::OrthorhombicC, symmetry::BravaisLattice::OrthorhombicI,
      symmetry::BravaisLattice::OrthorhombicF, symmetry::BravaisLattice::TetragonalP,
      symmetry::BravaisLattice::TetragonalI,   symmetry::BravaisLattice::RhombohedralR,
      symmetry::BravaisLattice::HexagonalP,    symmetry::BravaisLattice::CubicP,
      symmetry::BravaisLattice::CubicI,        symmetry::BravaisLattice::CubicF,
  };

  for (const auto lattice : kAll) {
    const KPath path = KPathGenerator::generateForBravais(lattice, params, recip, 5);
    EXPECT_FALSE(path.extended_label.empty());
    EXPECT_FALSE(path.segments.empty());
    EXPECT_FALSE(path.sampled_kpoints.empty());
    EXPECT_EQ(path.sampled_kpoints.size(), path.cumulative_distances.size());
    EXPECT_TRUE(std::ranges::is_sorted(path.cumulative_distances));
  }
}

TEST(KPathGeneratorTests, DistinguishesBctAndRhlSubcases) {
  const Cell dummy({static_cast<real_t>(4.0), static_cast<real_t>(4.0), static_cast<real_t>(4.0),
                    static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                    static_cast<real_t>(90.0)});
  const auto recip = KPathGenerator::reciprocalLattice(dummy);

  EXPECT_EQ(KPathGenerator::generateForBravais(symmetry::BravaisLattice::TetragonalI,
                                               {5.0, 5.0, 3.0, 90.0, 90.0, 90.0}, recip, 4)
                .extended_label,
            "BCT1");
  EXPECT_EQ(KPathGenerator::generateForBravais(symmetry::BravaisLattice::TetragonalI,
                                               {3.0, 3.0, 5.0, 90.0, 90.0, 90.0}, recip, 4)
                .extended_label,
            "BCT2");
  EXPECT_EQ(KPathGenerator::generateForBravais(symmetry::BravaisLattice::RhombohedralR,
                                               {4.0, 4.0, 4.0, 60.0, 60.0, 60.0}, recip, 4)
                .extended_label,
            "RHL1");
  EXPECT_EQ(KPathGenerator::generateForBravais(symmetry::BravaisLattice::RhombohedralR,
                                               {4.0, 4.0, 4.0, 105.0, 105.0, 105.0}, recip, 4)
                .extended_label,
            "RHL2");
}

} // namespace correlation::core::kspace
