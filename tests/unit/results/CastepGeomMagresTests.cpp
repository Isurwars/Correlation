/**
 * @file CastepGeomMagresTests.cpp
 * @brief Unit tests for CastepGeomReader, CastepGeomParser, CastepMagresParser, and Hirshfeld
 * charges.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "readers/FileReader.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <filesystem>
#include <gtest/gtest.h>
#include <numeric>
#include <string>

namespace correlation::results::parsers {
namespace {

std::filesystem::path findCastepFixture(const std::filesystem::path &rel) {
  for (const auto *root :
       {"../../tests/data/castep", "../tests/data/castep", "tests/data/castep"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data/castep") / rel;
}

TEST(CastepGeomMagresTests, GeomParsesAsTrajectoryAndResultWithUnitConversion) {
  const auto path = findCastepFixture("si_relax.geom");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto traj = readers::readTrajectory(path.string(), readers::FileType::Unknown, nullptr);
  ASSERT_EQ(traj.getFrameCount(), 3U);
  const auto &last = traj.getFrame(2U);
  ASSERT_EQ(last.atomCount(), 2U);
  EXPECT_EQ(last.atoms()[0].element().symbol, "Si");
  EXPECT_NEAR(last.atoms()[1].position().x(), 1.3575, 1e-4);
  EXPECT_NE(last.properties().find("forces"), nullptr);

  const auto res = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto &val = res.value();
  EXPECT_EQ(val.origin, CodeOrigin::CASTEP);
  ASSERT_EQ(val.ionic_history.size(), 3U);
  EXPECT_GT(val.ionic_history[0].total_energy_ev, val.ionic_history[1].total_energy_ev);
  EXPECT_GT(val.ionic_history[1].total_energy_ev, val.ionic_history[2].total_energy_ev);
  EXPECT_TRUE(val.stress.has_value());
  EXPECT_TRUE(val.hasTrajectory());
}

TEST(CastepGeomMagresTests, MagresComputesHaeberlenShieldingAndEfgInvariants) {
  const auto path = findCastepFixture("water.magres");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto res = ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_TRUE(res.value().nmr.has_value());
  const auto &nmr = res.value().nmr.value();
  ASSERT_EQ(nmr.atoms.size(), 3U);

  const auto &oxygen = nmr.atoms[0];
  EXPECT_EQ(oxygen.species, "O");
  ASSERT_TRUE(oxygen.shielding_iso.has_value());
  EXPECT_NEAR(oxygen.shielding_iso.value(), 333.866667, 1e-4);
  ASSERT_TRUE(oxygen.shielding_asym.has_value());
  EXPECT_GE(oxygen.shielding_asym.value(), 0.0);
  EXPECT_LE(oxygen.shielding_asym.value(), 1.0);

  ASSERT_TRUE(oxygen.efg_vzz.has_value());
  EXPECT_NEAR(oxygen.efg_vzz.value(), 1.62, 1e-4);
  ASSERT_TRUE(oxygen.efg_asym.has_value());
  EXPECT_NEAR(oxygen.efg_asym.value(), 0.48 / 1.62, 1e-4);
}

TEST(CastepGeomMagresTests, CastepOutputParsesHirshfeldChargesWithNeutrality) {
  const std::string content = " +-------------------------------------------------+\n"
                              " |           CASTEP version 24.1                   |\n"
                              " +-------------------------------------------------+\n"
                              " Final energy, E             =  -100.000000 eV\n"
                              " Hirshfeld Analysis\n"
                              " ------------------\n"
                              " Species   Ion     Hirshfeld Charge (e)\n"
                              " ======================================\n"
                              "   Ga       1               0.32\n"
                              "   As       1              -0.32\n"
                              " ======================================\n";

  const testing::ScopedTempDir tmp("castep_hirshfeld");
  const auto castep_path = tmp.writeFile("gaas.castep", content);
  const auto res = ResultParserFactory::instance().parseFile(castep_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto &charges = res.value().hirshfeld_charges;
  ASSERT_EQ(charges.size(), 2U);
  EXPECT_NEAR(charges[0], 0.32, 1e-6);
  EXPECT_NEAR(charges[1], -0.32, 1e-6);
  const double total_q = std::accumulate(charges.begin(), charges.end(), 0.0);
  EXPECT_NEAR(total_q, 0.0, 1e-6);
}

} // namespace
} // namespace correlation::results::parsers
