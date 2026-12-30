/**
 * @file CubeWriterTests.cpp
 * @brief Round-trip and integral-conservation tests for CubeVolumetricReader and CubeWriter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "results/parsers/ResultParserFactory.hpp"
#include "writers/CubeWriter.hpp"

#include <filesystem>
#include <gtest/gtest.h>

namespace correlation::writers {
namespace {

std::filesystem::path findCubeFixture(const std::filesystem::path &rel) {
  for (const auto *root : {"../../tests/data/cube", "../tests/data/cube", "tests/data/cube"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data/cube") / rel;
}

void assertGridsClose(const core::VolumetricGrid &lhs, const core::VolumetricGrid &rhs) {
  EXPECT_EQ(rhs.dims(), lhs.dims());
  EXPECT_EQ(rhs.cell().atomCount(), lhs.cell().atomCount());
  EXPECT_NEAR(rhs.integrate(), lhs.integrate(), 1e-5 * std::abs(lhs.integrate()));
  for (size_t idx = 0U; idx < lhs.data().size(); ++idx) {
    EXPECT_NEAR(rhs.data()[idx], lhs.data()[idx], 1e-4 * std::abs(lhs.data()[idx]) + 1e-12);
  }
}

TEST(CubeWriterTests, ReadWriteRoundTripPreservesGridAndIntegral) {
  const auto path = findCubeFixture("water_density.cube");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto parsed = results::parsers::ResultParserFactory::instance().parseFile(path);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  ASSERT_EQ(parsed->grids.size(), 1U);
  const auto &grid = parsed->grids[0];
  EXPECT_EQ(grid.dims(), (std::array<size_t, 3>{12U, 12U, 12U}));
  ASSERT_EQ(grid.cell().atomCount(), 3U);
  EXPECT_EQ(grid.cell().atoms()[0].element().symbol, "O");

  const testing::ScopedTempDir tmp("cube_roundtrip");
  const auto out_path = tmp.path() / "roundtrip.cube";
  const auto write_res = CubeWriter::write(grid, out_path, "Round-trip test");
  ASSERT_TRUE(write_res.has_value()) << write_res.error();

  const auto reparsed = results::parsers::ResultParserFactory::instance().parseFile(out_path);
  ASSERT_TRUE(reparsed.has_value()) << reparsed.error();
  ASSERT_EQ(reparsed->grids.size(), 1U);
  assertGridsClose(grid, reparsed->grids[0]);
}

TEST(CubeWriterTests, ChgcarToCubeConservesElectronCount) {
  const std::string chgcar = "Si test\n"
                             "1.0\n"
                             "4.0 0.0 0.0\n"
                             "0.0 4.0 0.0\n"
                             "0.0 0.0 4.0\n"
                             "Si\n"
                             "1\n"
                             "Direct\n"
                             "0.0 0.0 0.0\n"
                             "\n"
                             "2 2 2\n"
                             "8.0 8.0 8.0 8.0 8.0 8.0 8.0 8.0\n";
  const testing::ScopedTempDir tmp("chgcar_to_cube");
  const auto chg_path = tmp.writeFile("CHGCAR", chgcar);
  const auto chg_res = results::parsers::ResultParserFactory::instance().parseFile(chg_path);
  ASSERT_TRUE(chg_res.has_value()) << chg_res.error();
  ASSERT_EQ(chg_res->grids.size(), 1U);
  const double orig_e = chg_res->grids[0].integrate();
  EXPECT_NEAR(orig_e, 8.0, 1e-6);

  const auto cube_path = tmp.path() / "si.cube";
  ASSERT_TRUE(CubeWriter::write(chg_res->grids[0], cube_path).has_value());
  const auto cube_res = results::parsers::ResultParserFactory::instance().parseFile(cube_path);
  ASSERT_TRUE(cube_res.has_value()) << cube_res.error();
  EXPECT_NEAR(cube_res->grids[0].integrate(), orig_e, 1e-4);
}

} // namespace
} // namespace correlation::writers
