/**
 * @file VaspOutcarReaderTests.cpp
 * @brief Unit tests for VaspOutcarReader trajectory loading and ReaderFactory sniffing.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "readers/FileReader.hpp"
#include "readers/VaspOutcarReader.hpp"

#include <filesystem>
#include <gtest/gtest.h>

namespace correlation::readers {
namespace {

std::filesystem::path findVaspFixture(const std::filesystem::path &rel) {
  for (const auto *root : {"../../tests/data/vasp", "../tests/data/vasp", "tests/data/vasp"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data/vasp") / rel;
}

TEST(VaspOutcarReaderTests, ReadsMultiStepRelaxationTrajectoryViaFileReader) {
  const auto path = findVaspFixture("si_relax/OUTCAR");
  ASSERT_TRUE(std::filesystem::exists(path)) << path;

  const auto traj = readTrajectory(path.string(), FileType::Unknown, nullptr);
  ASSERT_EQ(traj.getFrameCount(), 3U);

  const auto &last = traj.getFrame(2U);
  ASSERT_EQ(last.atomCount(), 2U);
  EXPECT_EQ(last.atoms()[0].element().symbol, "Si");
  EXPECT_NEAR(last.atoms()[1].position().x(), 1.35750, 1e-4);
  EXPECT_NEAR(last.getEnergy(), -10.84250617, 1e-5);

  const auto *forces = last.properties().find("forces");
  ASSERT_NE(forces, nullptr);
  const auto span = forces->asFloat32();
  ASSERT_EQ(span.size(), 6U);
  EXPECT_NEAR(span[3], 0.000100F, 1e-5F);
}

} // namespace
} // namespace correlation::readers
