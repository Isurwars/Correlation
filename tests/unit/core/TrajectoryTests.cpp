// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "core/Cell.hpp"
#include "core/MappedFile.hpp"
#include "core/Trajectory.hpp"
#include "math/LinearAlgebra.hpp"
#include "physics/PhysicalData.hpp"
#include "readers/FileReader.hpp"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <string>
#include <string_view>
#include <thread>
#include <vector>

namespace correlation::testing {

using namespace correlation::core;
using correlation::real_t;
namespace {
class TrajectoryTests : public ::testing::Test {
public:
  static Cell createSimpleFrame(real_t pos_x, real_t pos_y, real_t pos_z) {
    Cell frame({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
    frame.addAtom("H", {pos_x, pos_y, pos_z});
    return frame;
  }

protected:
  void SetUp() override {
    const auto *info = ::testing::UnitTest::GetInstance()->current_test_info();
    const std::string test_name = info != nullptr ? info->name() : "unknown";
    const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
    test_dir_ = std::filesystem::temp_directory_path() /
                ("correlation_traj_" + test_name + "_" + std::to_string(stamp));
    std::filesystem::create_directories(test_dir_);
  }

  void TearDown() override {
    std::error_code err_code;
    std::filesystem::remove_all(test_dir_, err_code);
  }

  [[nodiscard]] std::string testFile(std::string_view name) const {
    return (test_dir_ / name).string();
  }

private:
  std::filesystem::path test_dir_;
};
} // namespace

// --- Unitary Tests: Constructors & Basic Accessors ---

TEST_F(TrajectoryTests, DefaultConstructorInitializesCorrectly) {
  Trajectory traj;
  EXPECT_EQ(traj.getFrameCount(), 0);
  EXPECT_DOUBLE_EQ(traj.getTimeStep(), 1.0);
  EXPECT_TRUE(traj.getFrames().empty());
}

TEST_F(TrajectoryTests, ParameterizedConstructorSetsFramesAndTimestep) {
  std::vector<Cell> frames;
  frames.push_back(createSimpleFrame(0.0, 0.0, 0.0));
  frames.push_back(createSimpleFrame(1.0, 1.0, 1.0));

  Trajectory const traj(frames, 0.5);

  EXPECT_EQ(traj.getFrameCount(), 2);
  EXPECT_DOUBLE_EQ(traj.getTimeStep(), 0.5);
}

TEST_F(TrajectoryTests, AccessorsWorkCorrectly) {
  Trajectory traj;
  traj.setTimeStep(2.0);
  EXPECT_DOUBLE_EQ(traj.getTimeStep(), 2.0);

  Cell const frame = createSimpleFrame(0, 0, 0);
  traj.addFrame(frame);
  EXPECT_EQ(traj.getFrameCount(), 1);
}

// --- Unitary Tests: Frame Management ---

TEST_F(TrajectoryTests, AddFrameAddsFrameToTrajectory) {
  Trajectory traj;
  Cell const frame = createSimpleFrame(1.0, 2.0, 3.0);
  traj.addFrame(frame);

  ASSERT_EQ(traj.getFrameCount(), 1);
  EXPECT_NEAR(traj.getFrames()[0].atoms()[0].position().x(), 1.0, 1e-9);
}

TEST_F(TrajectoryTests, AddFrameThrowsOnAtomCountMismatch) {
  Trajectory traj;
  traj.addFrame(createSimpleFrame(0, 0, 0));
  Cell bad_frame({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  bad_frame.addAtom("H", {0, 0, 0});
  bad_frame.addAtom("H", {1, 1, 1});
  EXPECT_THROW(traj.addFrame(bad_frame), std::runtime_error);
}

TEST_F(TrajectoryTests, AddFrameThrowsOnElementMismatch) {
  Trajectory traj;
  traj.addFrame(createSimpleFrame(0, 0, 0));
  Cell bad_frame({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  bad_frame.addAtom("O", {0, 0, 0});
  EXPECT_THROW(traj.addFrame(bad_frame), std::runtime_error);
}

TEST_F(TrajectoryTests, AddFrameThrowsOnAtomOrderMismatch) {
  Trajectory traj;
  Cell frame_1({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_1.addAtom("H", {0, 0, 0});
  frame_1.addAtom("O", {1, 1, 1});
  traj.addFrame(frame_1);

  Cell frame_2({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_2.addAtom("O", {1, 1, 1});
  frame_2.addAtom("H", {0, 0, 0});
  EXPECT_THROW(traj.addFrame(frame_2), std::runtime_error);
}

TEST_F(TrajectoryTests, AddFrameThrowsOnElementCountMismatch) {
  Trajectory traj;
  Cell frame_1({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_1.addAtom("H", {0, 0, 0});
  frame_1.addAtom("O", {1, 1, 1});
  traj.addFrame(frame_1);

  Cell frame_2({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_2.addAtom("H", {0, 0, 0});
  frame_2.addAtom("H", {1, 1, 1});
  EXPECT_THROW(traj.addFrame(frame_2), std::runtime_error);
}

// --- Unitary Tests: Deduplication ---

TEST_F(TrajectoryTests, RemoveDuplicatedFrames) {
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(1, 1, 1),
  };
  Trajectory traj;
  for (const auto &frame : frames) {
    // AddFrame doesn't deduplicate automatically, but Trajectory(vector) does.
    // Let's test the explicit call.
    traj.getFrames().push_back(frame);
  }
  EXPECT_EQ(traj.getFrameCount(), 3);
  traj.removeDuplicatedFrames();
  EXPECT_EQ(traj.getFrameCount(), 2);
}

TEST_F(TrajectoryTests, RemovesConsecutiveTriplicates) {
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(0, 0, 0),
  };
  Trajectory const traj(frames, 1.0);
  EXPECT_EQ(traj.getFrameCount(), 1);
}

TEST_F(TrajectoryTests, HandlesNoDuplicates) {
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(1, 1, 1),
  };
  Trajectory const traj(frames, 1.0);
  EXPECT_EQ(traj.getFrameCount(), 2);
}

TEST_F(TrajectoryTests, HandlesAllDuplicates) {
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(0, 0, 0),
  };
  Trajectory const traj(frames, 1.0);
  EXPECT_EQ(traj.getFrameCount(), 1);
}

// --- Unitary Tests: Physics & State ---

TEST_F(TrajectoryTests, CalculateVelocitiesComputesCorrectVelocities) {
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(1, 0, 0),
      createSimpleFrame(2, 0, 0),
  };
  Trajectory traj(frames, 1.0);
  traj.calculateVelocities();
  EXPECT_NEAR(traj.getFrame(0).atomVelocity(0).x(), 1.0, 1e-6);
}

TEST_F(TrajectoryTests, CalculateVelocitiesHandlesPBC) {
  Cell frame_1({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_1.addAtom("H", {9.0, 5.0, 5.0});
  Cell frame_2({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_2.addAtom("H", {1.0, 5.0, 5.0});
  Trajectory traj({frame_1, frame_2}, 1.0);
  traj.calculateVelocities();
  EXPECT_NEAR(traj.getFrame(0).atomVelocity(0).x(), 2.0, 1e-6);
}

TEST_F(TrajectoryTests, SetBondCutoffsManuallyWorks) {
  Trajectory traj;
  traj.setBondCutoffs({
      {
          {.min_sq = static_cast<real_t>(0.36), .max_sq = 2.25},
          {.min_sq = static_cast<real_t>(0.49), .max_sq = 4.0},
      },
      {
          {.min_sq = static_cast<real_t>(0.49), .max_sq = 4.0},
          {.min_sq = static_cast<real_t>(0.64), .max_sq = 6.25},
      },
  });
  EXPECT_NEAR(traj.getMinBondCutoffSQ(0, 0), 0.36, 1e-5);
  EXPECT_NEAR(traj.getBondCutoffSQ(0, 0), 2.25, 1e-5);
  EXPECT_NEAR(traj.getMinBondCutoff(0, 0), 0.6, 1e-5);
  EXPECT_NEAR(traj.getBondCutoff(0, 0), 1.5, 1e-5);
  EXPECT_NEAR(traj.getMinBondCutoffSQ(1, 1), 0.64, 1e-5);
  EXPECT_NEAR(traj.getBondCutoffSQ(1, 1), 6.25, 1e-5);
}

TEST_F(TrajectoryTests, SetBondCutoffsThrowsWhenMinGreaterThanMax) {
  Trajectory traj;
  // min_sq (4.0) > max_sq (2.25)
  EXPECT_THROW(traj.setBondCutoffs({{{4.0, 2.25}}}), std::invalid_argument);
}

TEST_F(TrajectoryTests, SetBondCutoffsThrowsWhenBoundsNegative) {
  Trajectory traj;
  EXPECT_THROW(traj.setBondCutoffs({{{static_cast<real_t>(-0.1), 2.25}}}), std::invalid_argument);
  EXPECT_THROW(traj.setBondCutoffs({{{static_cast<real_t>(0.1), -2.25}}}), std::invalid_argument);
}

TEST_F(TrajectoryTests, PrecomputeBondCutoffsCalculatesCorrectly) {
  Cell frame({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame.addAtom("H", {0, 0, 0});
  frame.addAtom("O", {1.0, 0, 0});
  Trajectory const traj({frame}, 1.0);
  traj.precomputeBondCutoffs();

  real_t const r_h = correlation::physics::getCovalentRadius("H");
  real_t const r_o = correlation::physics::getCovalentRadius("O");

  // H-H pair
  real_t const expected_hh_min = (r_h + r_h) * static_cast<real_t>(0.6);
  real_t const expected_hh_max = (r_h + r_h) * static_cast<real_t>(1.3);
  EXPECT_NEAR(traj.getMinBondCutoff(0, 0), expected_hh_min, 1e-5);
  EXPECT_NEAR(traj.getBondCutoff(0, 0), expected_hh_max, 1e-5);
  EXPECT_LT(traj.getMinBondCutoff(0, 0), traj.getBondCutoff(0, 0));

  // H-O pair
  real_t const expected_ho_min = (r_h + r_o) * static_cast<real_t>(0.6);
  real_t const expected_ho_max = (r_h + r_o) * static_cast<real_t>(1.3);
  EXPECT_NEAR(traj.getMinBondCutoff(0, 1), expected_ho_min, 1e-5);
  EXPECT_NEAR(traj.getBondCutoff(0, 1), expected_ho_max, 1e-5);
  EXPECT_LT(traj.getMinBondCutoff(0, 1), traj.getBondCutoff(0, 1));
}

TEST_F(TrajectoryTests, CalculateVelocitiesDoesNotCrashOnEmptyTrajectory) {
  Trajectory traj;
  EXPECT_NO_THROW(traj.calculateVelocities());
}

// --- I/O Integration Tests ---

TEST_F(TrajectoryTests, ParseEnergyFromArc) {
  std::string const filename = testFile("energy_test.arc");
  std::ofstream out(filename);
  out << "!BIOSYM archive 3\nPBC=ON\n                                      -12345.6789\n!DATE\nPBC 10.0 10.0 10.0 90.0 90.0 90.0\nHe 0.0 0.0 0.0 XXXX 1 xx He 0.0\nend\nend\n";
  out.close();
  auto traj = correlation::readers::readTrajectory(filename, correlation::readers::FileType::Arc);
  EXPECT_NEAR(traj.getFrames()[0].getEnergy(), -12345.6789,
              correlation::is_single_precision ? 1e-3 : 1e-9);
}

TEST_F(TrajectoryTests, ParseMultipleFramesWithEnergy) {
  std::string const filename = testFile("multi.arc");
  std::ofstream out(filename);
  out << "!BIOSYM archive 3\nPBC=ON\n -100.0\n!DATE\nPBC 10.0 10.0 10.0 90.0 90.0 90.0\nHe 0.0 0.0 0.0 XXXX 1 xx He 0.0\nend\nend\n";
  out << "!BIOSYM archive 3\nPBC=ON\n -200.5\n!DATE\nPBC 10.0 10.0 10.0 90.0 90.0 90.0\nHe 1.0 1.0 1.0 XXXX 1 xx He 0.0\nend\nend\n";
  out.close();
  auto traj = correlation::readers::readTrajectory(filename, correlation::readers::FileType::Arc);
  ASSERT_EQ(traj.getFrameCount(), 2);
  EXPECT_NEAR(traj.getFrames()[0].getEnergy(), -100.0,
              correlation::is_single_precision ? 1e-4 : 1e-9);
  EXPECT_NEAR(traj.getFrames()[1].getEnergy(), -200.5,
              correlation::is_single_precision ? 1e-4 : 1e-9);
}

TEST_F(TrajectoryTests, CalculateVelocitiesHandlesZeroOrNegativeTimeStep) {
  std::vector<Cell> frames = {createSimpleFrame(0, 0, 0), createSimpleFrame(1, 0, 0)};

  // Set pre-existing velocities to a known non-zero value to verify they're preserved
  frames[0].setAtomVelocity(0, {42.0, 42.0, 42.0});
  frames[1].setAtomVelocity(0, {42.0, 42.0, 42.0});

  Trajectory traj_zero(frames, 0.0);
  traj_zero.calculateVelocities();
  // With zero timestep, calculateVelocities() returns early — pre-existing velocities stay
  EXPECT_DOUBLE_EQ(traj_zero.getFrame(0).atomVelocity(0).x(), 42.0);
  EXPECT_DOUBLE_EQ(traj_zero.getFrame(0).atomVelocity(0).y(), 42.0);

  Trajectory traj_neg(frames, -0.5);
  traj_neg.calculateVelocities();
  // Same for negative timestep — function returns early
  EXPECT_DOUBLE_EQ(traj_neg.getFrame(0).atomVelocity(0).x(), 42.0);
}

TEST_F(TrajectoryTests, ConstructorThrowsOnMismatchedFrames) {
  std::vector<Cell> frames;
  frames.push_back(createSimpleFrame(0.0, 0.0, 0.0));
  Cell bad_frame = createSimpleFrame(1.0, 1.0, 1.0);
  bad_frame.addAtom("O", {2.0, 2.0, 2.0});
  frames.push_back(bad_frame);
  EXPECT_THROW((void)Trajectory(frames, 1.0), std::runtime_error);
}

TEST_F(TrajectoryTests, GetBondCutoffOutOfBoundsReturnsZero) {
  Cell frame({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame.addAtom("H", {0, 0, 0});
  Trajectory const traj({frame}, 1.0);

  EXPECT_DOUBLE_EQ(traj.getBondCutoffSQ(10, 0), 0.0);
  EXPECT_DOUBLE_EQ(traj.getBondCutoff(0, 10), 0.0);
}

TEST_F(TrajectoryTests, LazyTrajectoryLoadingAndAccess) {
  std::string const filename = testFile("lazy_test.xyz");
  std::ofstream out(filename);
  out << "1\nLattice=\"10 0 0 0 10 0 0 0 10\" energy=-1.0\nSi 1.0 1.0 1.0\n";
  out << "1\nLattice=\"10 0 0 0 10 0 0 0 10\" energy=-2.0\nSi 2.0 2.0 2.0\n";
  out << "1\nLattice=\"10 0 0 0 10 0 0 0 10\" energy=-3.0\nSi 3.0 3.0 3.0\n";
  out.close();

  // Load trajectory using XYZReader (which returns a lazy trajectory)
  auto traj = correlation::readers::readTrajectory(filename, correlation::readers::FileType::Xyz);
  EXPECT_EQ(traj.getFrameCount(), 3);

  // Verify that the first frame can be accessed using firstFrame()
  const auto &first = traj.firstFrame();
  EXPECT_EQ(first.atomCount(), 1);
  EXPECT_EQ(first.atoms()[0].element().symbol, "Si");
  EXPECT_DOUBLE_EQ(first.atoms()[0].position().x(), 1.0);

  // Verify that subsequent frames can be accessed using getFrame()
  Cell frame_1 = traj.getFrame(1);
  EXPECT_EQ(frame_1.atomCount(), 1);
  EXPECT_DOUBLE_EQ(frame_1.atoms()[0].position().x(), 2.0);

  Cell frame_2 = traj.getFrame(2);
  EXPECT_EQ(frame_2.atomCount(), 1);
  EXPECT_DOUBLE_EQ(frame_2.atoms()[0].position().x(), 3.0);

  // Materialize and verify
  EXPECT_NO_THROW(traj.removeDuplicatedFrames());
  EXPECT_EQ(traj.getFrameCount(), 3);
  EXPECT_DOUBLE_EQ(traj.getFrames()[1].atoms()[0].position().x(), 2.0);
}

// --- Extreme / Edge-Case Tests ---

TEST_F(TrajectoryTests, FirstFrameThrowsOnEmptyTrajectory) {
  Trajectory const traj;
  EXPECT_THROW((void)traj.firstFrame(), std::runtime_error);
}

TEST_F(TrajectoryTests, GetFrameThrowsOnOutOfRange) {
  Trajectory traj;
  traj.addFrame(createSimpleFrame(0, 0, 0));

  // Valid index
  EXPECT_NO_THROW((void)traj.getFrame(0));

  // Out of range
  EXPECT_THROW((void)traj.getFrame(1), std::out_of_range);
  EXPECT_THROW((void)traj.getFrame(100), std::out_of_range);
}

TEST_F(TrajectoryTests, CalculateVelocitiesSingleFrame) {
  // A single-frame trajectory cannot compute velocities (need at least 2 frames)
  std::vector<Cell> const frames = {createSimpleFrame(5.0, 3.0, 1.0)};
  Trajectory traj(frames, 1.0);
  traj.calculateVelocities();

  // Velocity should remain at default {0,0,0} since there's nothing to diff
  EXPECT_DOUBLE_EQ(traj.getFrame(0).atomVelocity(0).x(), 0.0);
  EXPECT_DOUBLE_EQ(traj.getFrame(0).atomVelocity(0).y(), 0.0);
  EXPECT_DOUBLE_EQ(traj.getFrame(0).atomVelocity(0).z(), 0.0);
}

TEST_F(TrajectoryTests, RemoveDuplicatedFramesCounter) {
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0), createSimpleFrame(0, 0, 0), // dup
      createSimpleFrame(0, 0, 0),                             // dup
      createSimpleFrame(1, 1, 1), createSimpleFrame(1, 1, 1), // dup
  };
  Trajectory const traj(frames, 1.0);

  // Constructor deduplicates: 5 frames → 2 unique
  EXPECT_EQ(traj.getFrameCount(), 2);
  EXPECT_EQ(traj.getRemovedFrameCount(), 3);
}

TEST_F(TrajectoryTests, RemoveDuplicatedFramesAlternating) {
  // Alternating pattern: no consecutive duplicates
  std::vector<Cell> const frames = {
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(1, 1, 1),
      createSimpleFrame(0, 0, 0),
      createSimpleFrame(1, 1, 1),
  };
  Trajectory const traj(frames, 1.0);

  // No consecutive duplicates, so nothing removed
  EXPECT_EQ(traj.getFrameCount(), 4);
  EXPECT_EQ(traj.getRemovedFrameCount(), 0);
}

TEST_F(TrajectoryTests, FirstFrameConcurrentThreadSafe) {
  std::string const test_file = testFile("lazy_traj.xyz");
  std::ofstream out(test_file);
  out << "1\ncomment\nH 1.0 2.0 3.0\n";
  out << "1\ncomment\nH 4.0 5.0 6.0\n";
  out.close();

  const auto mapped = std::make_shared<MappedFile>(test_file);
  const std::vector<size_t> offsets = {0, 24, 48};
  const auto parser = [](const char *data, size_t size) {
    (void)data;
    (void)size;
    Cell cell({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
    cell.addAtom("H", {1.0, 2.0, 3.0});
    return cell;
  };

  Trajectory const traj(mapped, offsets, parser, 1.0);

  constexpr int NUM_THREADS = 16;
  std::vector<std::thread> workers;
  workers.reserve(NUM_THREADS);

  for (int i = 0; i < NUM_THREADS; ++i) {
    workers.emplace_back([&traj] {
      for (int iter = 0; iter < 100; ++iter) {
        const Cell &frame = traj.firstFrame();
        EXPECT_EQ(frame.atomCount(), 1);
      }
    });
  }

  for (auto &worker : workers) {
    worker.join();
  }
}

TEST_F(TrajectoryTests, TracksLatticeParametersAndVolumePerCell) {
  Cell frame_0({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_0.addAtom("H", {1.0, 1.0, 1.0});

  Cell frame_1({{12.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_1.addAtom("H", {1.0, 1.0, 1.0}); // Same atom coordinates, different box

  Trajectory traj({frame_0, frame_1}, 1.0);

  // Even though atom coordinates are identical, box parameters differ so neither is removed
  EXPECT_EQ(traj.getFrameCount(), 2);
  EXPECT_EQ(traj.getRemovedFrameCount(), 0);

  EXPECT_DOUBLE_EQ(traj.getLatticeParameters(0)[0], 10.0);
  EXPECT_DOUBLE_EQ(traj.getLatticeParameters(1)[0], 12.0);
  EXPECT_NEAR(traj.getVolume(0), 1000.0, 1e-6);
  EXPECT_NEAR(traj.getVolume(1), 1200.0, 1e-6);

  const auto &all_params = traj.getFrameLatticeParameters();
  const auto &all_volumes = traj.getFrameVolumes();
  ASSERT_EQ(all_params.size(), 2);
  ASSERT_EQ(all_volumes.size(), 2);
  EXPECT_DOUBLE_EQ(all_params[0][0], 10.0);
  EXPECT_DOUBLE_EQ(all_params[1][0], 12.0);
  EXPECT_NEAR(all_volumes[0], 1000.0, 1e-6);
  EXPECT_NEAR(all_volumes[1], 1200.0, 1e-6);

  // Add a third frame via addFrame
  Cell frame_2({{8.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  frame_2.addAtom("H", {2.0, 1.0, 1.0});
  traj.addFrame(frame_2);

  EXPECT_EQ(traj.getFrameCount(), 3);
  EXPECT_DOUBLE_EQ(traj.getLatticeParameters(2)[0], 8.0);
  EXPECT_NEAR(traj.getVolume(2), 800.0, 1e-6);
  EXPECT_THROW((void)traj.getLatticeParameters(3), std::out_of_range);
  EXPECT_THROW((void)traj.getVolume(3), std::out_of_range);
}

TEST_F(TrajectoryTests, RenameElementUpdatesMaterializedAndLazyFramesAndBondCutoffs) {
  std::string const filename = testFile("lazy_rename.xyz");
  std::ofstream out(filename);
  out << "2\nLattice=\"10 0 0 0 10 0 0 0 10\"\n1 1.0 1.0 1.0\n2 4.0 4.0 4.0\n";
  out << "2\nLattice=\"10 0 0 0 10 0 0 0 10\"\n1 1.2 1.0 1.0\n2 4.2 4.0 4.0\n";
  out.close();

  auto lazy_traj =
      correlation::readers::readTrajectory(filename, correlation::readers::FileType::Xyz);
  EXPECT_EQ(lazy_traj.getFrameCount(), 2);
  EXPECT_EQ(lazy_traj.firstFrame().elements()[0].symbol, "1");

  EXPECT_TRUE(lazy_traj.renameElement("1", "Cu"));
  EXPECT_TRUE(lazy_traj.renameElement("2", "Zr"));
  EXPECT_EQ(lazy_traj.firstFrame().elements()[0].symbol, "Cu");
  EXPECT_EQ(lazy_traj.firstFrame().elements()[1].symbol, "Zr");

  // Lazy frame retrieval applies remap
  const Cell frame_1 = lazy_traj.getFrame(1);
  EXPECT_EQ(frame_1.atoms()[0].element().symbol, "Cu");
  EXPECT_EQ(frame_1.atoms()[1].element().symbol, "Zr");

  // Bond cutoffs recomputed with Cu and Zr covalent radii
  const real_t r_cu = correlation::physics::getCovalentRadius("Cu");
  const real_t r_zr = correlation::physics::getCovalentRadius("Zr");
  EXPECT_NEAR(lazy_traj.getBondCutoff(0, 1), (r_cu + r_zr) * static_cast<real_t>(1.3), 1e-4);

  // Materialized frames also retain remapped species
  EXPECT_EQ(lazy_traj.getFrames()[1].atoms()[0].element().symbol, "Cu");
  EXPECT_TRUE(lazy_traj.renameElement("Cu", "Al"));
  EXPECT_EQ(lazy_traj.getFrames()[1].atoms()[0].element().symbol, "Al");
}

} // namespace correlation::testing
