// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file CoreEdgeCaseTests.cpp
 * @brief Boundary, degenerate-geometry, and error-path tests for core data structures.
 */

#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"
#include "core/Trajectory.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/Precision.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <stdexcept>

namespace correlation::testing {

namespace {

using correlation::real_t;
using correlation::core::Cell;
using correlation::core::NeighborGraph;
using correlation::core::Trajectory;
using correlation::math::Vector3;

constexpr real_t BOX_LEN = static_cast<real_t>(10.0);
constexpr real_t RIGHT_ANGLE = static_cast<real_t>(90.0);

Cell makeCubicBox() {
  return Cell({BOX_LEN, BOX_LEN, BOX_LEN, RIGHT_ANGLE, RIGHT_ANGLE, RIGHT_ANGLE});
}

void expectPositionInsideBox(const Vector3<real_t> &pos) {
  EXPECT_GE(pos.x(), static_cast<real_t>(0.0));
  EXPECT_LT(pos.x(), BOX_LEN);
  EXPECT_GE(pos.y(), static_cast<real_t>(0.0));
  EXPECT_LT(pos.y(), BOX_LEN);
  EXPECT_GE(pos.z(), static_cast<real_t>(0.0));
  EXPECT_LT(pos.z(), BOX_LEN);
}

} // namespace

TEST(CoreEdgeCaseTests, MinimumImageAtExactHalfBoxBoundary) {
  const Cell cell = makeCubicBox();
  const auto half = static_cast<real_t>(5.0);
  const auto wrapped_pos = cell.minimumImage(Vector3<real_t>{half, -half, BOX_LEN});

  EXPECT_TRUE(std::isfinite(wrapped_pos.x()));
  EXPECT_TRUE(std::isfinite(wrapped_pos.y()));
  EXPECT_TRUE(std::isfinite(wrapped_pos.z()));
  EXPECT_LE(std::abs(wrapped_pos.x()), half + static_cast<real_t>(1e-5));
  EXPECT_LE(std::abs(wrapped_pos.y()), half + static_cast<real_t>(1e-5));
  EXPECT_NEAR(static_cast<double>(wrapped_pos.z()), 0.0, 1e-5);
}

TEST(CoreEdgeCaseTests, WrapPositionsHandlesNegativeAndMultiBoxOffsets) {
  Cell cell = makeCubicBox();
  cell.addAtom(
      "Si", {static_cast<real_t>(-0.001), static_cast<real_t>(-25.3), static_cast<real_t>(31.7)});
  cell.addAtom("O", {BOX_LEN, static_cast<real_t>(0.0), -BOX_LEN});
  cell.wrapPositions();

  for (const auto &atom : cell.atoms()) {
    expectPositionInsideBox(atom.position());
  }
}

TEST(CoreEdgeCaseTests, ReplicateRejectsNonPositiveFactors) {
  Cell cell = makeCubicBox();
  cell.addAtom("Si",
               {static_cast<real_t>(1.0), static_cast<real_t>(1.0), static_cast<real_t>(1.0)});

  EXPECT_THROW(static_cast<void>(cell.replicate(0, 1, 1)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(cell.replicate(1, -1, 1)), std::invalid_argument);
  EXPECT_THROW(static_cast<void>(cell.replicate(1, 1, 0)), std::invalid_argument);
}

TEST(CoreEdgeCaseTests, EmptyNeighborGraphQueries) {
  const NeighborGraph graph;
  EXPECT_EQ(graph.nodeCount(), 0U);
  EXPECT_EQ(graph.edgeCount(), 0U);
  EXPECT_TRUE(graph.neighbors().empty());
  EXPECT_TRUE(graph.getNeighbors(0).empty());
}

TEST(CoreEdgeCaseTests, TrajectoryEmptyAndMismatchedAtomCounts) {
  const Trajectory empty_traj;
  EXPECT_EQ(empty_traj.getFrameCount(), 0U);
  EXPECT_THROW(static_cast<void>(empty_traj.getFrame(0)), std::out_of_range);

  Trajectory mixed_traj;
  Cell frame_one = makeCubicBox();
  frame_one.addAtom("Si",
                    {static_cast<real_t>(1.0), static_cast<real_t>(1.0), static_cast<real_t>(1.0)});
  Cell frame_two = makeCubicBox();
  frame_two.addAtom("Si",
                    {static_cast<real_t>(1.0), static_cast<real_t>(1.0), static_cast<real_t>(1.0)});
  frame_two.addAtom("O",
                    {static_cast<real_t>(3.0), static_cast<real_t>(3.0), static_cast<real_t>(3.0)});

  mixed_traj.addFrame(frame_one);
  EXPECT_THROW(mixed_traj.addFrame(frame_two), std::exception);
  EXPECT_EQ(mixed_traj.getFrameCount(), 1U);
}

} // namespace correlation::testing
