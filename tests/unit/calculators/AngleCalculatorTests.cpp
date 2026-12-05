// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "calculators/spatial/AngleCalculator.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"

#include <gtest/gtest.h>
#include <numeric>

namespace correlation::testing {

using namespace correlation::calculators;
using namespace correlation::core;
using correlation::real_t;

TEST(AngleCalculatorTests, ComputesCorrect90DegreeAngle) {
  Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("O", {0.0, 0.0, 0.0});
  cell.addAtom("H", {1.0, 0.0, 0.0});
  cell.addAtom("H", {0.0, 1.0, 0.0});

  NeighborGraph graph(3);
  graph.addDirectedEdge(0, 1, 1.0, {1.0, 0.0, 0.0});
  graph.addDirectedEdge(0, 2, 1.0, {0.0, 1.0, 0.0});

  const auto hist = AngleCalculator::computeHistogram(cell, graph, {.bin_width_deg = 1.0});
  const auto bins = hist.tripletBins(1, 0, 1);
  ASSERT_EQ(bins.size(), 180U);
  EXPECT_EQ(std::accumulate(bins.begin(), bins.end(), uint64_t{0}), 1U);
  EXPECT_EQ(bins[90], 1U);
}

TEST(AngleCalculatorTests, ComputesCorrect180DegreeAngle) {
  Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("O", {5.0, 5.0, 5.0});
  cell.addAtom("H", {6.0, 5.0, 5.0});
  cell.addAtom("H", {4.0, 5.0, 5.0});

  NeighborGraph graph(3);
  graph.addDirectedEdge(0, 1, 1.0, {1.0, 0.0, 0.0});
  graph.addDirectedEdge(0, 2, 1.0, {-1.0, 0.0, 0.0});

  const auto hist = AngleCalculator::computeHistogram(cell, graph, {.bin_width_deg = 1.0});
  const auto bins = hist.tripletBins(1, 0, 1);
  ASSERT_EQ(bins.size(), 180U);
  EXPECT_EQ(std::accumulate(bins.begin(), bins.end(), uint64_t{0}), 1U);
  EXPECT_EQ(bins[179], 1U);
}

TEST(AngleCalculatorTests, ComputesCorrect60DegreeAngle) {
  Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("C", {5.0, 5.0, 5.0});
  cell.addAtom("C", {6.0, 5.0, 5.0});
  cell.addAtom("C", correlation::math::Vector3<real_t>(
                        5.5, static_cast<real_t>(5.0 + std::sqrt(3.0) / 2.0), 5.0));

  NeighborGraph graph(3);
  graph.addDirectedEdge(0, 1, 1.0, {1.0, 0.0, 0.0});
  graph.addDirectedEdge(
      0, 2, 1.0,
      correlation::math::Vector3<real_t>(0.5, static_cast<real_t>(std::sqrt(3.0) / 2.0), 0.0));

  const auto hist = AngleCalculator::computeHistogram(cell, graph, {.bin_width_deg = 1.0});
  const auto bins = hist.tripletBins(0, 0, 0);
  ASSERT_EQ(bins.size(), 180U);
  EXPECT_EQ(std::accumulate(bins.begin(), bins.end(), uint64_t{0}), 1U);
  EXPECT_EQ(bins[59] + bins[60], 1U);
}

TEST(AngleCalculatorTests, SingleNeighborProducesNoAngles) {
  Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("O", {5.0, 5.0, 5.0});
  cell.addAtom("H", {6.0, 5.0, 5.0});

  NeighborGraph graph(2);
  graph.addDirectedEdge(0, 1, 1.0, {1.0, 0.0, 0.0});

  const auto hist = AngleCalculator::computeHistogram(cell, graph, {.bin_width_deg = 1.0});
  EXPECT_EQ(std::accumulate(hist.counts.begin(), hist.counts.end(), uint64_t{0}), 0U);
}

TEST(AngleCalculatorTests, OverlappingAtomsProduceNoAngles) {
  Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("O", {0.0, 0.0, 0.0});
  cell.addAtom("H", {0.0, 0.0, 0.0});
  cell.addAtom("H", {0.0, 0.0, 0.0});

  NeighborGraph graph(3);
  graph.addDirectedEdge(0, 1, 0.0, {0.0, 0.0, 0.0});
  graph.addDirectedEdge(0, 2, 0.0, {0.0, 0.0, 0.0});

  const auto hist = AngleCalculator::computeHistogram(cell, graph, {.bin_width_deg = 1.0});
  EXPECT_EQ(std::accumulate(hist.counts.begin(), hist.counts.end(), uint64_t{0}), 0U);
}

} // namespace correlation::testing
