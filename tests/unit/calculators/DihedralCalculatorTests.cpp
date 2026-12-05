// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "calculators/spatial/DihedralCalculator.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"

#include <gtest/gtest.h>
#include <numeric>

using correlation::real_t;

namespace {
class DihedralCalculatorTests : public ::testing::Test {
public:
  correlation::core::Cell cell;
  correlation::core::NeighborGraph graph;

protected:
  void SetUp() override {
    cell = correlation::core::Cell({20.0, 0.0, 0.0}, {0.0, 20.0, 0.0}, {0.0, 0.0, 20.0});
  }
};
} // namespace

TEST_F(DihedralCalculatorTests, ComputesCorrect90DegreeDihedral) {
  cell.addAtom("C", {1.0, 0.0, 0.0}); // A
  cell.addAtom("C", {0.0, 0.0, 0.0}); // B
  cell.addAtom("C", {0.0, 1.0, 0.0}); // C
  cell.addAtom("C", {0.0, 1.0, 1.0}); // D

  graph = correlation::core::NeighborGraph(4);
  graph.addDirectedEdge(0, 1, 1.0, cell.atoms()[1].position() - cell.atoms()[0].position());
  graph.addDirectedEdge(1, 0, 1.0, cell.atoms()[0].position() - cell.atoms()[1].position());
  graph.addDirectedEdge(1, 2, 1.0, cell.atoms()[2].position() - cell.atoms()[1].position());
  graph.addDirectedEdge(2, 1, 1.0, cell.atoms()[1].position() - cell.atoms()[2].position());
  graph.addDirectedEdge(2, 3, 1.0, cell.atoms()[3].position() - cell.atoms()[2].position());
  graph.addDirectedEdge(3, 2, 1.0, cell.atoms()[2].position() - cell.atoms()[3].position());

  const auto hist = correlation::calculators::DihedralCalculator::computeHistogram(
      cell, graph, {.bin_width_deg = 1.0});
  const auto bins = hist.quadrupletBins(0, 0, 0, 0);
  ASSERT_EQ(bins.size(), 360U);
  EXPECT_EQ(std::accumulate(bins.begin(), bins.end(), uint64_t{0}), 1U);
  // +90 deg -> bin (90 - (-180)) = 270
  EXPECT_EQ(bins[270], 1U);
}

TEST_F(DihedralCalculatorTests, ComputesCorrect0DegreeDihedral) {
  cell.addAtom("C", {1.0, 1.0, 0.0});  // A
  cell.addAtom("C", {0.0, 1.0, 0.0});  // B
  cell.addAtom("C", {0.0, -1.0, 0.0}); // C
  cell.addAtom("C", {1.0, -1.0, 0.0}); // D

  graph = correlation::core::NeighborGraph(4);
  graph.addDirectedEdge(0, 1, 1.0, cell.atoms()[1].position() - cell.atoms()[0].position());
  graph.addDirectedEdge(1, 0, 1.0, cell.atoms()[0].position() - cell.atoms()[1].position());
  graph.addDirectedEdge(1, 2, 2.0, cell.atoms()[2].position() - cell.atoms()[1].position());
  graph.addDirectedEdge(2, 1, 2.0, cell.atoms()[1].position() - cell.atoms()[2].position());
  graph.addDirectedEdge(2, 3, 1.0, cell.atoms()[3].position() - cell.atoms()[2].position());
  graph.addDirectedEdge(3, 2, 1.0, cell.atoms()[2].position() - cell.atoms()[3].position());

  const auto hist = correlation::calculators::DihedralCalculator::computeHistogram(
      cell, graph, {.bin_width_deg = 1.0});
  const auto bins = hist.quadrupletBins(0, 0, 0, 0);
  ASSERT_EQ(bins.size(), 360U);
  EXPECT_EQ(std::accumulate(bins.begin(), bins.end(), uint64_t{0}), 1U);
  // 0 deg -> bin (0 - (-180)) = 180
  EXPECT_EQ(bins[180], 1U);
}

TEST_F(DihedralCalculatorTests, ComputesCorrect180DegreeDihedral) {
  cell.addAtom("C", {1.0, 1.0, 0.0});   // A
  cell.addAtom("C", {0.0, 1.0, 0.0});   // B
  cell.addAtom("C", {0.0, -1.0, 0.0});  // C
  cell.addAtom("C", {-1.0, -1.0, 0.0}); // D

  graph = correlation::core::NeighborGraph(4);
  graph.addDirectedEdge(0, 1, 1.0, cell.atoms()[1].position() - cell.atoms()[0].position());
  graph.addDirectedEdge(1, 0, 1.0, cell.atoms()[0].position() - cell.atoms()[1].position());
  graph.addDirectedEdge(1, 2, 2.0, cell.atoms()[2].position() - cell.atoms()[1].position());
  graph.addDirectedEdge(2, 1, 2.0, cell.atoms()[1].position() - cell.atoms()[2].position());
  graph.addDirectedEdge(2, 3, 1.0, cell.atoms()[3].position() - cell.atoms()[2].position());
  graph.addDirectedEdge(3, 2, 1.0, cell.atoms()[2].position() - cell.atoms()[3].position());

  const auto hist = correlation::calculators::DihedralCalculator::computeHistogram(
      cell, graph, {.bin_width_deg = 1.0});
  const auto bins = hist.quadrupletBins(0, 0, 0, 0);
  ASSERT_EQ(bins.size(), 360U);
  EXPECT_EQ(std::accumulate(bins.begin(), bins.end(), uint64_t{0}), 1U);
  // +-180 deg -> bin 359
  EXPECT_EQ(bins[359], 1U);
}

TEST_F(DihedralCalculatorTests, HandlesCoincidentCentralBondSafely) {
  cell.addAtom("C", {1.0, 0.0, 0.0}); // A
  cell.addAtom("C", {0.0, 0.0, 0.0}); // B
  cell.addAtom("C", {0.0, 0.0, 0.0}); // C
  cell.addAtom("C", {0.0, 0.0, 1.0}); // D

  graph = correlation::core::NeighborGraph(4);
  graph.addDirectedEdge(0, 1, 1.0, {-1.0, 0.0, 0.0});
  graph.addDirectedEdge(1, 0, 1.0, {1.0, 0.0, 0.0});
  graph.addDirectedEdge(1, 2, 0.0, {0.0, 0.0, 0.0});
  graph.addDirectedEdge(2, 1, 0.0, {0.0, 0.0, 0.0});
  graph.addDirectedEdge(2, 3, 1.0, {0.0, 0.0, 1.0});
  graph.addDirectedEdge(3, 2, 1.0, {0.0, 0.0, -1.0});

  const auto hist = correlation::calculators::DihedralCalculator::computeHistogram(
      cell, graph, {.bin_width_deg = 1.0});
  EXPECT_EQ(std::accumulate(hist.counts.begin(), hist.counts.end(), uint64_t{0}), 0U);
}

TEST_F(DihedralCalculatorTests, HandlesEmptyCellSafely) {
  const correlation::core::Cell empty_cell;
  const correlation::core::NeighborGraph empty_graph(0);
  const auto hist = correlation::calculators::DihedralCalculator::computeHistogram(
      empty_cell, empty_graph, {.bin_width_deg = 2.0});
  EXPECT_EQ(hist.num_elements, 0U);
  EXPECT_TRUE(hist.counts.empty());
}
