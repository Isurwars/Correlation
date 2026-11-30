// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "analysis/StructureAnalyzer.hpp"
#include "calculators/spatial/RDCalculator.hpp"
#include "core/NeighborGraph.hpp"
#include "core/Trajectory.hpp"
#include "readers/FileReader.hpp"

#include <fstream>
#include <gtest/gtest.h>

#include "../../DataRequirement.hpp"

using correlation::real_t;

namespace correlation::analysis {

namespace {
class RDCalculatorTests : public ::testing::Test {
public:
  correlation::core::NeighborGraph graph;

protected:
  void SetUp() override {
    // Generate a simple triangle (3-ring)
    graph = correlation::core::NeighborGraph(3);
    graph.addDirectedEdge(0, 1, 1.0, {1, 0, 0});
    graph.addDirectedEdge(1, 0, 1.0, {-1, 0, 0});

    graph.addDirectedEdge(1, 2, 1.0, {0, 1, 0});
    graph.addDirectedEdge(2, 1, 1.0, {0, -1, 0});

    graph.addDirectedEdge(2, 0, static_cast<real_t>(1.414), {-1, -1, 0});
    graph.addDirectedEdge(0, 2, static_cast<real_t>(1.414), {1, 1, 0});
  }
};
} // namespace

TEST_F(RDCalculatorTests, ComputeMotif) {
  const size_t max_ring_size = 5;
  Histogram f_motif = correlation::calculators::RDCalculator::calculate(graph, max_ring_size);

  EXPECT_EQ(f_motif.x_label, "Ring Size");
  EXPECT_EQ(f_motif.bins.size(), 3);

  // Check bins are up to 5
  EXPECT_EQ(f_motif.bins[0], 3.0);
  EXPECT_EQ(f_motif.bins[1], 4.0);
  EXPECT_EQ(f_motif.bins[2], 5.0);

  auto &partial = f_motif.partials.at("Rings");
  EXPECT_EQ(partial.size(), 3);
  EXPECT_EQ(partial[0], 1.0);
  EXPECT_EQ(partial[1], 0.0);
  EXPECT_EQ(partial[2], 0.0);
}

TEST_F(RDCalculatorTests, InvalidMaxRingSize) {
  EXPECT_THROW(static_cast<void>(correlation::calculators::RDCalculator::calculate(graph, 2)),
               std::invalid_argument);
}

namespace {
std::optional<std::string> resolveCellulosePath() {
  const std::array<std::string, 3> candidates = {
      "../../examples/Cellulose/Cellulose.md",
      "../examples/Cellulose/Cellulose.md",
      "examples/Cellulose/Cellulose.md",
  };
  for (const auto &path : candidates) {
    if (const std::ifstream file(path); file.good()) {
      return path;
    }
  }
  return std::nullopt;
}

void verifyCellulosePartials(const std::vector<real_t> &partial) {
  auto sum_rings = static_cast<real_t>(0.0);
  for (size_t i = 0; i < partial.size(); ++i) {
    if (i == 3) { // Bin 3 corresponds to ring size 6 (since bins start at 3)
      EXPECT_NEAR(partial[i], 1.0, 1e-6) << "Ring size 6 should have all the counts.";
    } else {
      EXPECT_NEAR(partial[i], 0.0, 1e-6) << "Ring size " << (i + 3) << " should be empty.";
    }
    sum_rings += partial[i];
  }
  EXPECT_NEAR(sum_rings, 1.0, 1e-6);
}

void adjustOxygenCutoff(correlation::core::Trajectory &traj) {
  traj.precomputeBondCutoffs();
  auto cutoffs = traj.getBondCutoffs();
  int o_idx = -1;
  const auto &elements = traj.getFrames()[0].elements();
  for (size_t i = 0; i < elements.size(); ++i) {
    if (elements[i].symbol == "O") {
      o_idx = static_cast<int>(i);
      break;
    }
  }
  if (o_idx != -1) {
    cutoffs[o_idx][o_idx].max_sq = static_cast<real_t>(1.45 * 1.45);
  }
  traj.setBondCutoffs(cutoffs);
}
} // namespace

TEST_F(RDCalculatorTests, CelluloseRingDistribution) {
  const auto cellulose_path_opt = resolveCellulosePath();
  if (!cellulose_path_opt.has_value()) {
    correlation::testing::skipOrFailMissingData(
        "Cellulose.md example file not found. Skipping test.");
    return;
  }
  const std::string &cellulose_path = *cellulose_path_opt;

  const correlation::readers::FileType type =
      correlation::readers::determineFileType(cellulose_path);
  correlation::core::Trajectory traj = correlation::readers::readTrajectory(cellulose_path, type);
  if (traj.getFrames().empty()) {
    correlation::testing::skipOrFailMissingData("No frames found in Cellulose.md");
    return;
  }

  adjustOxygenCutoff(traj);

  const correlation::core::Cell frame = traj.getFrames()[0];
  const StructureAnalyzer analyzer(frame, 3.0, traj.getBondCutoffsSQ(), true);
  const correlation::core::NeighborGraph &graph_cellulose = analyzer.neighborGraph();

  const size_t max_ring_size = 10;
  const Histogram f_motif =
      correlation::calculators::RDCalculator::calculate(graph_cellulose, max_ring_size);

  EXPECT_EQ(f_motif.x_label, "Ring Size");
  ASSERT_EQ(f_motif.bins.size(), max_ring_size - 2);

  const auto &partial = f_motif.partials.at("Rings");
  EXPECT_EQ(partial.size(), max_ring_size - 2);

  verifyCellulosePartials(partial);
}

TEST_F(RDCalculatorTests, ComputesFranzblauAndKingSeparately) {
  // Graph: 6-cycle 0-1-2-3-4-5-0 plus node 6 connected to 0 and 2.
  correlation::core::NeighborGraph neighbor_graph(7);
  for (correlation::core::AtomID i = 0; i < 6; ++i) {
    const correlation::core::AtomID next = (i + 1) % 6;
    neighbor_graph.addDirectedEdge(i, next, 1.0, {1.0, 0.0, 0.0});
    neighbor_graph.addDirectedEdge(next, i, 1.0, {-1.0, 0.0, 0.0});
  }
  neighbor_graph.addDirectedEdge(0, 6, 1.0, {0.0, 1.0, 0.0});
  neighbor_graph.addDirectedEdge(6, 0, 1.0, {0.0, -1.0, 0.0});
  neighbor_graph.addDirectedEdge(2, 6, 1.0, {0.0, 1.0, 0.0});
  neighbor_graph.addDirectedEdge(6, 2, 1.0, {0.0, -1.0, 0.0});

  // 1. King calculation: accepts composite 6-ring
  auto king_hist =
      correlation::calculators::RDCalculator::calculate(neighbor_graph, 6, RingType::King);
  auto const &king_raw = king_hist.partials.at("RawCounts");
  // Bins: 3, 4, 5, 6 (indices 0, 1, 2, 3)
  EXPECT_EQ(king_raw[1], 1.0); // 4-ring
  EXPECT_EQ(king_raw[3], 2.0); // 2 composite 6-rings accepted by King

  // 2. Franzblau calculation: rejects composite 6-ring
  auto franzblau_hist =
      correlation::calculators::RDCalculator::calculate(neighbor_graph, 6, RingType::Franzblau);
  auto const &franzblau_raw = franzblau_hist.partials.at("RawCounts");
  EXPECT_EQ(franzblau_raw[1], 1.0); // 4-ring
  EXPECT_EQ(franzblau_raw[3], 0.0); // 6-ring rejected
}

TEST_F(RDCalculatorTests, ComputesBridgedSilicaRingStatistics) {
  correlation::core::Cell silica_ring(std::array<real_t, 6>{20.0, 20.0, 20.0, 90.0, 90.0, 90.0});
  silica_ring.addAtom("Si", {0.0, 0.0, 0.0}); // 0
  silica_ring.addAtom("O", {1.0, 0.0, 0.0});  // 1
  silica_ring.addAtom("Si", {2.0, 0.0, 0.0}); // 2
  silica_ring.addAtom("O", {2.0, 1.0, 0.0});  // 3
  silica_ring.addAtom("Si", {1.0, 2.0, 0.0}); // 4
  silica_ring.addAtom("O", {0.0, 1.0, 0.0});  // 5

  correlation::core::NeighborGraph neighbor_graph(6);
  for (correlation::core::AtomID i = 0; i < 6; ++i) {
    const correlation::core::AtomID next = (i + 1) % 6;
    neighbor_graph.addDirectedEdge(i, next, 1.0, {1.0, 0.0, 0.0});
    neighbor_graph.addDirectedEdge(next, i, 1.0, {-1.0, 0.0, 0.0});
  }

  const correlation::calculators::RDCalculator::RDParams params{
      .max_ring_size = 6,
      .ring_type = RingType::Franzblau,
      .projection_mode = RingProjectionMode::BridgedProjection,
      .network_former = "Si",
      .bridging_element = "O",
      .report_polyhedra_size = true,
  };

  auto hist =
      correlation::calculators::RDCalculator::calculate(neighbor_graph, silica_ring, params);

  EXPECT_EQ(hist.x_unit, "polyhedra");
  EXPECT_EQ(hist.bins[0], 3.0); // Bins: 3, 4, 5, 6

  auto const &raw_counts = hist.partials.at("RawCounts");
  EXPECT_EQ(raw_counts[0], 1.0); // Exactly one 3-former polyhedron ring

  auto const &rings_per_former = hist.partials.at("RingsPerFormer");
  EXPECT_NEAR(rings_per_former[0], 1.0 / 3.0, 1e-5); // 1 ring / 3 Si atoms

  auto const &node_frequency = hist.partials.at("NodeFrequency");
  EXPECT_NEAR(node_frequency[0], 1.0, 1e-5); // (3 Si in ring) / 3 Si atoms = 1.0
}

TEST_F(RDCalculatorTests, ComputesAlternatingSilicaRingStatistics) {
  correlation::core::Cell silica_ring(std::array<real_t, 6>{20.0, 20.0, 20.0, 90.0, 90.0, 90.0});
  silica_ring.addAtom("Si", {0.0, 0.0, 0.0}); // 0
  silica_ring.addAtom("O", {1.0, 0.0, 0.0});  // 1
  silica_ring.addAtom("Si", {2.0, 0.0, 0.0}); // 2
  silica_ring.addAtom("O", {2.0, 1.0, 0.0});  // 3
  silica_ring.addAtom("Si", {1.0, 2.0, 0.0}); // 4
  silica_ring.addAtom("O", {0.0, 1.0, 0.0});  // 5

  correlation::core::NeighborGraph neighbor_graph(6);
  for (correlation::core::AtomID i = 0; i < 6; ++i) {
    const correlation::core::AtomID next = (i + 1) % 6;
    neighbor_graph.addDirectedEdge(i, next, 1.0, {1.0, 0.0, 0.0});
    neighbor_graph.addDirectedEdge(next, i, 1.0, {-1.0, 0.0, 0.0});
  }

  const correlation::calculators::RDCalculator::RDParams params{
      .max_ring_size = 6,
      .ring_type = RingType::Franzblau,
      .projection_mode = RingProjectionMode::AlternatingTracing,
      .network_former = "Si",
      .bridging_element = "O",
      .report_polyhedra_size = true,
  };

  auto hist =
      correlation::calculators::RDCalculator::calculate(neighbor_graph, silica_ring, params);

  EXPECT_EQ(hist.x_unit, "polyhedra");
  // In alternating mode with report_polyhedra_size, bins start at 2 (since 4 atoms = 2 tetrahedra)
  // Bins: 2, 3, 4, 5, 6
  EXPECT_EQ(hist.bins[0], 2.0);
  EXPECT_EQ(hist.bins[1], 3.0);

  auto const &raw_counts = hist.partials.at("RawCounts");
  EXPECT_EQ(raw_counts[0], 0.0); // no 2-former (4-atom) rings
  EXPECT_EQ(raw_counts[1], 1.0); // exactly one 3-former (6-atom) ring
}

} // namespace correlation::analysis

// -------------------------------------------------------------------------- //
// ----------------------------- Main function ------------------------------ //
