// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "analysis/DistributionFunctions.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "calculators/spatial/ClusterCalculator.hpp"
#include "core/Cell.hpp"
#include <gtest/gtest.h>

using namespace correlation::calculators;
using namespace correlation::analysis;
using correlation::real_t;

namespace {
void verifyChainClusterDistribution(const DistributionFunctions &dists) {
  const auto &hist = dists.getHistogram("cluster_size");
  EXPECT_EQ(hist.bins.size(), 10);
  const auto &total = hist.partials.at("Total");

  for (size_t i = 0; i < 9; ++i) {
    EXPECT_DOUBLE_EQ(total[i], 0.0);
  }
  EXPECT_DOUBLE_EQ(total[9], 1.0); // One cluster of size 10
}
} // namespace

TEST(ClusterCalculatorTests, BasicClustering) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({20.0, 20.0, 20.0, 90.0, 90.0, 90.0});

  // Cluster 1: 3 atoms
  cell.addAtom("Ar", {2.0, 2.0, 2.0});
  cell.addAtom("Ar", {2.0, 3.0, 2.0}); // Distance 1.0 from atom 0
  cell.addAtom("Ar", {3.0, 2.0, 2.0}); // Distance 1.0 from atom 0

  // Cluster 2: 2 atoms
  cell.addAtom("Ar", {7.0, 7.0, 7.0});
  cell.addAtom("Ar", {7.0, 8.0, 7.0}); // Distance 1.0 from atom 3

  // Cluster 3: 1 atom
  cell.addAtom("Ar", {15.0, 15.0, 15.0});

  DistributionFunctions dists(cell);
  AnalysisSettings const settings;

  real_t const cutoff = 1.5;
  StructureAnalyzer const analyzer(
      cell, cutoff,
      {{{.min_sq = static_cast<real_t>(0.36), .max_sq = static_cast<real_t>(cutoff * cutoff)}}},
      false);
  dists.setStructureAnalyzer(&analyzer);

  ClusterCalculator const calc;
  calc.calculateFrame(dists, settings);

  const auto &hist = dists.getHistogram("cluster_size");
  EXPECT_NO_THROW((void)dists.getHistogram("Cluster Size"));
  // Max size is 3, so bins should be [1, 2, 3]
  ASSERT_EQ(hist.bins.size(), 3);
  EXPECT_DOUBLE_EQ(hist.bins[0], 1.0);
  EXPECT_DOUBLE_EQ(hist.bins[1], 2.0);
  EXPECT_DOUBLE_EQ(hist.bins[2], 3.0);

  EXPECT_TRUE(hist.partials.contains("Total"));

  const auto &total = hist.partials.at("Total");
  ASSERT_EQ(total.size(), 3);
  EXPECT_DOUBLE_EQ(total[0], 1.0); // One cluster of size 1
  EXPECT_DOUBLE_EQ(total[1], 1.0); // One cluster of size 2
  EXPECT_DOUBLE_EQ(total[2], 1.0); // One cluster of size 3
}

TEST(ClusterCalculatorTests, SingleGiantCluster) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});

  // Create a chain of 10 atoms
  for (int i = 0; i < 10; ++i) {
    cell.addAtom("C", {static_cast<real_t>(i) * static_cast<real_t>(1.0) + static_cast<real_t>(0.5),
                       5.0, 5.0});
  }

  DistributionFunctions dists(cell);
  AnalysisSettings const settings;

  real_t const cutoff = 1.5;
  StructureAnalyzer const analyzer(
      cell, cutoff,
      {{{.min_sq = static_cast<real_t>(0.36), .max_sq = static_cast<real_t>(cutoff * cutoff)}}},
      false);
  dists.setStructureAnalyzer(&analyzer);

  ClusterCalculator const calc;
  calc.calculateFrame(dists, settings);

  verifyChainClusterDistribution(dists);
}

TEST(ClusterCalculatorTests, EmptyCell) {
  correlation::core::Cell const cell;
  EXPECT_THROW(DistributionFunctions const dists(cell), std::invalid_argument);
}

TEST(ClusterCalculatorTests, PeriodicBoundaryMergesStraddlingCluster) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
  cell.addAtom("Ar",
               {static_cast<real_t>(0.4), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});
  cell.addAtom("Ar", {static_cast<real_t>(9.6), static_cast<real_t>(5.0),
                      static_cast<real_t>(5.0)}); // 0.8 A apart across PBC

  DistributionFunctions dists(cell);
  AnalysisSettings const settings;
  real_t const cutoff = 1.5;
  StructureAnalyzer const analyzer(
      cell, cutoff,
      {{{.min_sq = static_cast<real_t>(0.1), .max_sq = static_cast<real_t>(cutoff * cutoff)}}},
      false);
  dists.setStructureAnalyzer(&analyzer);

  ClusterCalculator const calc;
  calc.calculateFrame(dists, settings);

  const auto &hist = dists.getHistogram("cluster_size");
  ASSERT_EQ(hist.bins.size(), 2U);
  const auto &total = hist.partials.at("Total");
  EXPECT_DOUBLE_EQ(total[0], 0.0);
  EXPECT_DOUBLE_EQ(total[1], 1.0);
}

TEST(ClusterCalculatorTests, MultiSpeciesClusterMergedAcrossElements) {
  correlation::core::Cell cell;
  cell.setLatticeParameters({12.0, 12.0, 12.0, 90.0, 90.0, 90.0});
  cell.addAtom("Si", {2.0, 2.0, 2.0});
  cell.addAtom("O", {3.5, 2.0, 2.0});
  cell.addAtom("Si", {8.0, 8.0, 8.0});

  DistributionFunctions dists(cell);
  AnalysisSettings const settings;
  real_t const cutoff = 2.0;
  const BondCutoffRange range{.min_sq = static_cast<real_t>(0.1),
                              .max_sq = static_cast<real_t>(cutoff * cutoff)};
  const BondCutoffMatrix cutoffs(2, std::vector<BondCutoffRange>(2, range));
  StructureAnalyzer const analyzer(cell, cutoff, cutoffs, false);
  dists.setStructureAnalyzer(&analyzer);

  ClusterCalculator const calc;
  calc.calculateFrame(dists, settings);

  const auto &hist = dists.getHistogram("cluster_size");
  ASSERT_EQ(hist.bins.size(), 2U);
  const auto &total = hist.partials.at("Total");
  EXPECT_DOUBLE_EQ(total[0], 1.0); // Isolated Si
  EXPECT_DOUBLE_EQ(total[1], 1.0); // Si-O dimer
}
