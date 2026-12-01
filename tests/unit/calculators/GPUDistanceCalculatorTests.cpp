/**
 * @file GPUDistanceCalculatorTests.cpp
 * @brief Unit tests for unified GPU backend distance calculation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/gpu/GPUBackend.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"

#include <gtest/gtest.h>

using correlation::real_t;

namespace correlation::calculators::gpu {

TEST(GPUDistanceCalculatorTests, HasGPUDeviceCheck) {
  EXPECT_NO_THROW({ [[maybe_unused]] const bool has_dev = GPUBackendFactory::hasHardwareGpu(); });
  EXPECT_TRUE(GPUBackendFactory::bestAvailable().isAvailable());
}

TEST(GPUDistanceCalculatorTests, UnifiedBackendDistanceComputation) {
  correlation::core::Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("Si", {0.0, 0.0, 0.0});
  cell.addAtom("O", {1.5, 0.0, 0.0});

  const auto cutoff_sq = static_cast<real_t>(4.0);
  const correlation::analysis::BondCutoffMatrix bond_cutoffs = {
      {{.min_sq = 0.0, .max_sq = 4.0}, {.min_sq = 0.0, .max_sq = 4.0}},
      {{.min_sq = 0.0, .max_sq = 4.0}, {.min_sq = 0.0, .max_sq = 4.0}},
  };

  RawHistogramTensor out_histograms;
  const DistanceCalculationConfig config{
      .r_max = 2.0,
      .r_bin_width = static_cast<real_t>(0.02),
      .num_bins = 100,
  };
  correlation::core::NeighborGraph out_graph(2);

  GPUBackendFactory::get(GPUBackendKind::CudaHip)
      .computeDistances(cell, cutoff_sq, bond_cutoffs, true, out_graph, &out_histograms, config);

  EXPECT_EQ(out_histograms[0][1][75], static_cast<real_t>(1.0));
  EXPECT_TRUE(
      out_graph.areConnected(correlation::core::AtomIndex{0}, correlation::core::AtomIndex{1}));
  const auto &neighbors = out_graph.getNeighbors(0);
  ASSERT_EQ(neighbors.size(), 1U);
  EXPECT_EQ(neighbors[0].index, 1U);
  EXPECT_NEAR(neighbors[0].distance, 1.5, 1e-4);
}

TEST(GPUDistanceCalculatorTests, PeriodicDistanceAndMinCutoffParity) {
  correlation::core::Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("Si", {0.5, 5.0, 5.0});
  cell.addAtom("Si", {9.5, 5.0, 5.0});

  const auto cutoff_sq = static_cast<real_t>(4.0);
  const correlation::analysis::BondCutoffMatrix bond_cutoffs = {
      {{.min_sq = static_cast<real_t>(0.25), .max_sq = 4.0}},
  };

  RawHistogramTensor out_histograms;
  const DistanceCalculationConfig config{
      .r_max = 2.0,
      .r_bin_width = static_cast<real_t>(0.02),
      .num_bins = 100,
  };
  correlation::core::NeighborGraph out_graph(2);

  GPUBackendFactory::bestAvailable().computeDistances(cell, cutoff_sq, bond_cutoffs, true,
                                                      out_graph, &out_histograms, config);

  EXPECT_EQ(out_histograms[0][0][50], static_cast<real_t>(1.0));
  EXPECT_TRUE(
      out_graph.areConnected(correlation::core::AtomIndex{0}, correlation::core::AtomIndex{1}));
}

TEST(GPUDistanceCalculatorTests, SinglePassDirectHistogramAccumulation) {
  correlation::core::Cell cell({10.0, 0.0, 0.0}, {0.0, 10.0, 0.0}, {0.0, 0.0, 10.0});
  cell.addAtom("Si", {0.0, 0.0, 0.0});
  cell.addAtom("O", {static_cast<real_t>(1.2), 0.0, 0.0});

  const auto cutoff_sq = static_cast<real_t>(4.0);
  const correlation::analysis::BondCutoffMatrix empty_bond_cutoffs;

  RawHistogramTensor out_histograms;
  const DistanceCalculationConfig config{
      .r_max = 2.0,
      .r_bin_width = static_cast<real_t>(0.02),
      .num_bins = 100,
  };
  correlation::core::NeighborGraph out_graph(0);

  GPUBackendFactory::get(GPUBackendKind::CudaHip)
      .computeDistances(cell, cutoff_sq, empty_bond_cutoffs, true, out_graph, &out_histograms,
                        config);

  EXPECT_EQ(out_histograms[0][1][60], static_cast<real_t>(1.0));
  EXPECT_EQ(out_histograms[1][0][60], static_cast<real_t>(1.0));
}

} // namespace correlation::calculators::gpu
