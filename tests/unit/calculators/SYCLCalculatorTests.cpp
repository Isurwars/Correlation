/**
 * @file SYCLCalculatorTests.cpp
 * @brief Unit tests for unified IGPUBackend (SYCL, CUDA/HIP, CPU fallback) dispatch.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/gpu/GPUBackend.hpp"
#include "calculators/gpu/SYCLUtils.hpp"
#include "core/Cell.hpp"
#include "core/NeighborGraph.hpp"

#include <gtest/gtest.h>
#include <numbers>

using correlation::real_t;

namespace correlation::testing {

using correlation::calculators::gpu::GPUBackendFactory;
using correlation::calculators::gpu::GPUBackendKind;

TEST(SYCLCalculatorTests, DeviceDetectionDoesNotCrash) {
  const bool has_gpu = correlation::calculators::sycl_gpu::hasSyclGpuDevice();
  (void)has_gpu;
  EXPECT_EQ(GPUBackendFactory::get(GPUBackendKind::Sycl).kind(), GPUBackendKind::Sycl);
  EXPECT_EQ(GPUBackendFactory::get(GPUBackendKind::CpuFallback).kind(),
            GPUBackendKind::CpuFallback);
  EXPECT_TRUE(GPUBackendFactory::get(GPUBackendKind::CpuFallback).isAvailable());
}

TEST(SYCLCalculatorTests, ComputesDistancesViaSyclBackend) {
  correlation::core::Cell cell({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  cell.addAtom("Si", {0.0, 0.0, 0.0});
  cell.addAtom("Si", {1.0, 0.0, 0.0});

  size_t const num_elements = cell.elements().size();
  correlation::calculators::RawHistogramTensor out_histograms;
  correlation::core::NeighborGraph out_graph(2);
  real_t const cutoff_sq = 4.0;
  correlation::analysis::BondCutoffMatrix const bond_cutoffs = {
      {{.min_sq = static_cast<real_t>(0.36), .max_sq = 2.25}},
  };
  correlation::calculators::DistanceCalculationConfig const hist_config{
      .r_max = 2.0,
      .r_bin_width = static_cast<real_t>(0.02),
      .num_bins = 100,
  };

  GPUBackendFactory::get(GPUBackendKind::Sycl)
      .computeDistances(cell, cutoff_sq, bond_cutoffs, false, out_graph, &out_histograms,
                        hist_config);

  EXPECT_FALSE(out_histograms.empty());
  EXPECT_EQ(out_histograms.size(), num_elements);
}

TEST(SYCLCalculatorTests, ComputesSQViaSyclBackend) {
  correlation::core::Cell cell({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  cell.addAtom("Si", {0.0, 0.0, 0.0});
  cell.addAtom("Si", {1.0, 0.0, 0.0});

  const auto s_q_hist = GPUBackendFactory::get(GPUBackendKind::Sycl)
                            .computeSQ(cell, {
                                                 .q_min = 0.5,
                                                 .q_max = 10.0,
                                                 .q_bin_width = static_cast<real_t>(0.1),
                                             });
  EXPECT_FALSE(s_q_hist.bins.empty());
  EXPECT_GT(s_q_hist.bins.size(), 0U);
}

TEST(SYCLCalculatorTests, ComputesAngleTensorAndHistogramViaSyclBackend) {
  correlation::core::Cell cell({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  cell.addAtom("Si", {0.0, 0.0, 0.0});
  cell.addAtom("Si", {1.0, 0.0, 0.0});
  cell.addAtom("Si", {0.0, 1.0, 0.0});

  correlation::core::NeighborGraph graph(3);
  graph.addDirectedEdge(0, 1, 1.0, {1.0, 0.0, 0.0});
  graph.addDirectedEdge(0, 2, 1.0, {0.0, 1.0, 0.0});

  const auto &backend = GPUBackendFactory::get(GPUBackendKind::Sycl);
  correlation::calculators::AngleTensor angles;
  backend.computeAngles(cell, graph, angles);

  EXPECT_EQ(angles.size(), cell.elements().size());
  EXPECT_FALSE(angles[0][0][0].empty());
  auto const expected_angle = static_cast<real_t>(std::numbers::pi / 2.0);
  EXPECT_NEAR(angles[0][0][0][0], expected_angle, 1e-4);

  const auto angle_hist = backend.computeAngleHistogram(cell, graph,
                                                        {
                                                            .bin_width_deg = 1.0,
                                                            .min_angle_deg = 0.0,
                                                            .max_angle_deg = 180.0,
                                                        });
  EXPECT_FALSE(angle_hist.bins.empty());
  EXPECT_TRUE(angle_hist.partials.contains("Total"));
}

TEST(SYCLCalculatorTests, ComputesXRDViaSyclAndAutoBackends) {
  correlation::core::Cell cell({{10.0, 10.0, 10.0, 90.0, 90.0, 90.0}});
  cell.addAtom("Si", {0.0, 0.0, 0.0});
  cell.addAtom("Si", {1.0, 0.0, 0.0});

  const auto xrd_sycl = GPUBackendFactory::get(GPUBackendKind::Sycl)
                            .computeXRD(cell, {
                                                  .lambda = static_cast<real_t>(1.5406),
                                                  .theta_min = 10.0,
                                                  .theta_max = 80.0,
                                                  .bin_width = 0.5,
                                              });
  EXPECT_FALSE(xrd_sycl.bins.empty());
  EXPECT_EQ(xrd_sycl.x_label, "2θ");

  const auto xrd_auto = GPUBackendFactory::bestAvailable().computeXRD(
      cell, {.lambda = static_cast<real_t>(1.5406), .theta_min = 10.0, .theta_max = 80.0, .bin_width = 0.5});
  EXPECT_FALSE(xrd_auto.bins.empty());
  EXPECT_EQ(xrd_auto.x_label, "2θ");
}

} // namespace correlation::testing
