/**
 * @file AnalysisModifiersTests.cpp
 * @brief Unit and serialization round-trip tests for v5.3 OVITO-parity pipeline modifiers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/AnalysisModifiers.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineSerializer.hpp"

#include <gtest/gtest.h>
#include <memory>
#include <vector>

namespace correlation::pipeline {
namespace {

core::Trajectory makeThreeFrameTrajectory() {
  std::vector<core::Cell> frames;
  for (int step = 0; step < 3; ++step) {
    core::Cell cell(math::Vector3<real_t>{10.0F, 0.0F, 0.0F},
                    math::Vector3<real_t>{0.0F, 10.0F, 0.0F},
                    math::Vector3<real_t>{0.0F, 0.0F, 10.0F});
    // Atom 0 drifts +4.0 A per step along x (wraps across 10 A boundary on step 2!)
    const float pos0_x = std::fmod(1.0F + 4.0F * static_cast<float>(step), 10.0F);
    cell.addAtom("Si", {pos0_x, 1.0F, 1.0F});
    cell.addAtom("Si", {3.0F, 1.0F, 1.0F});
    cell.setEnergy(static_cast<real_t>(-10.0 - static_cast<double>(step)));
    frames.push_back(std::move(cell));
  }
  return {std::move(frames), 1.0};
}

TEST(AnalysisModifiersTests, DisplacementVectorsAndHistogramAndSpatialBinning) {
  const auto traj = makeThreeFrameTrajectory();
  PipelineEngine engine;
  engine.append(std::make_shared<DisplacementVectorsModifier>());
  engine.append(std::make_shared<HistogramModifier>(
      HistogramModifierParams{.property_name = "Displacement Magnitude", .num_bins = 10}));
  engine.append(std::make_shared<SpatialBinningModifier>(
      SpatialBinningParams{.property_name = "Displacement Magnitude", .axis = 0, .num_bins = 5}));

  const auto state = engine.evaluateFrame(traj, 1U);
  const auto *mag = state.cell().properties().find("Displacement Magnitude");
  ASSERT_NE(mag, nullptr);
  const auto mag_span = mag->asFloat32();
  EXPECT_NEAR(mag_span[0], 4.0F, 1e-4F);
  EXPECT_NEAR(mag_span[1], 0.0F, 1e-4F);
  EXPECT_EQ(state.arrows().size(), 2U);

  ASSERT_TRUE(state.hasTable("histogram"));
  EXPECT_EQ(state.tables().at("histogram").rowCount(), 10U);
  ASSERT_TRUE(state.hasTable("spatial_binning"));
  EXPECT_EQ(state.tables().at("spatial_binning").rowCount(), 5U);
}

TEST(AnalysisModifiersTests, CreateBondsCountsPairs) {
  core::Cell cell(math::Vector3<real_t>{10.0F, 0.0F, 0.0F},
                  math::Vector3<real_t>{0.0F, 10.0F, 0.0F},
                  math::Vector3<real_t>{0.0F, 0.0F, 10.0F});
  cell.addAtom("Si", {0.0F, 0.0F, 0.0F});
  cell.addAtom("Si", {2.35F, 0.0F, 0.0F});
  cell.addAtom("Si", {6.0F, 0.0F, 0.0F});

  PipelineEngine engine;
  engine.append(std::make_shared<CreateBondsModifier>(CreateBondsParams{.uniform_cutoff = 2.8}));
  const auto state = engine.evaluate(cell);

  const auto *bond_col = state.cell().properties().find("Bond Count");
  ASSERT_NE(bond_col, nullptr);
  const auto counts = bond_col->asInt32();
  EXPECT_EQ(counts[0], 1);
  EXPECT_EQ(counts[1], 1);
  EXPECT_EQ(counts[2], 0);
  EXPECT_EQ(state.getAttribute<std::int64_t>("bonds.total_count").value_or(0), 1);
}

TEST(AnalysisModifiersTests, UnwrapTimeAveragingAndTimeSeriesWorkAcrossTrajectory) {
  const auto traj = makeThreeFrameTrajectory();
  PipelineEngine engine;
  engine.append(std::make_shared<UnwrapTrajectoriesModifier>());
  engine.append(
      std::make_shared<TimeAveragingModifier>(TimeAveragingParams{.property_name = "Energy"}));
  engine.append(std::make_shared<TimeSeriesModifier>(TimeSeriesParams{.quantity = "Energy"}));

  const auto state = engine.evaluateFrame(traj, 2U);
  // Step 0: x=1, Step 1: x=5 (+4), Step 2: x=9 (+4) -> unwrapped x = 9.0
  EXPECT_NEAR(state.cell().atoms()[0].position().x(), 9.0F, 1e-4F);
  EXPECT_NEAR(state.getAttribute<double>("time_avg.mean").value_or(0.0), -11.0, 1e-6);

  ASSERT_TRUE(state.hasTable("time_series"));
  const auto &series = state.tables().at("time_series");
  ASSERT_EQ(series.rowCount(), 3U);
  EXPECT_NEAR(series.columns.at("Energy")[0], -10.0, 1e-6);
  EXPECT_NEAR(series.columns.at("Energy")[2], -12.0, 1e-6);
}

TEST(AnalysisModifiersTests, VoronoiAnalysisConservesTotalVolumeAndPopulatesTable) {
  core::Cell cell({10.0F, 10.0F, 10.0F, 90.0F, 90.0F, 90.0F});
  // 2x2x2 simple cubic lattice of 8 atoms in 10x10x10 A^3 -> each Voronoi volume = 125 A^3
  for (int ix = 0; ix < 2; ++ix) {
    for (int iy = 0; iy < 2; ++iy) {
      for (int iz = 0; iz < 2; ++iz) {
        cell.addAtom("Si",
                     {2.5F + 5.0F * static_cast<float>(ix), 2.5F + 5.0F * static_cast<float>(iy),
                      2.5F + 5.0F * static_cast<float>(iz)});
      }
    }
  }

  PipelineEngine engine;
  engine.append(std::make_shared<VoronoiAnalysisModifier>());
  const auto state = engine.evaluate(cell);

  ASSERT_NE(state.cell().properties().find("Voronoi Volume"), nullptr);
  ASSERT_NE(state.cell().properties().find("Voronoi Coordination"), nullptr);
  ASSERT_TRUE(state.hasTable("voronoi"));
  EXPECT_EQ(state.tables().at("voronoi").rowCount(), 8U);

  const double total_vol = state.getAttribute<double>("voronoi.total_volume").value_or(0.0);
  EXPECT_NEAR(total_vol, static_cast<double>(cell.volume()), 1e-2);
  EXPECT_NEAR(state.getAttribute<double>("voronoi.mean_volume").value_or(0.0), 125.0, 1e-2);
  EXPECT_NEAR(state.getAttribute<double>("voronoi.mean_coordination").value_or(0.0), 6.0, 1e-2);
}

TEST(AnalysisModifiersTests, ClusterAnalysisGroupsPeriodicClustersAndComputesRg) {
  core::Cell cell({20.0F, 20.0F, 20.0F, 90.0F, 90.0F, 90.0F});
  // Cluster 1 (3 atoms): (1,1,1), (2.5,1,1), (19.5,1,1) across PBC
  cell.addAtom("Si", {1.0F, 1.0F, 1.0F});
  cell.addAtom("Si", {2.5F, 1.0F, 1.0F});
  cell.addAtom("Si", {19.5F, 1.0F, 1.0F});
  // Cluster 2 (1 isolated atom): (10,10,10)
  cell.addAtom("Si", {10.0F, 10.0F, 10.0F});

  PipelineEngine engine;
  engine.append(
      std::make_shared<ClusterAnalysisModifier>(ClusterAnalysisParams{.cutoff = 2.0}));
  const auto state = engine.evaluate(cell);

  ASSERT_NE(state.cell().properties().find("Cluster"), nullptr);
  ASSERT_NE(state.cell().properties().find("Cluster Size"), nullptr);
  ASSERT_TRUE(state.hasTable("clusters"));

  EXPECT_DOUBLE_EQ(state.getAttribute<double>("cluster.count").value_or(0.0), 2.0);
  EXPECT_DOUBLE_EQ(state.getAttribute<double>("cluster.largest_size").value_or(0.0), 3.0);

  const auto &tbl = state.tables().at("clusters");
  ASSERT_EQ(tbl.rowCount(), 2U);
  EXPECT_DOUBLE_EQ(tbl.columns.at("size")[0], 3.0);
  EXPECT_DOUBLE_EQ(tbl.columns.at("size")[1], 1.0);
  EXPECT_GT(tbl.columns.at("rg")[0], 0.5);
  EXPECT_NEAR(tbl.columns.at("rg")[1], 0.0, 1e-6);
}

TEST(AnalysisModifiersTests, SerializerRoundTripsAllNineModifiers) {
  PipelineEngine engine;
  engine.append(std::make_shared<DisplacementVectorsModifier>());
  engine.append(std::make_shared<CreateBondsModifier>());
  engine.append(std::make_shared<HistogramModifier>());
  engine.append(std::make_shared<SpatialBinningModifier>());
  engine.append(std::make_shared<UnwrapTrajectoriesModifier>());
  engine.append(std::make_shared<TimeAveragingModifier>());
  engine.append(std::make_shared<TimeSeriesModifier>());
  engine.append(std::make_shared<VoronoiAnalysisModifier>(
      VoronoiAnalysisParams{.use_radical = true, .table_name = "voro_tbl"}));
  engine.append(std::make_shared<ClusterAnalysisModifier>(
      ClusterAnalysisParams{.cutoff = 2.8, .sort_by_size = true, .only_selected = true}));

  const std::string json = PipelineSerializer::toJson(engine, "traj.xyz", 1U);
  const auto parsed = PipelineSerializer::fromJson(json);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  ASSERT_EQ(parsed.value().modifiers.size(), 9U);
  EXPECT_EQ(parsed.value().modifiers[0]->typeId(), "analysis.displacement_vectors");
  EXPECT_EQ(parsed.value().modifiers[7]->typeId(), "analysis.voronoi");
  EXPECT_EQ(parsed.value().modifiers[8]->typeId(), "analysis.cluster");
}

} // namespace
} // namespace correlation::pipeline
