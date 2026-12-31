/**
 * @file Phase3ModifiersTests.cpp
 * @brief Unit tests for Phase 3 OVITO-Pro modifiers, schema-driven ModifierParamDescriptor,
 *        PhononSceneAdapter, and explicit-trust .corr embedded scripts.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/Phase3Modifiers.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineSerializer.hpp"
#include "render3d/PhononSceneAdapter.hpp"

#include <complex>
#include <gtest/gtest.h>

namespace correlation::pipeline {
namespace {

[[nodiscard]] core::Trajectory makeOscillatingTrajectory() {
  core::Trajectory traj;
  for (int step = 0; step < 3; ++step) {
    core::Cell cell({10.0F, 10.0F, 10.0F, 90.0F, 90.0F, 90.0F});
    const float x_pos = (step == 1) ? 4.0F : 1.0F;
    cell.addAtom("Si", {x_pos, 5.0F, 5.0F});
    cell.addAtom("Si", {7.0F, 5.0F, 5.0F});
    traj.addFrame(cell);
  }
  return traj;
}

TEST(Phase3ModifiersTests, SmoothTrajectoryAndTrajectoryLinesWorkAcrossFrames) {
  const auto traj = makeOscillatingTrajectory();

  PipelineEngine engine;
  auto smooth = std::make_shared<SmoothTrajectoryModifier>(SmoothTrajectoryParams{.window_size = 3});
  auto lines = std::make_shared<TrajectoryLinesModifier>(TrajectoryLinesParams{.stride = 1});
  engine.append(smooth);
  engine.append(lines);

  // Verify schema-driven parameter introspection & update
  const auto params = smooth->describeParams();
  ASSERT_EQ(params.size(), 2U);
  EXPECT_EQ(params[0].key, "window_size");
  EXPECT_TRUE(smooth->setParam("window_size", ModifierParamDescriptor{.int_value = 3}));

  const auto state = engine.evaluateFrame(traj, 1U);
  // Frame 0: x=1, Frame 1: x=4, Frame 2: x=1 -> average x = 2.0
  EXPECT_NEAR(state.cell().atoms()[0].position().x(), 2.0F, 1e-4F);
  // 2 atoms * 2 frame transitions = 4 line segments
  EXPECT_DOUBLE_EQ(state.getAttribute<double>("trajectory_lines.segments").value_or(0.0), 4.0);
  EXPECT_EQ(state.arrows().size(), 4U);
}

TEST(Phase3ModifiersTests, CoordinationAnalysisAndManualSelectionAndSerializerRoundTrip) {
  core::Cell cell({10.0F, 10.0F, 10.0F, 90.0F, 90.0F, 90.0F});
  cell.addAtom("Si", {1.0F, 1.0F, 1.0F});
  cell.addAtom("Si", {3.0F, 1.0F, 1.0F});
  cell.addAtom("Si", {8.0F, 8.0F, 8.0F});

  PipelineEngine engine;
  engine.append(std::make_shared<CoordinationAnalysisModifier>(
      CoordinationAnalysisParams{.cutoff = 2.5, .num_bins = 20}));
  auto manual = std::make_shared<ManualSelectionModifier>(std::vector<std::size_t>{0U, 2U});
  engine.append(manual);

  const auto state = engine.evaluate(cell);
  ASSERT_TRUE(state.hasTable("coordination_rdf"));
  const auto *cn_col = state.cell().properties().find("Coordination");
  ASSERT_NE(cn_col, nullptr);
  EXPECT_EQ(cn_col->asInt32()[0], 1);
  EXPECT_EQ(cn_col->asInt32()[1], 1);
  EXPECT_EQ(cn_col->asInt32()[2], 0);
  EXPECT_DOUBLE_EQ(state.getAttribute<double>("selection.count").value_or(0.0), 2.0);

  // Explicit-trust embedded script round-trip
  PipelineSession session{};
  session.source_path = "si.xyz";
  session.modifiers = engine.modifiers();
  EmbeddedScriptEntry script{};
  script.name = "FilterHighCN";
  script.source = "def modify(frame, state): pass";
  script.digest_fnv1a64 = fnv1a64(script.source);
  script.trusted = true; // Must be reset to false on deserialization!
  session.embedded_scripts.push_back(script);

  const std::string json = PipelineSerializer::toJson(session);
  const auto parsed = PipelineSerializer::fromJson(json);
  ASSERT_TRUE(parsed.has_value()) << parsed.error();
  ASSERT_EQ(parsed->modifiers.size(), 2U);
  ASSERT_EQ(parsed->embedded_scripts.size(), 1U);
  EXPECT_FALSE(parsed->embedded_scripts[0].trusted);
  EXPECT_TRUE(parsed->embedded_scripts[0].verifyDigest());
}

TEST(Phase3ModifiersTests, PhononSceneAdapterAttachesArrowsAndBuildsAnimatedScenes) {
  core::Cell cell({5.43F, 5.43F, 5.43F, 90.0F, 90.0F, 90.0F});
  cell.addAtom("Si", {0.0F, 0.0F, 0.0F});
  cell.addAtom("Si", {1.3575F, 1.3575F, 1.3575F});

  results::PhononData phonons{};
  phonons.num_atoms = 2;
  phonons.qpoints = {{0.0, 0.0, 0.0}};
  results::PhononMode mode{};
  mode.frequency_cm1 = 520.0;
  mode.eigenvectors = {
      {std::complex<double>(0.707, 0.0), std::complex<double>(0.0, 0.0),
       std::complex<double>(0.0, 0.0)},
      {std::complex<double>(-0.707, 0.0), std::complex<double>(0.0, 0.0),
       std::complex<double>(0.0, 0.0)},
  };
  phonons.modes_by_qpoint.push_back({mode});

  calculators::phonon::ModeAnimationSettings settings{};
  settings.num_frames = 4;
  settings.amplitude_a = 0.25;
  const auto scenes = render3d::PhononSceneAdapter::buildAnimatedScenes(cell, phonons, settings);
  ASSERT_TRUE(scenes.has_value()) << scenes.error();
  ASSERT_EQ(scenes->size(), 4U);
  EXPECT_EQ((*scenes)[0]->arrows().size(), 2U);
}

} // namespace
} // namespace correlation::pipeline
