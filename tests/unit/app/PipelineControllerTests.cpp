/**
 * @file PipelineControllerTests.cpp
 * @brief Unit tests for PipelineController MVVM ViewModel, inline parameter updates, and .corr
 * session round-trip.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/PipelineController.hpp"
#include "core/Cell.hpp"

#include <gtest/gtest.h>

#include <atomic>
#include <filesystem>

namespace {

correlation::core::Cell makeSimpleFccCell() {
  using namespace correlation::core;
  using namespace correlation::math;
  Cell cell(
      Vector3<real_t>(static_cast<real_t>(4.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)),
      Vector3<real_t>(static_cast<real_t>(0.0), static_cast<real_t>(4.0), static_cast<real_t>(0.0)),
      Vector3<real_t>(static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                      static_cast<real_t>(4.0)));
  cell.addAtom("Cu",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Cu",
               {static_cast<real_t>(2.0), static_cast<real_t>(2.0), static_cast<real_t>(0.0)});
  cell.addAtom("Cu",
               {static_cast<real_t>(2.0), static_cast<real_t>(0.0), static_cast<real_t>(2.0)});
  cell.addAtom("Cu",
               {static_cast<real_t>(0.0), static_cast<real_t>(2.0), static_cast<real_t>(2.0)});
  return cell;
}

TEST(PipelineControllerTests, AddToggleMoveRemoveAndSyncsModel) {
  auto window = AppWindow::create();
  std::atomic<int> eval_callbacks{0};
  correlation::app::PipelineController controller(
      *window, [&](const correlation::pipeline::PipelineState &) { eval_callbacks.fetch_add(1); });

  controller.setSourceCell(makeSimpleFccCell(), "cu.xyz");

  EXPECT_TRUE(controller.addModifier("calculator.csp"));
  EXPECT_TRUE(controller.addModifier("modifier.expression_selection"));
  EXPECT_FALSE(controller.addModifier("unknown.modifier"));
  EXPECT_EQ(controller.modifierCount(), 2U);

  const auto model = window->global<PipelineState>().get_pipeline_modifiers();
  ASSERT_NE(model, nullptr);
  ASSERT_EQ(model->row_count(), 2U);
  const auto row0 = model->row_data(0);
  const auto row1 = model->row_data(1);
  ASSERT_TRUE(row0.has_value());
  ASSERT_TRUE(row1.has_value());
  EXPECT_EQ(std::string(row0->type_id), "calculator.csp");
  EXPECT_EQ(std::string(row1->type_id), "modifier.expression_selection");

  controller.moveModifier(1, 0);
  const auto moved_row0 = window->global<PipelineState>().get_pipeline_modifiers()->row_data(0);
  ASSERT_TRUE(moved_row0.has_value());
  EXPECT_EQ(std::string(moved_row0->type_id), "modifier.expression_selection");

  controller.toggleModifier(0, false);
  const auto toggled_row0 = window->global<PipelineState>().get_pipeline_modifiers()->row_data(0);
  ASSERT_TRUE(toggled_row0.has_value());
  EXPECT_FALSE(toggled_row0->enabled);

  controller.removeModifier(0);
  EXPECT_EQ(controller.modifierCount(), 1U);
}

TEST(PipelineControllerTests, InlineParamUpdateAndSessionRoundTrip) {
  auto window = AppWindow::create();
  correlation::app::PipelineController controller(*window);
  controller.setSourceCell(makeSimpleFccCell(), "cu.xyz");

  ASSERT_TRUE(controller.addModifier("modifier.expression_selection"));
  controller.updateModifierParams(0, 0.0, 0.0, "Position.Z > 1.0", false);

  const auto state = controller.evaluateNow();
  const auto *sel = state.cell().properties().find("Selection");
  ASSERT_NE(sel, nullptr);
  EXPECT_EQ(sel->rowCount(), 4U);
  std::vector<float> sel_vals;
  sel->extractScalarValues(sel_vals, 0);
  ASSERT_EQ(sel_vals.size(), 4U);
  EXPECT_FLOAT_EQ(sel_vals[0], 0.0F);
  EXPECT_FLOAT_EQ(sel_vals[2], 1.0F);

  const auto tmp_path = std::filesystem::temp_directory_path() / "correlation_ui1_test.corr";
  ASSERT_TRUE(controller.saveSession(tmp_path));
  controller.clearPipeline();
  EXPECT_EQ(controller.modifierCount(), 0U);

  ASSERT_TRUE(controller.loadSession(tmp_path));
  EXPECT_EQ(controller.modifierCount(), 1U);
  std::filesystem::remove(tmp_path);
}

} // namespace
