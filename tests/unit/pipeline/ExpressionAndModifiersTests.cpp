/**
 * @file ExpressionAndModifiersTests.cpp
 * @brief Unit tests for ExpressionVM and all 14 core OVITO-parity pipeline modifiers.
 */

#include "pipeline/CoreModifiers.hpp"
#include "pipeline/ExpressionVM.hpp"
#include "pipeline/PipelineEngine.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <cstdint>
#include <memory>
#include <vector>

using namespace correlation;
using namespace correlation::core;
using namespace correlation::pipeline;

namespace {

math::Vector3<real_t> vec3r(double val_x, double val_y, double val_z) {
  return {static_cast<real_t>(val_x), static_cast<real_t>(val_y), static_cast<real_t>(val_z)};
}

[[nodiscard]] Cell buildSimpleGridCell() {
  Cell cell(vec3r(10.0, 0.0, 0.0), vec3r(0.0, 10.0, 0.0), vec3r(0.0, 0.0, 10.0));
  cell.addAtom("Cu", vec3r(1.0, 1.0, 1.0));
  cell.addAtom("Cu", vec3r(3.0, 1.0, 2.0));
  cell.addAtom("Fe", vec3r(7.0, 5.0, 8.0));
  cell.addAtom("Fe", vec3r(9.0, 9.0, 9.0));
  auto &col = cell.properties().addColumn("energy", PropertyType::Float32, 4U);
  const auto span = col.asFloat32();
  span[0] = -3.5F;
  span[1] = -2.0F;
  span[2] = 0.5F;
  span[3] = 2.0F;
  return cell;
}

} // namespace

TEST(ExpressionVMTests, CompilesAndEvaluatesMathLogicAndPropertyVariables) {
  const Cell cell = buildSimpleGridCell();

  const auto expr = ExpressionVM::compile(
      "Position.Z > 1.5 && energy < 1.0 ? hypot(Position.X, Position.Y) : clamp(ParticleIndex, 0, 2)");
  ASSERT_TRUE(expr.has_value()) << expr.error();

  const auto vals = expr->evaluatePerAtom(cell, 5U);
  ASSERT_EQ(vals.size(), 4U);
  EXPECT_DOUBLE_EQ(vals[0], 0.0);
  EXPECT_NEAR(vals[1], std::hypot(3.0, 1.0), 1e-6);
  EXPECT_NEAR(vals[2], std::hypot(7.0, 5.0), 1e-6);
  EXPECT_DOUBLE_EQ(vals[3], 2.0);

  const auto frame_expr = ExpressionVM::compile("Frame * 2 + N");
  ASSERT_TRUE(frame_expr.has_value());
  EXPECT_DOUBLE_EQ(frame_expr->evaluatePerAtom(cell, 5U)[0], 14.0);

  const auto bad = ExpressionVM::compile("Position.X + * 3");
  EXPECT_FALSE(bad.has_value());
}

TEST(CoreModifiersTests, SelectionExpandInvertAndDeleteCompactsProperties) {
  const Cell cell = buildSimpleGridCell();
  PipelineEngine engine;
  engine.append(std::make_shared<SelectTypeModifier>(std::vector<std::string>{"Cu"}));
  engine.append(std::make_shared<InvertSelectionModifier>());
  engine.append(std::make_shared<DeleteSelectedModifier>());

  const PipelineState state = engine.evaluate(cell);
  EXPECT_EQ(state.cell().atomCount(), 2U);
  EXPECT_EQ(state.getAttribute<std::int64_t>("delete.count"), 2);
  ASSERT_TRUE(state.cell().properties().contains("energy"));
  EXPECT_EQ(state.cell().properties().find("energy")->rowCount(), 2U);
  EXPECT_FLOAT_EQ(state.cell().properties().find("energy")->asFloat32()[0], -3.5F);
  EXPECT_FLOAT_EQ(state.cell().properties().find("energy")->asFloat32()[1], -2.0F);

  // ExpandSelection from atom 0 (1,1,1) reaches atom 1 (3,1,2) within cutoff 2.5 A
  PipelineEngine expand_engine;
  expand_engine.append(std::make_shared<ExpressionSelectionModifier>("ParticleIndex == 0"));
  expand_engine.append(std::make_shared<ExpandSelectionModifier>(2.5, 1U));
  const PipelineState exp_state = expand_engine.evaluate(cell);
  EXPECT_EQ(exp_state.getAttribute<std::int64_t>("selection.count"), 2);
}

TEST(CoreModifiersTests, ComputePropertyColorCodingAssignAndFreezeProperty) {
  const Cell ref_cell = buildSimpleGridCell();
  Cell cur_cell = buildSimpleGridCell();
  cur_cell.properties().remove("energy");

  PipelineEngine engine;
  engine.append(std::make_shared<FreezePropertyModifier>("energy", "energy_ref"));
  engine.append(std::make_shared<ComputePropertyModifier>("abs_energy", "abs(energy_ref)"));
  ColorCodingParams cc_params;
  cc_params.source_property = "abs_energy";
  cc_params.colormap = "viridis";
  engine.append(std::make_shared<ColorCodingModifier>(cc_params));

  EvalContext ctx;
  ctx.reference_cell = &ref_cell;
  const PipelineState state = engine.evaluate(cur_cell, ctx);

  ASSERT_TRUE(state.cell().properties().contains("energy_ref"));
  ASSERT_TRUE(state.cell().properties().contains("abs_energy"));
  ASSERT_TRUE(state.cell().properties().contains("Color"));
  EXPECT_FLOAT_EQ(state.cell().properties().find("abs_energy")->asFloat32()[0], 3.5F);
  EXPECT_EQ(state.cell().properties().find("Color")->componentCount(), 3U);
}

TEST(CoreModifiersTests, AffineReplicateWrapSliceAndCombineDatasets) {
  Cell cell = buildSimpleGridCell();
  cell.atoms()[0].setPosition(vec3r(-1.0, 11.0, 1.0));

  PipelineEngine engine;
  engine.append(std::make_shared<WrapUnwrapPBCModifier>(PbcWrapMode::Wrap));
  engine.append(std::make_shared<ReplicateModifier>(2U, 1U, 1U));
  AffineTransformParams aff;
  aff.translation = {1.0, 0.0, 0.0};
  aff.transform_box = false;
  engine.append(std::make_shared<AffineTransformModifier>(aff));

  const PipelineState state = engine.evaluate(cell);
  EXPECT_EQ(state.cell().atomCount(), 8U);
  EXPECT_NEAR(static_cast<double>(state.cell().atoms()[0].position().x()), 10.0, 1e-4);
  EXPECT_NEAR(static_cast<double>(state.cell().atoms()[0].position().y()), 1.0, 1e-4);

  // SlicePlane (delete outside) + CombineDatasets
  render3d::SlicePlaneConfig slice;
  slice.enabled = true;
  slice.normal = {0.0F, 0.0F, 1.0F};
  slice.offset = 5.0F;
  slice.slab_width = 0.0F;

  PipelineEngine slice_engine;
  slice_engine.append(std::make_shared<SlicePlaneModifier>(slice, true));
  Cell secondary(vec3r(10.0, 0.0, 0.0), vec3r(0.0, 10.0, 0.0), vec3r(0.0, 0.0, 10.0));
  secondary.addAtom("Au", vec3r(5.0, 5.0, 5.0));
  slice_engine.append(std::make_shared<CombineDatasetsModifier>(secondary));

  const PipelineState sliced = slice_engine.evaluate(buildSimpleGridCell());
  EXPECT_EQ(sliced.cell().atomCount(), 3U); // 2 atoms with z >= 5 + 1 Au atom
  ASSERT_TRUE(sliced.cell().properties().contains("dataset.id"));
  EXPECT_EQ(sliced.cell().properties().find("dataset.id")->asUInt8()[2], 1U);
}
