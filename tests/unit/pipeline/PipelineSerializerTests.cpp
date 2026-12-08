/**
 * @file PipelineSerializerTests.cpp
 * @brief Unit tests for `.corr` JSON pipeline session serialization and round-trip parity.
 */

#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/CoreModifiers.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineSerializer.hpp"

#include <gtest/gtest.h>

#include <chrono>
#include <filesystem>
#include <memory>
#include <string>

using namespace correlation;
using namespace correlation::core;
using namespace correlation::pipeline;

namespace {

math::Vector3<real_t> vec3r(double val_x, double val_y, double val_z) {
  return {static_cast<real_t>(val_x), static_cast<real_t>(val_y), static_cast<real_t>(val_z)};
}

[[nodiscard]] Cell buildSmallCuCell() {
  Cell cell(vec3r(10.0, 0.0, 0.0), vec3r(0.0, 10.0, 0.0), vec3r(0.0, 0.0, 10.0));
  cell.addAtom("Cu", vec3r(1.0, 1.0, 1.0));
  cell.addAtom("Cu", vec3r(3.0, 1.0, 6.0));
  cell.addAtom("Fe", vec3r(7.0, 5.0, 8.0));
  return cell;
}

void populateSamplePipeline(PipelineEngine &engine) {
  calculators::PTMParams ptm_p;
  ptm_p.rmsd_cutoff = 0.15F;
  engine.append(std::make_shared<PTMModifier>(ptm_p));

  const auto disabled_csp = std::make_shared<CSPModifier>();
  disabled_csp->setEnabled(false);
  engine.append(disabled_csp);

  engine.append(std::make_shared<ComputePropertyModifier>("r_xy", "hypot(Position.X, Position.Y)"));
  engine.append(std::make_shared<ExpressionSelectionModifier>("Position.Z < 5.0"));
  engine.append(std::make_shared<DeleteSelectedModifier>());
  engine.append(std::make_shared<ReplicateModifier>(2U, 1U, 1U));
}

void verifyAndPopulateRestored(const PipelineEngine &original, const PipelineSession &loaded,
                               PipelineEngine &restored) {
  for (std::size_t idx = 0U; idx < loaded.modifiers.size(); ++idx) {
    EXPECT_EQ(loaded.modifiers[idx]->typeId(), original.modifierAt(idx)->typeId());
    EXPECT_EQ(loaded.modifiers[idx]->isEnabled(), original.modifierAt(idx)->isEnabled());
    EXPECT_EQ(loaded.modifiers[idx]->paramHash(), original.modifierAt(idx)->paramHash());
    restored.append(loaded.modifiers[idx]);
  }
}

} // namespace

TEST(PipelineSerializerTests, RoundTripsFullStackThroughCorrFileWithIdenticalHashesAndOutput) {
  PipelineEngine original;
  populateSamplePipeline(original);
  const auto stamp = std::chrono::steady_clock::now().time_since_epoch().count();
  const auto path = std::filesystem::temp_directory_path() /
                    ("correlation_pipeline_test_" + std::to_string(stamp) + ".corr");

  const auto save_res = PipelineSerializer::saveToFile(path, original, "data/cu_test.lammps", 7U);
  ASSERT_TRUE(save_res.has_value()) << save_res.error();

  const auto load_res = PipelineSerializer::loadFromFile(path);
  std::filesystem::remove(path);
  ASSERT_TRUE(load_res.has_value()) << load_res.error();

  EXPECT_EQ(load_res->schema_version, 1);
  EXPECT_EQ(load_res->source_path, "data/cu_test.lammps");
  EXPECT_EQ(load_res->frame_index, 7U);
  ASSERT_EQ(load_res->modifiers.size(), original.modifierCount());

  PipelineEngine restored;
  verifyAndPopulateRestored(original, *load_res, restored);
  const Cell cell = buildSmallCuCell();
  const PipelineState orig_state = original.evaluate(cell);
  const PipelineState rest_state = restored.evaluate(cell);
  EXPECT_EQ(rest_state.cell().atomCount(), orig_state.cell().atomCount());
  EXPECT_EQ(rest_state.cell().atomCount(), 4U);
  EXPECT_TRUE(rest_state.cell().properties().contains("r_xy"));
}

TEST(PipelineSerializerTests, RejectsMalformedJsonAndUnknownModifierTypes) {
  EXPECT_FALSE(PipelineSerializer::fromJson("{bad json").has_value());
  EXPECT_FALSE(PipelineSerializer::fromJson(
                   R"({"schema_version": 1, "modifiers": [{"type_id": "nonexistent.mod"}]})")
                   .has_value());
}
