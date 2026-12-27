/**
 * @file PipelineIntegrityTests.cpp
 * @brief Cross-stage pipeline workflow integrity checks: Reader -> PipelineEngine ->
 *        Serializer round-trip -> DistributionFunctions -> Writer artifact verification.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/CoreModifiers.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineSerializer.hpp"
#include "readers/FileReader.hpp"
#include "writers/WriterFactory.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <memory>

namespace correlation::workflow_tests {
namespace {

using correlation::analysis::DistributionFunctions;
using correlation::core::Cell;
using correlation::pipeline::ComputePropertyModifier;
using correlation::pipeline::DeleteSelectedModifier;
using correlation::pipeline::ExpressionSelectionModifier;
using correlation::pipeline::PipelineEngine;
using correlation::pipeline::PipelineSerializer;
using correlation::pipeline::PipelineState;
using correlation::pipeline::ReplicateModifier;
using correlation::testing::ScopedTempDir;
using correlation::writers::WriterFactory;

std::filesystem::path findFixture(const std::filesystem::path &rel) {
  for (const auto *root : {"../../tests/data", "../tests/data", "tests/data"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data") / rel;
}

void populateStandardPipeline(PipelineEngine &engine) {
  engine.append(std::make_shared<ReplicateModifier>(2U, 2U, 2U));
  engine.append(std::make_shared<ComputePropertyModifier>("r_norm", "hypot(Position.X, Position.Y)"));
  engine.append(std::make_shared<ExpressionSelectionModifier>("Position.Z < -1000.0"));
  engine.append(std::make_shared<DeleteSelectedModifier>());
}

void assertRdfMatches(const DistributionFunctions &df_orig, const DistributionFunctions &df_rest) {
  const auto &rdf_orig = df_orig.getHistogram("g_r");
  const auto &rdf_rest = df_rest.getHistogram("g_r");
  ASSERT_EQ(rdf_orig.bins.size(), rdf_rest.bins.size());
  ASSERT_FALSE(rdf_orig.bins.empty());

  const auto &vals_orig = rdf_orig.partials.at("Total");
  const auto &vals_rest = rdf_rest.partials.at("Total");
  ASSERT_EQ(vals_orig.size(), vals_rest.size());
  for (std::size_t idx = 0U; idx < vals_orig.size(); ++idx) {
    EXPECT_TRUE(std::isfinite(static_cast<double>(vals_orig[idx])));
    EXPECT_NEAR(static_cast<double>(vals_orig[idx]), static_cast<double>(vals_rest[idx]), 1e-6);
  }
}

bool hasNonEmptyCsvFile(const std::filesystem::path &dir) {
  return std::ranges::any_of(std::filesystem::directory_iterator(dir), [](const auto &entry) {
    return entry.is_regular_file() && entry.path().extension() == ".csv" && entry.file_size() > 0U;
  });
}

void assertCsvExportSucceeds(const DistributionFunctions &df_rest, const ScopedTempDir &tmp) {
  const auto *csv_writer = WriterFactory::instance().getWriterForExtension(".csv");
  ASSERT_NE(csv_writer, nullptr);
  const auto out_prefix = tmp.file("si_workflow_out");
  EXPECT_NO_THROW(csv_writer->write(out_prefix.string(), df_rest, false));
  EXPECT_TRUE(hasNonEmptyCsvFile(tmp.path()));
}

void loadPipelineRoundTrip(const PipelineEngine &original, const std::filesystem::path &session_path,
                           const std::string &source_path, PipelineEngine &restored) {
  const auto save_res = PipelineSerializer::saveToFile(session_path, original, source_path, 0U);
  ASSERT_TRUE(save_res.has_value()) << save_res.error();
  const auto load_res = PipelineSerializer::loadFromFile(session_path);
  ASSERT_TRUE(load_res.has_value()) << load_res.error();
  for (const auto &mod : load_res->modifiers) {
    restored.append(mod);
  }
}

void assertRdfParityAndExport(const Cell &orig_cell, const Cell &rest_cell,
                              const ScopedTempDir &tmp) {
  DistributionFunctions df_orig(orig_cell, static_cast<real_t>(0.0));
  DistributionFunctions df_rest(rest_cell, static_cast<real_t>(0.0));
  const correlation::analysis::RDFParams rdf_params{
      .r_max = static_cast<real_t>(5.0),
      .r_bin_width = static_cast<real_t>(0.05),
  };
  df_orig.calculateRDF(rdf_params);
  df_rest.calculateRDF(rdf_params);
  assertRdfMatches(df_orig, df_rest);
  assertCsvExportSucceeds(df_rest, tmp);
}

TEST(PipelineIntegrityTests, ReaderPipelineSerializeRdfAndCsvExportEndToEnd) {
  const auto poscar_path = findFixture("vasp/Si.poscar");
  ASSERT_TRUE(std::filesystem::exists(poscar_path)) << "Missing fixture: " << poscar_path;

  const auto loaded = readers::readStructureExpected(poscar_path.string());
  ASSERT_TRUE(loaded.has_value()) << loaded.error();
  const Cell &base_cell = loaded.value();

  PipelineEngine original;
  populateStandardPipeline(original);
  const ScopedTempDir tmp("workflow_pipeline");

  PipelineEngine restored;
  loadPipelineRoundTrip(original, tmp.file("session.corr"), poscar_path.string(), restored);

  const PipelineState orig_state = original.evaluate(base_cell);
  const PipelineState rest_state = restored.evaluate(base_cell);
  EXPECT_EQ(orig_state.cell().atomCount(), base_cell.atomCount() * 8U);
  EXPECT_EQ(rest_state.cell().atomCount(), orig_state.cell().atomCount());
  EXPECT_TRUE(rest_state.cell().properties().contains("r_norm"));
  assertRdfParityAndExport(orig_state.cell(), rest_state.cell(), tmp);
}

TEST(PipelineIntegrityTests, RejectsCorruptAndUnknownSchemaPayloads) {
  EXPECT_FALSE(PipelineSerializer::fromJson("").has_value());
  EXPECT_FALSE(PipelineSerializer::fromJson("{not valid json").has_value());
  EXPECT_FALSE(PipelineSerializer::fromJson("[]").has_value());
  EXPECT_FALSE(PipelineSerializer::fromJson(
                   R"({"schema_version": 1, "modifiers": [{"type_id": "unknown.modifier"}]})")
                   .has_value());
}

} // namespace
} // namespace correlation::workflow_tests
