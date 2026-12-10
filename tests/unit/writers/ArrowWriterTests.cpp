/**
 * @file ArrowWriterTests.cpp
 * @brief Unit tests for ArrowWriter Parquet export capability.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#ifdef CORRELATION_USE_ARROW

#include "analysis/DistributionFunctions.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "writers/ArrowWriter.hpp"

#include <arrow/api.h>
#include <arrow/io/file.h>
#include <filesystem>
#include <gtest/gtest.h>
#include <parquet/arrow/reader.h>
#include <parquet/exception.h>

using correlation::real_t;

namespace correlation::writers::testing {

TEST(ArrowWriterTests, MetadataAndExtensionInfo) {
  ArrowWriter writer;
  EXPECT_EQ(writer.getName(), "Parquet");
  auto exts = writer.getExtensions();
  ASSERT_EQ(exts.size(), 1U);
  EXPECT_EQ(exts[0], ".parquet");
}

TEST(ArrowWriterTests, WriteAllParquetCreatesOutputFile) {
  std::filesystem::path temp_dir =
      std::filesystem::temp_directory_path() / "correlation_arrow_tests";
  std::filesystem::create_directories(temp_dir);
  std::string base_output = (temp_dir / "test_sample").string();

  correlation::core::Cell cell(std::array<real_t, 6>{
      static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
      static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(2.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});

  correlation::core::Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();

  correlation::analysis::DistributionFunctions dists(cell, static_cast<real_t>(5.0),
                                                     traj.getBondCutoffsSQ());
  dists.calculateRDF({.r_max = static_cast<real_t>(5.0), .r_bin_width = static_cast<real_t>(0.5)});

  EXPECT_NO_THROW(ArrowWriter::writeAllParquet(base_output, dists, false));

  std::string expected_parquet = base_output + "_g.parquet";
  EXPECT_TRUE(std::filesystem::exists(expected_parquet));

  // Clean up
  std::filesystem::remove_all(temp_dir);
}

TEST(ArrowWriterTests, ParquetPreservesHistogramMetadataAndUnits) {
  std::filesystem::path temp_dir =
      std::filesystem::temp_directory_path() / "correlation_arrow_steinhardt_tests";
  std::filesystem::create_directories(temp_dir);
  std::string base_output = (temp_dir / "test_steinhardt").string();

  correlation::core::Cell cell(std::array<real_t, 6>{
      static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
      static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(2.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});

  correlation::analysis::Histogram hist;
  hist.x_label = "Q4";
  hist.x_unit = "dimensionless";
  hist.y_unit = "counts";
  hist.description = "Steinhardt Q4 Bond Orientational Order Parameter";
  hist.file_suffix = "_Q4";
  hist.bins = {static_cast<real_t>(0.1), static_cast<real_t>(0.2), static_cast<real_t>(0.3)};
  hist.partials["Total"] = {static_cast<real_t>(1.0), static_cast<real_t>(2.0),
                            static_cast<real_t>(3.0)};

  correlation::analysis::DistributionFunctions dists(cell, static_cast<real_t>(0.0));
  dists.addHistogram("Q4", std::move(hist));

  EXPECT_NO_THROW(ArrowWriter::writeAllParquet(base_output, dists, false));

  std::string expected_parquet = base_output + "_Q4.parquet";
  ASSERT_TRUE(std::filesystem::exists(expected_parquet));

  std::shared_ptr<arrow::io::ReadableFile> infile;
  PARQUET_ASSIGN_OR_THROW(infile, arrow::io::ReadableFile::Open(expected_parquet));
  std::unique_ptr<parquet::arrow::FileReader> reader;
  PARQUET_ASSIGN_OR_THROW(reader, parquet::arrow::OpenFile(infile, arrow::default_memory_pool()));
  std::shared_ptr<arrow::Schema> schema;
  PARQUET_THROW_NOT_OK(reader->GetSchema(&schema));
  auto metadata = schema->metadata();
  ASSERT_NE(metadata, nullptr);
  EXPECT_EQ(metadata->Get("dim_label").ValueOrDie(), "Q4");
  EXPECT_EQ(metadata->Get("bin_unit").ValueOrDie(), "dimensionless");
  EXPECT_EQ(metadata->Get("data_unit").ValueOrDie(), "counts");
  EXPECT_EQ(metadata->Get("description").ValueOrDie(),
            "Steinhardt Q4 Bond Orientational Order Parameter");

  std::filesystem::remove_all(temp_dir);
}

TEST(ArrowWriterTests, ParquetExportsVarianceColumnsOnlyWhenPresent) {
  std::filesystem::path temp_dir =
      std::filesystem::temp_directory_path() / "correlation_arrow_variance_tests";
  std::filesystem::create_directories(temp_dir);
  std::string base_output = (temp_dir / "test_var").string();

  correlation::core::Cell cell(std::array<real_t, 6>{
      static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
      static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});

  correlation::analysis::Histogram hist;
  hist.x_label = "r";
  hist.x_unit = "A";
  hist.y_unit = "dimensionless";
  hist.file_suffix = "_g";
  hist.bins = {static_cast<real_t>(1.0), static_cast<real_t>(2.0)};
  hist.partials["Total"] = {static_cast<real_t>(0.5), static_cast<real_t>(1.2)};
  hist.variances["Total"] = {static_cast<real_t>(0.01), static_cast<real_t>(0.04)};
  hist.compute_count = 4;

  correlation::analysis::DistributionFunctions dists(cell, static_cast<real_t>(0.0));
  dists.addHistogram("g_r", std::move(hist));

  EXPECT_NO_THROW(ArrowWriter::writeAllParquet(base_output, dists, false));

  std::string expected_parquet = base_output + "_g.parquet";
  ASSERT_TRUE(std::filesystem::exists(expected_parquet));

  std::shared_ptr<arrow::io::ReadableFile> infile;
  PARQUET_ASSIGN_OR_THROW(infile, arrow::io::ReadableFile::Open(expected_parquet));
  std::unique_ptr<parquet::arrow::FileReader> reader;
  PARQUET_ASSIGN_OR_THROW(reader, parquet::arrow::OpenFile(infile, arrow::default_memory_pool()));
  std::shared_ptr<arrow::Schema> schema;
  PARQUET_THROW_NOT_OK(reader->GetSchema(&schema));
  EXPECT_NE(schema->GetFieldByName("Total_var"), nullptr);

  std::filesystem::remove_all(temp_dir);
}

} // namespace correlation::writers::testing

#endif
