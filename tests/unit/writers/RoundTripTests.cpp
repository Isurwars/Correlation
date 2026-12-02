// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file RoundTripTests.cpp
 * @brief Write-then-read round-trip invariant tests for structure writers and error-path tests
 * for histogram writers.
 */

#include "analysis/DistributionFunctions.hpp"
#include "core/Cell.hpp"
#include "math/Precision.hpp"
#include "readers/FileReader.hpp"
#include "writers/BaseWriter.hpp"
#include "writers/WriterFactory.hpp"
#include "writers/structure/BaseStructureWriter.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <filesystem>
#include <gtest/gtest.h>
#include <map>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::testing {

namespace {

using correlation::real_t;
using correlation::analysis::DistributionFunctions;
using correlation::core::Cell;
using correlation::readers::FileType;
using correlation::writers::WriterFactory;
using correlation::writers::structure::StructureWriterFactory;
using correlation::writers::structure::StructureWriterOptions;

struct FormatRoundTripSpec {
  std::string format;
  std::string extension;
  FileType reader_type;
  double pos_tol;
};

class ScopedWriterTempDir {
public:
  explicit ScopedWriterTempDir(std::string_view suffix)
      : path_(std::filesystem::temp_directory_path() /
              ("correlation_roundtrip_test_" + std::string(suffix))) {
    std::filesystem::create_directories(path_);
  }

  ~ScopedWriterTempDir() {
    std::error_code err_code;
    std::filesystem::remove_all(path_, err_code);
  }

  ScopedWriterTempDir(const ScopedWriterTempDir &) = delete;
  ScopedWriterTempDir &operator=(const ScopedWriterTempDir &) = delete;
  ScopedWriterTempDir(ScopedWriterTempDir &&) = delete;
  ScopedWriterTempDir &operator=(ScopedWriterTempDir &&) = delete;

  [[nodiscard]] const std::filesystem::path &path() const noexcept { return path_; }

private:
  std::filesystem::path path_;
};

Cell makeBinaryOrthorhombicCell() {
  Cell cell({static_cast<real_t>(10.0), static_cast<real_t>(11.0), static_cast<real_t>(12.0),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(1.2), static_cast<real_t>(2.3), static_cast<real_t>(3.4)});
  cell.addAtom("Si",
               {static_cast<real_t>(6.1), static_cast<real_t>(7.2), static_cast<real_t>(8.3)});
  cell.addAtom("O", {static_cast<real_t>(2.5), static_cast<real_t>(3.6), static_cast<real_t>(4.7)});
  cell.addAtom("O", {static_cast<real_t>(7.4), static_cast<real_t>(8.5), static_cast<real_t>(9.6)});
  cell.addAtom("Si",
               {static_cast<real_t>(3.0), static_cast<real_t>(8.0), static_cast<real_t>(2.0)});
  cell.addAtom("O", {static_cast<real_t>(8.2), static_cast<real_t>(1.5), static_cast<real_t>(6.5)});
  return cell;
}

std::map<std::string, std::size_t> countElements(const Cell &cell) {
  std::map<std::string, std::size_t> counts;
  for (const auto &atom : cell.atoms()) {
    ++counts[atom.element().symbol];
  }
  return counts;
}

bool hasMatchingAtom(const Cell &ref_cell, const Cell &loaded_cell, std::size_t ref_idx,
                     double pos_tol) {
  const auto &ref_atom = ref_cell.atoms()[ref_idx];
  return std::ranges::any_of(loaded_cell.atoms(), [&](const auto &cand) {
    if (cand.element().symbol != ref_atom.element().symbol) {
      return false;
    }
    const auto delta = ref_cell.minimumImage(cand.position() - ref_atom.position());
    const auto dist_sq =
        static_cast<double>(delta.x() * delta.x() + delta.y() * delta.y() + delta.z() * delta.z());
    return std::sqrt(dist_sq) <= pos_tol;
  });
}

void verifyCellGeometryMatches(const Cell &expected, const Cell &actual,
                               const FormatRoundTripSpec &spec) {
  ASSERT_EQ(actual.atomCount(), expected.atomCount()) << "Format: " << spec.format;
  EXPECT_EQ(countElements(actual), countElements(expected)) << "Format: " << spec.format;

  const auto &exp_lat = expected.latticeParameters();
  const auto &act_lat = actual.latticeParameters();
  for (std::size_t idx = 0; idx < 6; ++idx) {
    EXPECT_NEAR(static_cast<double>(act_lat.at(idx)), static_cast<double>(exp_lat.at(idx)), 1e-2)
        << "Format: " << spec.format << " lattice param " << idx;
  }

  for (std::size_t idx = 0; idx < expected.atomCount(); ++idx) {
    EXPECT_TRUE(hasMatchingAtom(expected, actual, idx, spec.pos_tol))
        << "Format: " << spec.format << " missing atom " << idx;
  }
}

void runStructureRoundTrip(const Cell &cell, const FormatRoundTripSpec &spec, bool fractional) {
  const ScopedWriterTempDir temp_dir(spec.format + (fractional ? "_frac" : "_cart"));
  const auto *writer = StructureWriterFactory::instance().getWriterForFormat(spec.format);
  ASSERT_NE(writer, nullptr) << "Structure writer not registered: " << spec.format;

  const std::string out_path = (temp_dir.path() / ("roundtrip" + spec.extension)).string();
  StructureWriterOptions opts;
  opts.fractional = fractional;
  opts.title = "RoundTripTest";
  ASSERT_NO_THROW(writer->write(out_path, cell, opts));

  const Cell loaded = correlation::readers::readStructure(out_path, spec.reader_type);
  verifyCellGeometryMatches(cell, loaded, spec);
}

void exerciseHistogramWriter(const correlation::writers::BaseWriter &writer,
                             const std::filesystem::path &base_dir,
                             const DistributionFunctions &empty_dists) {
  const std::string valid_base = (base_dir / writer.getName()).string();
  EXPECT_NO_THROW(writer.write(valid_base, empty_dists, false))
      << "Writer failed on empty histograms: " << writer.getName();

  const std::string bad_base = (base_dir / "nonexistent_subdir_xyz" / "deep" / "out").string();
  try {
    writer.write(bad_base, empty_dists, false);
  } catch (const std::exception &err) {
    EXPECT_NE(err.what(), nullptr);
  }
}

bool structureWriterThrowsOnPath(const correlation::writers::structure::BaseStructureWriter &writer,
                                 const std::string &path, const Cell &cell) {
  try {
    StructureWriterOptions opts;
    writer.write(path, cell, opts);
  } catch (const std::exception &) {
    return true;
  }
  return false;
}

void expectStructureWriterRejectsUnwritablePath(const std::filesystem::path &base_dir,
                                                const std::string &fmt, const Cell &cell) {
  const auto *writer = StructureWriterFactory::instance().getWriterForFormat(fmt);
  ASSERT_NE(writer, nullptr) << "Missing structure writer: " << fmt;
  const std::string bad_path = (base_dir / "missing_dir_xyz" / ("out." + fmt)).string();
  EXPECT_TRUE(structureWriterThrowsOnPath(*writer, bad_path, cell))
      << "Expected unwritable path error for format: " << fmt;
}

} // namespace

TEST(RoundTripTests, StructureFormatsRoundTripFractionalAndCartesian) {
  const Cell original = makeBinaryOrthorhombicCell();
  const std::vector<FormatRoundTripSpec> specs = {
      {.format = "poscar", .extension = ".poscar", .reader_type = FileType::Vasp, .pos_tol = 1e-2},
      {.format = "cif", .extension = ".cif", .reader_type = FileType::Cif, .pos_tol = 1e-2},
      {.format = "cell", .extension = ".cell", .reader_type = FileType::Cell, .pos_tol = 1e-2},
      {.format = "car", .extension = ".car", .reader_type = FileType::Car, .pos_tol = 1e-2},
  };

  for (const auto &spec : specs) {
    runStructureRoundTrip(original, spec, true);
    runStructureRoundTrip(original, spec, false);
  }
}

TEST(RoundTripTests, HistogramWritersHandleEmptyAndUnwritablePaths) {
  const ScopedWriterTempDir temp_dir("hist_writers");
  const Cell cell = makeBinaryOrthorhombicCell();
  const DistributionFunctions empty_dists(cell);
  const auto &writers = WriterFactory::instance().getWriters();
  ASSERT_FALSE(writers.empty());

  for (const auto &writer_ptr : writers) {
    ASSERT_NE(writer_ptr, nullptr);
    exerciseHistogramWriter(*writer_ptr, temp_dir.path(), empty_dists);
  }
}

TEST(RoundTripTests, TriclinicStructureFormatsRoundTripFractionalAndCartesian) {
  Cell triclinic({static_cast<real_t>(9.2), static_cast<real_t>(10.1), static_cast<real_t>(11.3),
                  static_cast<real_t>(78.0), static_cast<real_t>(84.0), static_cast<real_t>(72.0)});
  triclinic.addAtom("Si",
                    {static_cast<real_t>(1.1), static_cast<real_t>(2.0), static_cast<real_t>(3.2)});
  triclinic.addAtom("O",
                    {static_cast<real_t>(4.5), static_cast<real_t>(3.1), static_cast<real_t>(6.4)});
  triclinic.addAtom("Si",
                    {static_cast<real_t>(6.0), static_cast<real_t>(5.5), static_cast<real_t>(2.1)});
  triclinic.addAtom("O",
                    {static_cast<real_t>(2.3), static_cast<real_t>(7.2), static_cast<real_t>(8.0)});
  triclinic.wrapPositions();

  const std::vector<FormatRoundTripSpec> specs = {
      {.format = "poscar", .extension = ".poscar", .reader_type = FileType::Vasp, .pos_tol = 2e-2},
      {.format = "cif", .extension = ".cif", .reader_type = FileType::Cif, .pos_tol = 2e-2},
      {.format = "cell", .extension = ".cell", .reader_type = FileType::Cell, .pos_tol = 2e-2},
      {.format = "car", .extension = ".car", .reader_type = FileType::Car, .pos_tol = 2e-2},
  };

  for (const auto &spec : specs) {
    runStructureRoundTrip(triclinic, spec, true);
    runStructureRoundTrip(triclinic, spec, false);
  }
}

TEST(RoundTripTests, StructureWritersHandleUnwritablePathsAndSingleAtom) {
  const ScopedWriterTempDir temp_dir("struct_edge");
  Cell single({static_cast<real_t>(8.0), static_cast<real_t>(8.0), static_cast<real_t>(8.0),
               static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  single.addAtom("Si",
                 {static_cast<real_t>(1.0), static_cast<real_t>(2.0), static_cast<real_t>(3.0)});

  for (const std::string &fmt : {"poscar", "cif", "cell", "car"}) {
    expectStructureWriterRejectsUnwritablePath(temp_dir.path(), fmt, single);
  }
}

} // namespace correlation::testing
