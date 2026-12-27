/**
 * @file RoundTripIoWorkflowTests.cpp
 * @brief Cross-format Read -> Write -> Read workflow integrity tests preserving
 *        stoichiometry, cell geometry, and minimum-image coordinates.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "ScopedTempDir.hpp"
#include "core/Cell.hpp"
#include "readers/FileReader.hpp"
#include "writers/structure/StructureWriterFactory.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>
#include <string>
#include <vector>

namespace correlation::workflow_tests {
namespace {

using correlation::core::Cell;
using correlation::readers::FileType;
using correlation::testing::ScopedTempDir;
using correlation::writers::structure::StructureWriterFactory;
using correlation::writers::structure::StructureWriterOptions;

struct CrossFormatTarget {
  std::string writer_id;
  std::string extension;
  FileType reader_type;
  double pos_tol;
};

std::filesystem::path findFixture(const std::filesystem::path &rel) {
  for (const auto *root : {"../../tests/data", "../tests/data", "tests/data"}) {
    const auto candidate = std::filesystem::path(root) / rel;
    if (std::filesystem::exists(candidate)) {
      return candidate;
    }
  }
  return std::filesystem::path("tests/data") / rel;
}

std::map<std::string, std::size_t> stoichiometry(const Cell &cell) {
  std::map<std::string, std::size_t> counts;
  for (const auto &atom : cell.atoms()) {
    ++counts[atom.element().symbol];
  }
  return counts;
}

bool atomPresentWithinTol(const Cell &ref, const Cell &loaded, std::size_t ref_idx, double tol) {
  const auto &ref_atom = ref.atoms()[ref_idx];
  return std::ranges::any_of(loaded.atoms(), [&](const auto &cand) {
    if (cand.element().symbol != ref_atom.element().symbol) {
      return false;
    }
    const auto delta = ref.minimumImage(cand.position() - ref_atom.position());
    const double dist = std::sqrt(static_cast<double>(
        delta.x() * delta.x() + delta.y() * delta.y() + delta.z() * delta.z()));
    return dist <= tol;
  });
}

void assertCellPreserved(const Cell &expected, const Cell &actual,
                         const CrossFormatTarget &target) {
  ASSERT_EQ(actual.atomCount(), expected.atomCount()) << "Format: " << target.writer_id;
  EXPECT_EQ(stoichiometry(actual), stoichiometry(expected)) << "Format: " << target.writer_id;
  EXPECT_NEAR(static_cast<double>(actual.volume()), static_cast<double>(expected.volume()),
              std::max(1e-2, static_cast<double>(expected.volume()) * 1e-3))
      << "Format: " << target.writer_id;

  for (std::size_t idx = 0U; idx < expected.atomCount(); ++idx) {
    EXPECT_TRUE(atomPresentWithinTol(expected, actual, idx, target.pos_tol))
        << "Missing atom " << idx << " after round-trip through " << target.writer_id;
  }
}

void runFormatRoundTrip(const Cell &source, const CrossFormatTarget &target,
                        const ScopedTempDir &tmp) {
  const auto *writer = StructureWriterFactory::instance().getWriterForFormat(target.writer_id);
  if (writer == nullptr) {
    return;
  }
  const auto out_path = tmp.file("roundtrip" + target.extension);
  const StructureWriterOptions opts;
  ASSERT_NO_THROW(writer->write(out_path.string(), source, opts)) << target.writer_id;

  const auto re_read = readers::readStructureExpected(out_path.string(), target.reader_type);
  ASSERT_TRUE(re_read.has_value()) << target.writer_id << ": " << re_read.error();
  assertCellPreserved(source, re_read.value(), target);
}

TEST(RoundTripIoWorkflowTests, RealVaspStructurePreservedAcrossStructureWriters) {
  const auto poscar_path = findFixture("vasp/SiO_multi.poscar");
  ASSERT_TRUE(std::filesystem::exists(poscar_path)) << "Missing fixture: " << poscar_path;

  const auto loaded = readers::readStructureExpected(poscar_path.string());
  ASSERT_TRUE(loaded.has_value()) << loaded.error();
  const Cell &source = loaded.value();

  const std::vector<CrossFormatTarget> targets = {
      {.writer_id = "poscar", .extension = ".poscar", .reader_type = FileType::Vasp, .pos_tol = 1e-3},
      {.writer_id = "cif", .extension = ".cif", .reader_type = FileType::Cif, .pos_tol = 1e-2},
      {.writer_id = "cell", .extension = ".cell", .reader_type = FileType::Cell, .pos_tol = 1e-3},
      {.writer_id = "xyz", .extension = ".xyz", .reader_type = FileType::Xyz, .pos_tol = 1e-3},
  };

  const ScopedTempDir tmp("workflow_io_roundtrip");
  for (const auto &target : targets) {
    runFormatRoundTrip(source, target, tmp);
  }
}

} // namespace
} // namespace correlation::workflow_tests
