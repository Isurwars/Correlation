// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file MalformedInputTests.cpp
 * @brief Crash-safety and error-handling tests across all registered file readers.
 */

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "readers/BaseReader.hpp"
#include "readers/FileReader.hpp"
#include "readers/ReaderFactory.hpp"

#include <cstddef>
#include <exception>
#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>
#include <ios>
#include <string>
#include <string_view>

namespace correlation::testing {

namespace {

using correlation::readers::BaseReader;
using correlation::readers::FileType;
using correlation::readers::ReaderFactory;

class ScopedTempDir {
public:
  explicit ScopedTempDir(std::string_view suffix)
      : path_(std::filesystem::temp_directory_path() /
              ("correlation_malformed_test_" + std::string(suffix))) {
    std::filesystem::create_directories(path_);
  }

  ~ScopedTempDir() {
    std::error_code err_code;
    std::filesystem::remove_all(path_, err_code);
  }

  ScopedTempDir(const ScopedTempDir &) = delete;
  ScopedTempDir &operator=(const ScopedTempDir &) = delete;
  ScopedTempDir(ScopedTempDir &&) = delete;
  ScopedTempDir &operator=(ScopedTempDir &&) = delete;

  [[nodiscard]] const std::filesystem::path &path() const noexcept { return path_; }

private:
  std::filesystem::path path_;
};

std::filesystem::path writeBytesFile(const std::filesystem::path &dir, std::string_view name,
                                     std::string_view bytes) {
  const std::filesystem::path file_path = dir / name;
  std::ofstream out(file_path, std::ios::binary | std::ios::trunc);
  out.write(bytes.data(), static_cast<std::streamsize>(bytes.size()));
  out.close();
  return file_path;
}

void exerciseReaderOnPath(BaseReader &reader, const std::string &filepath) {
  try {
    const auto cell = reader.readStructure(filepath);
    (void)cell.atomCount();
  } catch (const std::exception &err) {
    EXPECT_NE(err.what(), nullptr);
  }

  if (reader.isTrajectory()) {
    try {
      const auto traj = reader.readTrajectory(filepath);
      (void)traj.getFrameCount();
    } catch (const std::exception &err) {
      EXPECT_NE(err.what(), nullptr);
    }
  }
}

void runAllReadersOnFile(const std::string &filepath) {
  const auto &readers = ReaderFactory::instance().getReaders();
  ASSERT_FALSE(readers.empty()) << "No readers registered in ReaderFactory";
  for (const auto &reader_ptr : readers) {
    ASSERT_NE(reader_ptr, nullptr);
    exerciseReaderOnPath(*reader_ptr, filepath);
  }
}

} // namespace

TEST(MalformedInputTests, NonexistentFileHandledByAllReaders) {
  const ScopedTempDir temp_dir("missing");
  const std::string missing_path = (temp_dir.path() / "does_not_exist.xyz").string();
  runAllReadersOnFile(missing_path);
}

TEST(MalformedInputTests, EmptyFileHandledByAllReaders) {
  const ScopedTempDir temp_dir("empty");
  const auto empty_path = writeBytesFile(temp_dir.path(), "empty.dat", "");
  runAllReadersOnFile(empty_path.string());
}

TEST(MalformedInputTests, BinaryGarbageHandledByAllReaders) {
  const ScopedTempDir temp_dir("binary");
  std::string payload;
  payload.reserve(512);
  for (std::size_t idx = 0; idx < 512; ++idx) {
    payload.push_back(static_cast<char>((idx * 73U + 19U) & 0xFFU));
  }
  const auto bin_path = writeBytesFile(temp_dir.path(), "garbage.bin", payload);
  runAllReadersOnFile(bin_path.string());
}

TEST(MalformedInputTests, NaNAndTruncatedTextHandledByAllReaders) {
  const ScopedTempDir temp_dir("nan_text");
  const std::string bad_text = "3\n"
                               "Lattice=\"0 0 0 0 0 0 0 0 0\"\n"
                               "Si NaN inf -inf\n"
                               "O 1e308 -1e308\n"
                               "ITEM: TIMESTEP\n"
                               "not_a_number\n"
                               "_cell_length_a -5.0\n";
  const auto text_path = writeBytesFile(temp_dir.path(), "bad.txt", bad_text);
  runAllReadersOnFile(text_path.string());
}

TEST(MalformedInputTests, ExpectedApiReturnsErrorOnMissingAndEmptyFiles) {
  const ScopedTempDir temp_dir("expected_api");
  const std::string missing_path = (temp_dir.path() / "missing.xyz").string();
  const auto empty_path = writeBytesFile(temp_dir.path(), "empty.xyz", "");

  const auto missing_struct =
      correlation::readers::readStructureExpected(missing_path, FileType::Xyz);
  EXPECT_FALSE(missing_struct.has_value());

  const auto missing_traj =
      correlation::readers::readTrajectoryExpected(missing_path, FileType::Xyz);
  EXPECT_FALSE(missing_traj.has_value());

  const auto empty_struct =
      correlation::readers::readStructureExpected(empty_path.string(), FileType::Xyz);
  EXPECT_FALSE(empty_struct.has_value());
}

} // namespace correlation::testing
