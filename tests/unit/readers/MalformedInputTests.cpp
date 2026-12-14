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

TEST(MalformedInputTests, HugeAndNegativeAtomCountsHandledByAllReaders) {
  const ScopedTempDir temp_dir("atom_counts");
  const auto huge_xyz = writeBytesFile(temp_dir.path(), "huge.xyz",
                                       "999999999\nLattice=\"10 0 0 0 10 0 0 0 10\"\nSi 0 0 0\n");
  runAllReadersOnFile(huge_xyz.string());

  const auto neg_xyz = writeBytesFile(temp_dir.path(), "neg.xyz",
                                      "-2147483648\nLattice=\"10 0 0 0 10 0 0 0 10\"\nSi 0 0 0\n");
  runAllReadersOnFile(neg_xyz.string());

  const auto huge_lammps = writeBytesFile(temp_dir.path(), "huge.lammpstrj",
                                          "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n999999999\n"
                                          "ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n"
                                          "ITEM: ATOMS id type x y z\n1 1 0.0 0.0 0.0\n");
  runAllReadersOnFile(huge_lammps.string());

  const auto huge_vasp =
      writeBytesFile(temp_dir.path(), "huge.poscar",
                     "HugePoscar\n1.0\n10 0 0\n0 10 0\n0 0 10\nSi\n999999999\nDirect\n0 0 0\n");
  runAllReadersOnFile(huge_vasp.string());

  const auto huge_dftb =
      writeBytesFile(temp_dir.path(), "huge.gen", "6666666666 S\nSi\n1 1 0.0 0.0 0.0\n");
  runAllReadersOnFile(huge_dftb.string());

  const auto neg_dftb = writeBytesFile(temp_dir.path(), "neg.gen", "-10 C\nSi\n1 1 0.0 0.0 0.0\n");
  runAllReadersOnFile(neg_dftb.string());
}

TEST(MalformedInputTests, CrlfBomAndEmbeddedNulBytesHandledByAllReaders) {
  const ScopedTempDir temp_dir("crlf_bom_nul");
  std::string payload = "\xEF\xBB\xBF"
                        "2\r\nLattice=\"10 0 0 0 10 0 0 0 10\"\r\nSi 1.0 2.0 3.0\r\n";
  payload.push_back('\0');
  payload += "O 4.0 5.0 6.0\r\n";
  const auto file_path = writeBytesFile(temp_dir.path(), "bom_nul.xyz", payload);
  runAllReadersOnFile(file_path.string());
}

TEST(MalformedInputTests, HugeSingleLineHandledByAllReaders) {
  const ScopedTempDir temp_dir("huge_line");
  const std::string payload(65536U, 'A');
  const auto file_path = writeBytesFile(temp_dir.path(), "longline.dat", payload);
  runAllReadersOnFile(file_path.string());
}

TEST(MalformedInputTests, DegenerateZeroAndCollinearLatticesHandledByAllReaders) {
  const ScopedTempDir temp_dir("degenerate_lattice");
  const auto zero_vasp =
      writeBytesFile(temp_dir.path(), "zero_lat.poscar",
                     "ZeroLat\n0.0\n0 0 0\n0 0 0\n0 0 0\nSi\n1\nDirect\n0 0 0\n");
  runAllReadersOnFile(zero_vasp.string());

  const auto collinear_vasp =
      writeBytesFile(temp_dir.path(), "collinear_lat.poscar",
                     "Collinear\n1.0\n5 0 0\n10 0 0\n15 0 0\nSi\n1\nCartesian\n1 0 0\n");
  runAllReadersOnFile(collinear_vasp.string());

  const auto bad_cif =
      writeBytesFile(temp_dir.path(), "bad_angles.cif",
                     "data_bad\n_cell_length_a 10.0\n_cell_length_b 10.0\n_cell_length_c 10.0\n"
                     "_cell_angle_alpha 180.0\n_cell_angle_beta 0.0\n_cell_angle_gamma -90.0\n"
                     "loop_\n_atom_site_label\n_atom_site_fract_x\n_atom_site_fract_y\n"
                     "_atom_site_fract_z\nSi1 0.0 0.0 0.0\n");
  runAllReadersOnFile(bad_cif.string());
}

TEST(MalformedInputTests, TruncatedFormatHeadersHandledByAllReaders) {
  const ScopedTempDir temp_dir("truncated");
  const auto trunc_pdb =
      writeBytesFile(temp_dir.path(), "trunc.pdb",
                     "CRYST1   10.000   10.000   10.000  90.00  90.00  90.00 P 1\n"
                     "ATOM      1  SI  MOL     1       1.000");
  runAllReadersOnFile(trunc_pdb.string());

  const auto trunc_gro = writeBytesFile(temp_dir.path(), "trunc.gro",
                                        "Truncated gro\n5\n    1SOL     OW    1   0.126   1.624\n");
  runAllReadersOnFile(trunc_gro.string());

  const auto trunc_dftb = writeBytesFile(temp_dir.path(), "trunc.gen", "4 S\nSi O\n1 1 0.0 0.0\n");
  runAllReadersOnFile(trunc_dftb.string());
}

} // namespace correlation::testing
