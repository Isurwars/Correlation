/**
 * @file DcdReader.cpp
 * @brief Implementation of binary CHARMM/NAMD/LAMMPS DCD trajectory reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "readers/DcdReader.hpp"
#include "readers/ReaderFactory.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace correlation::readers {

namespace {

const bool DCD_REGISTERED = ReaderFactory::registerTypeSafe<DcdReader>("DcdReader");

constexpr std::size_t MAX_DCD_RECORD_BYTES = 256ULL * 1024ULL * 1024ULL;
constexpr std::uint32_t MAX_DCD_ATOMS = 10'000'000U;

[[nodiscard]] bool readFortranRecord(std::ifstream &input, std::vector<char> &payload,
                                     std::uint64_t file_size) {
  std::uint32_t rec_len = 0U;
  if (!input.read(reinterpret_cast<char *>(&rec_len), sizeof(rec_len))) {
    return false;
  }
  const auto cur_pos = input.tellg();
  if (cur_pos < 0 || static_cast<std::uint64_t>(cur_pos) > file_size) {
    return false;
  }
  const std::uint64_t remaining = file_size - static_cast<std::uint64_t>(cur_pos);
  if (static_cast<std::size_t>(rec_len) > MAX_DCD_RECORD_BYTES ||
      static_cast<std::uint64_t>(rec_len) + sizeof(std::uint32_t) > remaining) {
    return false;
  }
  payload.resize(rec_len);
  if (rec_len > 0U && !input.read(payload.data(), static_cast<std::streamsize>(rec_len))) {
    return false;
  }
  std::uint32_t tail_len = 0U;
  if (!input.read(reinterpret_cast<char *>(&tail_len), sizeof(tail_len))) {
    return false;
  }
  return tail_len == rec_len;
}

template <typename T> [[nodiscard]] T readLe(const char *ptr) noexcept {
  T val{};
  std::memcpy(&val, ptr, sizeof(T));
  return val;
}

[[nodiscard]] core::Cell buildCellFromDcdFrame(const std::vector<float> &coord_x,
                                               const std::vector<float> &coord_y,
                                               const std::vector<float> &coord_z,
                                               const std::array<double, 6> &unit_cell,
                                               bool has_unit_cell) {
  std::array<real_t, 6> lat_params{static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                                   static_cast<real_t>(10.0), static_cast<real_t>(90.0),
                                   static_cast<real_t>(90.0), static_cast<real_t>(90.0)};
  if (has_unit_cell) {
    // CHARMM/LAMMPS stores [a, cos(gamma) or gamma, b, cos(beta) or beta, cos(alpha) or alpha, c]
    const auto to_deg = [](double val) {
      if (val >= -1.0 && val <= 1.0) {
        return std::acos(val) * (180.0 / 3.14159265358979323846);
      }
      return val;
    };
    lat_params[0] = static_cast<real_t>(std::max(unit_cell[0], 1e-3));
    lat_params[1] = static_cast<real_t>(std::max(unit_cell[2], 1e-3));
    lat_params[2] = static_cast<real_t>(std::max(unit_cell[5], 1e-3));
    lat_params[3] = static_cast<real_t>(to_deg(unit_cell[4]));
    lat_params[4] = static_cast<real_t>(to_deg(unit_cell[3]));
    lat_params[5] = static_cast<real_t>(to_deg(unit_cell[1]));
  }

  core::Cell cell(lat_params);
  const std::size_t n_atoms = coord_x.size();
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    cell.addAtom("X", {static_cast<real_t>(coord_x[idx]), static_cast<real_t>(coord_y[idx]),
                       static_cast<real_t>(coord_z[idx])});
  }
  return cell;
}

[[nodiscard]] bool readNextDcdFrame(std::ifstream &input, std::uint64_t file_size,
                                    bool has_extra_block, std::size_t coord_bytes,
                                    std::vector<char> &rec, std::vector<float> &coord_x,
                                    std::vector<float> &coord_y, std::vector<float> &coord_z,
                                    std::array<double, 6> &unit_cell) {
  if (has_extra_block) {
    if (!readFortranRecord(input, rec, file_size) || rec.size() < 48U) {
      return false;
    }
    for (std::size_t k_idx = 0U; k_idx < 6U; ++k_idx) {
      unit_cell.at(k_idx) = readLe<double>(rec.data() + (k_idx * sizeof(double)));
    }
  }
  if (!readFortranRecord(input, rec, file_size) || rec.size() != coord_bytes) {
    return false;
  }
  std::memcpy(coord_x.data(), rec.data(), coord_bytes);
  if (!readFortranRecord(input, rec, file_size) || rec.size() != coord_bytes) {
    return false;
  }
  std::memcpy(coord_y.data(), rec.data(), coord_bytes);
  if (!readFortranRecord(input, rec, file_size) || rec.size() != coord_bytes) {
    return false;
  }
  std::memcpy(coord_z.data(), rec.data(), coord_bytes);
  return true;
}

} // namespace

core::Trajectory DcdReader::readTrajectory(const std::string &filename,
                                           ProgressCallback progress_callback) {
  std::ifstream input(filename, std::ios::binary | std::ios::ate);
  if (!input) {
    throw std::runtime_error("Failed to open DCD trajectory file: " + filename);
  }
  const auto end_pos = input.tellg();
  if (end_pos < 0) {
    throw std::runtime_error("Failed to determine DCD file size: " + filename);
  }
  const auto file_size = static_cast<std::uint64_t>(end_pos);
  input.seekg(0, std::ios::beg);

  std::vector<char> rec;
  if (!readFortranRecord(input, rec, file_size) || rec.size() < 84U ||
      std::memcmp(rec.data(), "CORD", 4U) != 0) {
    throw std::runtime_error("Invalid DCD header (missing CORD magic): " + filename);
  }

  const auto n_frames_hdr = readLe<std::uint32_t>(rec.data() + 4U);
  const auto has_extra_block = readLe<std::uint32_t>(rec.data() + 44U) != 0U;

  if (!readFortranRecord(input, rec, file_size)) {
    throw std::runtime_error("Truncated DCD title record: " + filename);
  }
  if (!readFortranRecord(input, rec, file_size) || rec.size() < 4U) {
    throw std::runtime_error("Truncated DCD natoms record: " + filename);
  }
  const auto n_atoms = readLe<std::uint32_t>(rec.data());
  if (n_atoms > MAX_DCD_ATOMS ||
      static_cast<std::uint64_t>(n_atoms) * sizeof(float) > MAX_DCD_RECORD_BYTES) {
    throw std::runtime_error("DCD atom count exceeds safety limit: " + filename);
  }
  const std::size_t coord_bytes = static_cast<std::size_t>(n_atoms) * sizeof(float);

  core::Trajectory traj;
  std::vector<float> coord_x(n_atoms, 0.0F);
  std::vector<float> coord_y(n_atoms, 0.0F);
  std::vector<float> coord_z(n_atoms, 0.0F);

  std::size_t frame_idx = 0U;
  while (input.peek() != std::char_traits<char>::eof()) {
    std::array<double, 6> unit_cell{10.0, 90.0, 10.0, 90.0, 90.0, 10.0};
    if (!readNextDcdFrame(input, file_size, has_extra_block, coord_bytes, rec, coord_x, coord_y,
                          coord_z, unit_cell)) {
      break;
    }
    traj.addFrame(buildCellFromDcdFrame(coord_x, coord_y, coord_z, unit_cell, has_extra_block));
    ++frame_idx;
    if (progress_callback && n_frames_hdr > 0U) {
      progress_callback(
          std::min(1.0F, static_cast<float>(frame_idx) / static_cast<float>(n_frames_hdr)),
          "Reading DCD frames");
    }
  }

  if (progress_callback) {
    progress_callback(1.0F, "Loaded DCD trajectory");
  }
  return traj;
}

core::Cell DcdReader::readStructure(const std::string &filename,
                                    ProgressCallback progress_callback) {
  const auto traj = readTrajectory(filename, std::move(progress_callback));
  if (traj.getFrames().empty()) {
    throw std::runtime_error("DCD file contained no valid frames: " + filename);
  }
  return traj.getFrames().front();
}

} // namespace correlation::readers
