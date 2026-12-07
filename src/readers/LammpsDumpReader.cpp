/**
 * @file LammpsDumpReader.cpp
 * @brief Implementation of the LAMMPS dump file reader with memory-mapped lazy
 *        loading.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */
#include "readers/LammpsDumpReader.hpp"
#include "core/MappedFile.hpp"
#include "readers/NaturalSort.hpp"
#include "readers/ReaderFactory.hpp"

#include <algorithm>
#include <array>
#include <cerrno>
#include <charconv>
#include <cstdlib>
#include <cstring>
#include <optional>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string_view>

namespace correlation::readers {

namespace {

// Automatic registration
const bool REGISTERED = ReaderFactory::registerTypeSafe<LammpsDumpReader>("LammpsDumpReader");

// ---------------------------------------------------------------------------
// Helper: advance past the current line ending (\r\n or \n)
// ---------------------------------------------------------------------------
inline size_t skipLineEnding(const char *data, size_t total, size_t pos) {
  if (pos < total && data[pos] == '\r') {
    ++pos;
  }
  if (pos < total && data[pos] == '\n') {
    ++pos;
  }
  return pos;
}

// ---------------------------------------------------------------------------
// Helper: find end of the current line (position of \n or \r)
// ---------------------------------------------------------------------------
inline size_t findLineEnd(const char *data, size_t total, size_t pos) {
  while (pos < total && data[pos] != '\n' && data[pos] != '\r') {
    ++pos;
  }
  return pos;
}

// ---------------------------------------------------------------------------
// Helper: extract a line as std::string from [pos, lineEnd)
// ---------------------------------------------------------------------------
inline std::string extractLine(const char *data, size_t pos, size_t line_end) {
  return {data + pos, line_end - pos};
}

inline void tokenizeLine(std::string_view line, std::vector<std::string_view> &fields) {
  fields.clear();
  size_t idx = 0;
  const size_t len = line.size();
  while (idx < len) {
    while (idx < len && std::isspace(static_cast<unsigned char>(line[idx])) != 0) {
      ++idx;
    }
    if (idx >= len) {
      break;
    }
    const size_t start = idx;
    while (idx < len && std::isspace(static_cast<unsigned char>(line[idx])) == 0) {
      ++idx;
    }
    fields.emplace_back(line.data() + start, idx - start);
  }
}

[[nodiscard]] inline bool parseRealField(std::string_view token, real_t &out) noexcept {
  if (token.empty()) {
    return false;
  }
  std::array<char, 64> buf{};
  const char *c_str = nullptr;
  std::string fallback;
  if (token.size() < buf.size()) {
    std::memcpy(buf.data(), token.data(), token.size());
    buf.at(token.size()) = '\0';
    c_str = buf.data();
  } else {
    fallback = std::string(token);
    c_str = fallback.c_str();
  }
  char *end_ptr = nullptr;
  errno = 0;
  const double val = std::strtod(c_str, &end_ptr);
  if (end_ptr != c_str + token.size() || errno == ERANGE) {
    return false;
  }
  out = static_cast<real_t>(val);
  return true;
}

[[nodiscard]] inline int64_t parseAtomIdOrDefault(std::string_view token,
                                                  int64_t fallback) noexcept {
  int64_t parsed_id = fallback;
  const auto [ptr, ec] = std::from_chars(token.data(), token.data() + token.size(), parsed_id);
  return (ec == std::errc()) ? parsed_id : fallback;
}

struct ParsedAtomRecord {
  int64_t id{0};
  std::string symbol;
  correlation::math::Vector3<real_t> pos;
};

// Struct to encapsulate parsing a single LAMMPS dump frame.
struct LammpsFrameParser {
  const char *data = nullptr;
  size_t size = 0;
  size_t offset = 0;
  size_t line_end = 0;

  std::string nextLine() {
    line_end = findLineEnd(data, size, offset);
    const std::string line = extractLine(data, offset, line_end);
    offset = skipLineEnding(data, size, line_end);
    return line;
  }

  std::string_view nextLineView() {
    line_end = findLineEnd(data, size, offset);
    const std::string_view line(data + offset, line_end - offset);
    offset = skipLineEnding(data, size, line_end);
    return line;
  }

  int parseAtomCount() {
    nextLineView(); // "ITEM: NUMBER OF ATOMS"
    const std::string line = nextLine();
    int num_atoms = 0;
    try {
      num_atoms = std::stoi(line);
    } catch (const std::exception &) {
      throw std::runtime_error("Failed to parse atom count in LAMMPS dump frame");
    }
    if (num_atoms <= 0) {
      throw std::runtime_error("Invalid LAMMPS dump frame: non-positive atom count: " +
                               std::to_string(num_atoms));
    }
    return num_atoms;
  }

  correlation::core::Cell parseBoxBounds(correlation::math::Vector3<real_t> &origin) {
    const std::string line = nextLine(); // "ITEM: BOX BOUNDS ..."
    const bool triclinic = line.contains("xy");

    real_t xlo = 0.0;
    real_t xhi = 0.0;
    real_t ylo = 0.0;
    real_t yhi = 0.0;
    real_t zlo = 0.0;
    real_t zhi = 0.0;
    real_t x_y = 0.0;
    real_t x_z = 0.0;
    real_t y_z = 0.0;

    if (triclinic) {
      std::stringstream(nextLine()) >> xlo >> xhi >> x_y;
      std::stringstream(nextLine()) >> ylo >> yhi >> x_z;
      std::stringstream(nextLine()) >> zlo >> zhi >> y_z;
      origin = {xlo, ylo, zlo};
      const real_t l_x = xhi - xlo;
      const real_t l_y = yhi - ylo;
      const real_t l_z = zhi - zlo;
      return correlation::core::Cell({l_x, 0.0, 0.0}, {x_y, l_y, 0.0}, {x_z, y_z, l_z});
    }
    std::stringstream(nextLine()) >> xlo >> xhi;
    std::stringstream(nextLine()) >> ylo >> yhi;
    std::stringstream(nextLine()) >> zlo >> zhi;
    origin = {xlo, ylo, zlo};
    return correlation::core::Cell({xhi - xlo, 0.0, 0.0}, {0.0, yhi - ylo, 0.0},
                                   {0.0, 0.0, zhi - zlo});
  }

  struct ColumnLayout {
    int col_id = -1;
    int col_type = -1;
    int col_element = -1;
    int col_x = -1;
    int col_y = -1;
    int col_z = -1;
    bool scaled_coords = false;
  };

  static void assignColumnRole(std::string_view col_name, int col_idx, ColumnLayout &layout) {
    if (col_name == "id") {
      layout.col_id = col_idx;
    } else if (col_name == "type") {
      layout.col_type = col_idx;
    } else if (col_name == "element") {
      layout.col_element = col_idx;
    } else if (col_name == "x" || col_name == "xu") {
      layout.col_x = col_idx;
    } else if (col_name == "y" || col_name == "yu") {
      layout.col_y = col_idx;
    } else if (col_name == "z" || col_name == "zu") {
      layout.col_z = col_idx;
    } else if (col_name == "xs" || col_name == "xsu") {
      layout.col_x = col_idx;
      layout.scaled_coords = true;
    } else if (col_name == "ys" || col_name == "ysu") {
      layout.col_y = col_idx;
      layout.scaled_coords = true;
    } else if (col_name == "zs" || col_name == "zsu") {
      layout.col_z = col_idx;
      layout.scaled_coords = true;
    }
  }

  ColumnLayout parseAtomsHeader() {
    const std::string_view line = nextLineView(); // "ITEM: ATOMS ..."
    std::vector<std::string_view> tokens;
    tokenizeLine(line, tokens);

    ColumnLayout layout;
    for (size_t i = 2; i < tokens.size(); ++i) {
      assignColumnRole(tokens[i], static_cast<int>(i - 2), layout);
    }
    return layout;
  }

  static std::string resolveElementSymbol(std::span<const std::string_view> fields, int row_idx,
                                          const ColumnLayout &layout) {
    const int num_fields = static_cast<int>(fields.size());
    if (layout.col_element >= 0 && layout.col_element < num_fields) {
      return std::string(fields[layout.col_element]);
    }
    if (layout.col_type >= 0 && layout.col_type < num_fields) {
      return std::string(fields[layout.col_type]);
    }
    if (layout.col_id >= 0 && layout.col_id < num_fields) {
      return std::string(fields[layout.col_id]);
    }
    return std::to_string(row_idx + 1);
  }

  static std::optional<ParsedAtomRecord>
  parseSingleAtomRecord(std::span<const std::string_view> fields, int row_idx,
                        const ColumnLayout &layout,
                        const correlation::math::Matrix3<real_t> &lattice_vector,
                        const correlation::math::Vector3<real_t> &origin) {
    const int num_fields = static_cast<int>(fields.size());
    if (layout.col_x >= num_fields || layout.col_y >= num_fields || layout.col_z >= num_fields) {
      return std::nullopt;
    }

    real_t raw_x = 0.0;
    real_t raw_y = 0.0;
    real_t raw_z = 0.0;
    if (!parseRealField(fields[layout.col_x], raw_x) ||
        !parseRealField(fields[layout.col_y], raw_y) ||
        !parseRealField(fields[layout.col_z], raw_z)) {
      return std::nullopt;
    }

    const int64_t fallback_id = static_cast<int64_t>(row_idx) + 1;
    const int64_t atom_id = (layout.col_id >= 0 && layout.col_id < num_fields)
                                ? parseAtomIdOrDefault(fields[layout.col_id], fallback_id)
                                : fallback_id;

    const correlation::math::Vector3<real_t> pos =
        layout.scaled_coords
            ? (lattice_vector * correlation::math::Vector3<real_t>{raw_x, raw_y, raw_z})
            : correlation::math::Vector3<real_t>{raw_x - origin.x(), raw_y - origin.y(),
                                                 raw_z - origin.z()};

    return ParsedAtomRecord{
        .id = atom_id,
        .symbol = resolveElementSymbol(fields, row_idx, layout),
        .pos = pos,
    };
  }

  void parseAtomLines(correlation::core::Cell &frame, int num_atoms, const ColumnLayout &layout,
                      const correlation::math::Vector3<real_t> &origin) {
    if (layout.col_x == -1 || layout.col_y == -1 || layout.col_z == -1) {
      return; // Cannot parse positions — return empty frame
    }

    const auto &lattice_vector = frame.latticeVectors();
    std::vector<std::string_view> fields;
    fields.reserve(12);
    std::vector<ParsedAtomRecord> records;
    constexpr size_t K_MAX_INITIAL_RESERVE = 65536U;
    const size_t remaining_bytes = (offset < size) ? (size - offset) : 0U;
    const auto safe_reserve = std::min<size_t>(
        {static_cast<size_t>(std::max(0, num_atoms)), remaining_bytes, K_MAX_INITIAL_RESERVE});
    records.reserve(safe_reserve);

    for (int i = 0; i < num_atoms && offset < size; ++i) {
      tokenizeLine(nextLineView(), fields);
      if (auto rec = parseSingleAtomRecord(fields, i, layout, lattice_vector, origin)) {
        records.push_back(std::move(*rec));
      }
    }

    frame.reserveAtoms(records.size());
    if (layout.col_id >= 0 && records.size() > 1) {
      // Sort lightweight indices rather than ParsedAtomRecord (which carries over-aligned
      // alignas(32) Vector3<double> in double precision, triggering GCC 13 libstdc++
      // _Temporary_buffer under-alignment SIGSEGV in std::ranges::stable_sort).
      std::vector<size_t> order(records.size());
      for (size_t idx = 0; idx < order.size(); ++idx) {
        order[idx] = idx;
      }
      std::ranges::stable_sort(order, {}, [&](size_t idx) { return records[idx].id; });
      for (const size_t idx : order) {
        frame.addAtom(records[idx].symbol, records[idx].pos);
      }
    } else {
      for (const auto &rec : records) {
        frame.addAtom(rec.symbol, rec.pos);
      }
    }
  }
};

} // namespace

// ---------------------------------------------------------------------------
// parseDumpFrame — parses a single frame from a memory region
// ---------------------------------------------------------------------------
correlation::core::Cell LammpsDumpReader::parseDumpFrame(const char *data, size_t size) {
  LammpsFrameParser parser{.data = data, .size = size, .offset = 0, .line_end = 0};

  // --- ITEM: TIMESTEP ---
  parser.nextLineView(); // "ITEM: TIMESTEP"
  parser.nextLineView(); // timestep value (ignored)

  // --- NUMBER OF ATOMS ---
  const int num_atoms = parser.parseAtomCount();

  // --- BOX BOUNDS & Build the Cell ---
  correlation::math::Vector3<real_t> origin{0.0, 0.0, 0.0};
  correlation::core::Cell frame = parser.parseBoxBounds(origin);

  // --- ATOMS header — discover column layout ---
  const auto layout = parser.parseAtomsHeader();

  // --- Atom lines ---
  parser.parseAtomLines(frame, num_atoms, layout, origin);

  return frame;
}

// ---------------------------------------------------------------------------
// readStructure — returns the first frame
// ---------------------------------------------------------------------------
correlation::core::Cell
LammpsDumpReader::readStructure(const std::string &filename,
                                std::function<void(float, const std::string &)> progress_callback) {
  const auto traj = readTrajectory(filename, progress_callback);
  if (traj.getFrameCount() == 0) {
    throw std::runtime_error("No frames found in LAMMPS dump file: " + filename);
  }
  return traj.getFrame(0);
}

namespace {

// ---------------------------------------------------------------------------
// Helper: extract integer timestep value from frame starting at frame_start
// ---------------------------------------------------------------------------
inline std::optional<int64_t> parseTimestepValue(const char *data, size_t total_size,
                                                 size_t frame_start) {
  const size_t line1_end = findLineEnd(data, total_size, frame_start);
  const size_t val_start = skipLineEnding(data, total_size, line1_end);
  if (val_start >= total_size) {
    return std::nullopt;
  }
  const size_t val_end = findLineEnd(data, total_size, val_start);
  std::string_view val_str(data + val_start, val_end - val_start);
  while (!val_str.empty() && std::isspace(static_cast<unsigned char>(val_str.front())) != 0) {
    val_str.remove_prefix(1);
  }
  while (!val_str.empty() && std::isspace(static_cast<unsigned char>(val_str.back())) != 0) {
    val_str.remove_suffix(1);
  }
  int64_t step = 0;
  const auto [ptr, ec] = std::from_chars(val_str.data(), val_str.data() + val_str.size(), step);
  if (ec == std::errc()) {
    return step;
  }
  return std::nullopt;
}

// ---------------------------------------------------------------------------
// Helper: find byte offsets of all frame starts in a memory-mapped file
// ---------------------------------------------------------------------------
inline std::vector<size_t> findFrameStarts(const char *data, size_t total_size) {
  std::vector<size_t> frame_offsets;
  const char *needle = "ITEM: TIMESTEP";
  const size_t needle_len = std::strlen(needle);

  size_t pos = 0;
  while (pos < total_size) {
    const bool at_line_start = (pos == 0) || (pos > 0 && (data[pos - 1] == '\n'));
    if (at_line_start && pos + needle_len <= total_size &&
        std::memcmp(data + pos, needle, needle_len) == 0) {
      frame_offsets.push_back(pos);
    }
    pos = findLineEnd(data, total_size, pos);
    pos = skipLineEnding(data, total_size, pos);
  }
  return frame_offsets;
}

// ---------------------------------------------------------------------------
// Helper: process frame slices in a single mapped file, checking timesteps
// ---------------------------------------------------------------------------
inline void processFileFrames(const std::shared_ptr<correlation::core::MappedFile> &mapped,
                              uint32_t file_idx, const std::string &filename,
                              std::vector<correlation::core::Trajectory::MappedFrameSlice> &slices,
                              std::optional<int64_t> &last_timestep) {
  const char *data = mapped->data();
  const size_t total_size = mapped->size();
  std::vector<size_t> frame_offsets = findFrameStarts(data, total_size);

  if (frame_offsets.empty()) {
    throw std::runtime_error("No frames found in LAMMPS dump file: " + filename);
  }

  frame_offsets.push_back(total_size);

  for (size_t i = 0; i + 1 < frame_offsets.size(); ++i) {
    const size_t frame_start = frame_offsets[i];
    const size_t frame_end = frame_offsets[i + 1];
    const auto step_opt = parseTimestepValue(data, total_size, frame_start);

    if (step_opt.has_value()) {
      const int64_t step = *step_opt;
      if (last_timestep.has_value()) {
        if (step < *last_timestep) {
          throw std::runtime_error("LAMMPS frames out of chronological order: timestep " +
                                   std::to_string(step) + " preceded by " +
                                   std::to_string(*last_timestep) + " in file: " + filename);
        }
        if (step == *last_timestep) {
          // Deduplicate consecutive identical timesteps (restart checkpoint boundary)
          continue;
        }
      }
      last_timestep = step;
    }

    slices.push_back({
        .file_index = file_idx,
        .offset = frame_start,
        .size = frame_end - frame_start,
    });
  }
}

} // namespace

// ---------------------------------------------------------------------------
// readTrajectory — multi-file memory-mapped lazy loading
// ---------------------------------------------------------------------------
correlation::core::Trajectory LammpsDumpReader::readTrajectory(
    const std::vector<std::string> &filenames,
    std::function<void(float, const std::string &)> progress_callback) {

  if (filenames.empty()) {
    throw std::runtime_error("No files provided for LAMMPS dump trajectory reading.");
  }

  std::vector<std::string> sorted_files = filenames;
  naturalSort(sorted_files);

  if (progress_callback) {
    progress_callback(0.0F, "Opening LAMMPS dump files...");
  }

  std::vector<std::shared_ptr<correlation::core::MappedFile>> mapped_files;
  mapped_files.reserve(sorted_files.size());
  std::vector<correlation::core::Trajectory::MappedFrameSlice> frame_slices;
  std::optional<int64_t> last_timestep;

  for (size_t f_idx = 0; f_idx < sorted_files.size(); ++f_idx) {
    const auto &file_path = sorted_files[f_idx];
    const auto mapped_file = std::make_shared<correlation::core::MappedFile>(file_path);
    mapped_files.push_back(mapped_file);

    processFileFrames(mapped_file, static_cast<uint32_t>(f_idx), file_path, frame_slices,
                      last_timestep);

    if (progress_callback && !sorted_files.empty()) {
      const float progress =
          static_cast<float>(f_idx + 1) / static_cast<float>(sorted_files.size());
      progress_callback(progress, "Processed " + file_path);
    }
  }

  if (frame_slices.empty()) {
    throw std::runtime_error("No frames found across LAMMPS dump files.");
  }

  if (progress_callback) {
    progress_callback(1.0F, "LAMMPS dump files loaded.");
  }

  const auto parser = [](const char *buf, size_t size) { return parseDumpFrame(buf, size); };
  return {std::move(mapped_files), std::move(frame_slices), parser, 1.0};
}

// ---------------------------------------------------------------------------
// readTrajectory — single file or wildcard pattern
// ---------------------------------------------------------------------------
correlation::core::Trajectory LammpsDumpReader::readTrajectory(
    const std::string &filename,
    std::function<void(float, const std::string &)> progress_callback) {
  if (filename.contains('*') || filename.contains('?')) {
    const auto files = expandWildcards(filename);
    return readTrajectory(files, std::move(progress_callback));
  }
  return readTrajectory(std::vector<std::string>{filename}, std::move(progress_callback));
}

} // namespace correlation::readers
