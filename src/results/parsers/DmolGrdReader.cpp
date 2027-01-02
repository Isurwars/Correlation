/**
 * @file DmolGrdReader.cpp
 * @brief Implementation of DMol3 / InsightII .grd 3D volumetric grid reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/DmolGrdReader.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string toLowerCopy(std::string_view text) {
  std::string out(text);
  std::ranges::transform(
      out, out.begin(), [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return out;
}

[[nodiscard]] std::vector<std::string_view> splitWhitespace(std::string_view line) {
  constexpr std::string_view DELIMS = " \t\r\n";
  std::vector<std::string_view> tokens;
  std::size_t cursor = 0U;
  while (cursor < line.size()) {
    const std::size_t start = line.find_first_not_of(DELIMS, cursor);
    if (start == std::string_view::npos) {
      break;
    }
    const std::size_t stop = line.find_first_of(DELIMS, start);
    const std::size_t finish = (stop == std::string_view::npos) ? line.size() : stop;
    tokens.push_back(line.substr(start, finish - start));
    cursor = finish;
  }
  return tokens;
}

[[nodiscard]] std::vector<double>
reorderFortranToRowMajor(const std::vector<double> &fortran_vals, std::size_t dim_x,
                         std::size_t dim_y, std::size_t dim_z) {
  const std::size_t total = dim_x * dim_y * dim_z;
  if (fortran_vals.size() != total) {
    return {};
  }
  std::vector<double> row_major(total);
  for (std::size_t idx_k = 0U; idx_k < dim_z; ++idx_k) {
    for (std::size_t idx_j = 0U; idx_j < dim_y; ++idx_j) {
      const std::size_t src = (idx_k * dim_y * dim_x) + (idx_j * dim_x);
      std::size_t dst = (idx_j * dim_z) + idx_k;
      for (std::size_t idx_i = 0U; idx_i < dim_x; ++idx_i, dst += dim_y * dim_z) {
        row_major[dst] = fortran_vals[src + idx_i];
      }
    }
  }
  return row_major;
}

[[nodiscard]] std::expected<std::array<real_t, 6>, std::string>
parseLatticeLine(std::string_view line) {
  const auto tokens = splitWhitespace(line);
  if (tokens.size() < 6U) {
    return std::unexpected("DmolGrdReader: malformed lattice parameters line.");
  }
  std::array<real_t, 6> params{};
  for (std::size_t idx = 0U; idx < 6U; ++idx) {
    const auto val = utils::parseDouble(tokens[idx]);
    if (!val) {
      return std::unexpected("DmolGrdReader: invalid lattice parameter value.");
    }
    params.at(idx) = static_cast<real_t>(*val);
  }
  return params;
}

[[nodiscard]] std::expected<std::array<std::size_t, 3>, std::string>
parseDimsLine(std::string_view line) {
  const auto tokens = splitWhitespace(line);
  if (tokens.size() < 3U) {
    return std::unexpected("DmolGrdReader: malformed grid dimensions line.");
  }
  const auto nx_val = utils::parseInt<std::size_t>(tokens[0]);
  const auto ny_val = utils::parseInt<std::size_t>(tokens[1]);
  const auto nz_val = utils::parseInt<std::size_t>(tokens[2]);
  constexpr std::size_t MAX_GRID_DIM = 16384U;
  if (!nx_val || !ny_val || !nz_val || *nx_val == 0U || *ny_val == 0U || *nz_val == 0U ||
      *nx_val >= MAX_GRID_DIM || *ny_val >= MAX_GRID_DIM || *nz_val >= MAX_GRID_DIM) {
    return std::unexpected("DmolGrdReader: invalid or out-of-range grid dimensions.");
  }
  return std::array<std::size_t, 3>{*nx_val + 1U, *ny_val + 1U, *nz_val + 1U};
}

} // namespace

bool DmolGrdReader::canParse(const std::filesystem::path &path) const {
  return toLowerCopy(path.extension().string()) == ".grd";
}

std::expected<void, std::string> DmolGrdReader::parseInto(const std::filesystem::path &path,
                                                          CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("DmolGrdReader: failed to open " + path.string());
  }

  std::string title_line;
  std::string format_line;
  std::string lattice_line;
  std::string dims_line;
  std::string order_line;
  if (!std::getline(input, title_line) || !std::getline(input, format_line) ||
      !std::getline(input, lattice_line) || !std::getline(input, dims_line) ||
      !std::getline(input, order_line)) {
    return std::unexpected("DmolGrdReader: truncated .grd header.");
  }

  const auto params = parseLatticeLine(lattice_line);
  if (!params) {
    return std::unexpected(params.error());
  }
  const auto dims = parseDimsLine(dims_line);
  if (!dims) {
    return std::unexpected(dims.error());
  }

  constexpr std::size_t MAX_VOXELS = 256ULL * 1024ULL * 1024ULL;
  if (dims->at(0) > MAX_VOXELS || dims->at(1) > MAX_VOXELS / dims->at(0) ||
      dims->at(2) > MAX_VOXELS / (dims->at(0) * dims->at(1))) {
    return std::unexpected("DmolGrdReader: grid voxel count exceeds safety limit.");
  }
  const std::size_t total = dims->at(0) * dims->at(1) * dims->at(2);
  std::vector<double> fortran_vals;
  fortran_vals.reserve(total);
  std::string line;
  while (fortran_vals.size() < total && std::getline(input, line)) {
    for (const auto tok : splitWhitespace(line)) {
      const auto val = utils::parseDouble(tok);
      if (!val) {
        return std::unexpected("DmolGrdReader: invalid scalar value in .grd data.");
      }
      fortran_vals.push_back(*val);
      if (fortran_vals.size() == total) {
        break;
      }
    }
  }
  if (fortran_vals.size() != total) {
    return std::unexpected("DmolGrdReader: truncated scalar values in .grd file.");
  }

  core::Cell cell(*params);
  auto row_major = reorderFortranToRowMajor(fortran_vals, dims->at(0), dims->at(1), dims->at(2));
  result.grids.emplace_back(std::move(cell), *dims, std::move(row_major), path.stem().string(),
                            "e/A^3");
  result.origin = CodeOrigin::DMol3;
  return {};
}

} // namespace correlation::results::parsers
