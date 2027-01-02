/**
 * @file XsfVolumetricReader.cpp
 * @brief Implementation of XCrySDen / QE pp.x .xsf 3D volumetric grid reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/XsfVolumetricReader.hpp"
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

[[nodiscard]] bool readVector3Line(std::istream &input, math::Vector3<real_t> &vec) {
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.empty()) {
      continue;
    }
    if (tokens.size() < 3U) {
      return false;
    }
    const auto val_x = utils::parseDouble(tokens[0]);
    const auto val_y = utils::parseDouble(tokens[1]);
    const auto val_z = utils::parseDouble(tokens[2]);
    if (!val_x || !val_y || !val_z) {
      return false;
    }
    vec = math::Vector3<real_t>{static_cast<real_t>(*val_x), static_cast<real_t>(*val_y),
                                static_cast<real_t>(*val_z)};
    return true;
  }
  return false;
}

[[nodiscard]] std::expected<core::VolumetricGrid, std::string>
parseDatagrid3DBlock(std::istream &input, std::string grid_name) {
  std::string line;
  std::vector<std::string_view> dim_tokens;
  while (std::getline(input, line)) {
    dim_tokens = splitWhitespace(line);
    if (!dim_tokens.empty()) {
      break;
    }
  }
  if (dim_tokens.size() < 3U) {
    return std::unexpected("XsfVolumetricReader: missing 3D grid dimensions.");
  }
  const auto dim_x = utils::parseInt<std::size_t>(dim_tokens[0]);
  const auto dim_y = utils::parseInt<std::size_t>(dim_tokens[1]);
  const auto dim_z = utils::parseInt<std::size_t>(dim_tokens[2]);
  if (!dim_x || !dim_y || !dim_z || *dim_x == 0U || *dim_y == 0U || *dim_z == 0U) {
    return std::unexpected("XsfVolumetricReader: invalid 3D grid dimensions.");
  }

  math::Vector3<real_t> origin_vec{};
  math::Vector3<real_t> vec_a{};
  math::Vector3<real_t> vec_b{};
  math::Vector3<real_t> vec_c{};
  if (!readVector3Line(input, origin_vec) || !readVector3Line(input, vec_a) ||
      !readVector3Line(input, vec_b) || !readVector3Line(input, vec_c)) {
    return std::unexpected("XsfVolumetricReader: malformed datagrid spanning vectors.");
  }

  constexpr std::size_t MAX_VOXELS = 256ULL * 1024ULL * 1024ULL;
  if (*dim_x > MAX_VOXELS || *dim_y > MAX_VOXELS / (*dim_x) ||
      *dim_z > MAX_VOXELS / ((*dim_x) * (*dim_y))) {
    return std::unexpected("XsfVolumetricReader: 3D grid dimensions exceed safety limit.");
  }
  const std::size_t total = (*dim_x) * (*dim_y) * (*dim_z);
  std::vector<double> fortran_vals;
  fortran_vals.reserve(total);
  while (fortran_vals.size() < total && std::getline(input, line)) {
    if (line.contains("END_DATAGRID_3D")) {
      break;
    }
    for (const auto tok : splitWhitespace(line)) {
      const auto val = utils::parseDouble(tok);
      if (!val) {
        return std::unexpected("XsfVolumetricReader: invalid grid scalar value.");
      }
      fortran_vals.push_back(*val);
      if (fortran_vals.size() == total) {
        break;
      }
    }
  }
  if (fortran_vals.size() != total) {
    return std::unexpected("XsfVolumetricReader: truncated 3D datagrid values.");
  }

  core::Cell cell(vec_a, vec_b, vec_c);
  auto row_major = reorderFortranToRowMajor(fortran_vals, *dim_x, *dim_y, *dim_z);
  return core::VolumetricGrid(std::move(cell), {*dim_x, *dim_y, *dim_z}, std::move(row_major),
                              std::move(grid_name), "a.u.");
}

} // namespace

bool XsfVolumetricReader::canParse(const std::filesystem::path &path) const {
  return toLowerCopy(path.extension().string()) == ".xsf";
}

std::expected<void, std::string> XsfVolumetricReader::parseInto(const std::filesystem::path &path,
                                                                CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("XsfVolumetricReader: failed to open " + path.string());
  }

  bool found_grid = false;
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (!tokens.empty() && tokens[0].starts_with("BEGIN_DATAGRID_3D")) {
      std::string grid_name = path.stem().string();
      if (tokens[0].size() > 18U) {
        grid_name = std::string(tokens[0].substr(18U));
      }
      auto grid = parseDatagrid3DBlock(input, std::move(grid_name));
      if (!grid) {
        return std::unexpected(grid.error());
      }
      result.grids.push_back(std::move(*grid));
      found_grid = true;
    }
  }
  if (!found_grid) {
    return std::unexpected("XsfVolumetricReader: no BEGIN_DATAGRID_3D block found in " +
                           path.string());
  }
  result.origin = CodeOrigin::QuantumEspresso;
  return {};
}

} // namespace correlation::results::parsers
