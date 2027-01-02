/**
 * @file CastepDensityReader.cpp
 * @brief Implementation of CASTEP `.den_fmt` / `.pot_fmt` / `.elf_fmt` volumetric grid reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepDensityReader.hpp"
#include "utils/NumberParse.hpp"
#include "utils/TextParse.hpp"

#include <array>
#include <fstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

using correlation::utils::lowerExtension;
using correlation::utils::parseDouble;
using correlation::utils::splitWhitespace;
using correlation::utils::trimCopy;

[[nodiscard]] std::optional<size_t> parsePosIndex(std::string_view tok) {
  if (const auto val = correlation::utils::parseInt<long long>(tok); val && *val > 0) {
    return static_cast<size_t>(*val);
  }
  return std::nullopt;
}

struct DensityHeader {
  std::vector<std::array<double, 3>> lattice_rows;
  std::array<size_t, 3> dims{0, 0, 0};
};

void parseDensityHeaderLine(std::string_view clean, DensityHeader &hdr) {
  if (clean.contains("fine FFT grid") || clean.contains("grid along")) {
    const auto tokens = splitWhitespace(clean);
    if (tokens.size() >= 3) {
      const auto dim_x = parsePosIndex(tokens[0]);
      const auto dim_y = parsePosIndex(tokens[1]);
      const auto dim_z = parsePosIndex(tokens[2]);
      if (dim_x && dim_y && dim_z) {
        hdr.dims = {*dim_x, *dim_y, *dim_z};
      }
    }
    return;
  }
  if (hdr.lattice_rows.size() < 3 && !clean.contains('!')) {
    const auto tokens = splitWhitespace(clean);
    if (tokens.size() == 3) {
      const auto x = parseDouble(tokens[0]);
      const auto y = parseDouble(tokens[1]);
      const auto z = parseDouble(tokens[2]);
      if (x && y && z) {
        hdr.lattice_rows.push_back({*x, *y, *z});
      }
    }
  }
}

[[nodiscard]] std::pair<std::string, std::string> gridMetaFromExtension(std::string_view ext) {
  if (ext == ".pot_fmt" || ext == ".cst_esp") {
    return {"electrostatic_potential", "eV"};
  }
  if (ext == ".elf_fmt") {
    return {"elf", "dimensionless"};
  }
  return {"charge_density", "e/A^3"};
}

[[nodiscard]] core::Cell buildGridCell(const DensityHeader &hdr, const CalculationResult &result) {
  if (hdr.lattice_rows.size() == 3) {
    const math::Vector3<real_t> a{static_cast<real_t>(hdr.lattice_rows[0][0]),
                                  static_cast<real_t>(hdr.lattice_rows[0][1]),
                                  static_cast<real_t>(hdr.lattice_rows[0][2])};
    const math::Vector3<real_t> b{static_cast<real_t>(hdr.lattice_rows[1][0]),
                                  static_cast<real_t>(hdr.lattice_rows[1][1]),
                                  static_cast<real_t>(hdr.lattice_rows[1][2])};
    const math::Vector3<real_t> c{static_cast<real_t>(hdr.lattice_rows[2][0]),
                                  static_cast<real_t>(hdr.lattice_rows[2][1]),
                                  static_cast<real_t>(hdr.lattice_rows[2][2])};
    return core::Cell(a, b, c);
  }
  if (result.trajectory.has_value() && result.trajectory->getFrameCount() > 0) {
    return result.trajectory->getFrame(0);
  }
  return core::Cell({static_cast<real_t>(1.0), static_cast<real_t>(1.0), static_cast<real_t>(1.0),
                     static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                     static_cast<real_t>(90.0)});
}

void parseVoxelLine(std::string_view clean, const std::array<size_t, 3> &dims,
                    std::vector<double> &primary, std::vector<double> &spin, bool &has_spin,
                    size_t &voxels_read) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 4) {
    return;
  }
  const auto idx_x = parsePosIndex(tokens[0]);
  const auto idx_y = parsePosIndex(tokens[1]);
  const auto idx_z = parsePosIndex(tokens[2]);
  const auto val = parseDouble(tokens[3]);
  if (!idx_x || !idx_y || !idx_z || !val) {
    return;
  }
  if (*idx_x > dims[0] || *idx_y > dims[1] || *idx_z > dims[2]) {
    return;
  }
  const size_t idx = ((*idx_x - 1) * dims[1] + (*idx_y - 1)) * dims[2] + (*idx_z - 1);
  primary[idx] = *val;
  ++voxels_read;

  if (tokens.size() >= 5) {
    if (const auto s_val = parseDouble(tokens[4])) {
      if (spin.empty()) {
        spin.assign(primary.size(), 0.0);
      }
      spin[idx] = *s_val;
      has_spin = true;
    }
  }
}

} // namespace

bool CastepDensityReader::canParse(const std::filesystem::path &path) const {
  const std::string ext = lowerExtension(path);
  return ext == ".den_fmt" || ext == ".pot_fmt" || ext == ".cst_esp" || ext == ".elf_fmt";
}

std::expected<void, std::string> CastepDensityReader::parseInto(const std::filesystem::path &path,
                                                                CalculationResult &result) const {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepDensityReader: cannot open file: " + path.string());
  }

  DensityHeader hdr;
  bool in_header = false;
  bool header_done = false;
  std::vector<double> primary;
  std::vector<double> spin;
  bool has_spin = false;
  size_t voxels_read = 0;

  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.empty()) {
      continue;
    }
    if (clean == "BEGIN header") {
      in_header = true;
      continue;
    }
    if (clean == "END header") {
      in_header = false;
      header_done = true;
      constexpr size_t MAX_VOXELS = 256ULL * 1024ULL * 1024ULL;
      if (hdr.dims[0] == 0 || hdr.dims[1] == 0 || hdr.dims[2] == 0) {
        return std::unexpected("CastepDensityReader: missing FFT grid dimensions in " +
                               path.string());
      }
      if (hdr.dims[0] > MAX_VOXELS || hdr.dims[1] > MAX_VOXELS / hdr.dims[0] ||
          hdr.dims[2] > MAX_VOXELS / (hdr.dims[0] * hdr.dims[1])) {
        return std::unexpected("CastepDensityReader: FFT grid dimensions exceed safety limit in " +
                               path.string());
      }
      primary.assign(hdr.dims[0] * hdr.dims[1] * hdr.dims[2], 0.0);
      continue;
    }
    if (in_header) {
      parseDensityHeaderLine(clean, hdr);
    } else if (header_done) {
      parseVoxelLine(clean, hdr.dims, primary, spin, has_spin, voxels_read);
    }
  }

  if (voxels_read == 0) {
    return std::unexpected("CastepDensityReader: no volumetric grid data found in " +
                           path.string());
  }

  const core::Cell grid_cell = buildGridCell(hdr, result);
  const std::string ext = lowerExtension(path);
  const auto [grid_name, units] = gridMetaFromExtension(ext);
  if (ext == ".cst_esp") {
    constexpr double HARTREE_TO_EV = 27.211386245988;
    for (double &val : primary) {
      val *= HARTREE_TO_EV;
    }
  }
  result.grids.emplace_back(grid_cell, hdr.dims, std::move(primary), grid_name, units);
  if (has_spin) {
    result.grids.emplace_back(grid_cell, hdr.dims, std::move(spin), "spin_density", "e/A^3");
  }
  if (result.origin == CodeOrigin::Unknown) {
    result.origin = CodeOrigin::CASTEP;
  }
  return {};
}

} // namespace correlation::results::parsers
