/**
 * @file VaspVolumetricReader.cpp
 * @brief Implementation of VASP CHGCAR / LOCPOT / ELFCAR volumetric grid reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspVolumetricReader.hpp"
#include "utils/TextParse.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string toUpperCopy(std::string text) {
  std::ranges::transform(text, text.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return text;
}

[[nodiscard]] bool isDensityFile(const std::filesystem::path &path) {
  const std::string upper = toUpperCopy(path.filename().string());
  return upper.contains("CHGCAR") || upper.contains("AECCAR") || upper.contains("PARCHG");
}

[[nodiscard]] std::string_view gridUnitsForFile(const std::filesystem::path &path) {
  const std::string upper = toUpperCopy(path.filename().string());
  if (upper.contains("LOCPOT")) {
    return "eV";
  }
  if (upper.contains("ELFCAR")) {
    return "dimensionless";
  }
  return "e/A^3";
}

[[nodiscard]] bool isAllIntegers(const std::vector<std::string> &tokens) {
  if (tokens.empty()) {
    return false;
  }
  for (const auto &tok : tokens) {
    if (tok.empty()) {
      return false;
    }
    for (const char chr : tok) {
      if (std::isdigit(static_cast<unsigned char>(chr)) == 0) {
        return false;
      }
    }
  }
  return true;
}

using correlation::utils::splitWhitespace;

[[nodiscard]] std::expected<core::Cell, std::string> parsePoscarHeader(std::ifstream &ifs) {
  std::string comment;
  if (!std::getline(ifs, comment)) {
    return std::unexpected("VaspVolumetricReader: empty file.");
  }

  std::string scale_line;
  if (!std::getline(ifs, scale_line)) {
    return std::unexpected("VaspVolumetricReader: missing scale factor.");
  }
  double scale = 1.0;
  std::istringstream(scale_line) >> scale;

  std::array<math::Vector3<real_t>, 3> lat_vecs{};
  for (size_t row = 0U; row < 3U; ++row) {
    std::string vec_line;
    if (!std::getline(ifs, vec_line)) {
      return std::unexpected("VaspVolumetricReader: truncated lattice vectors.");
    }
    double vx_val = 0.0;
    double vy_val = 0.0;
    double vz_val = 0.0;
    std::istringstream(vec_line) >> vx_val >> vy_val >> vz_val;
    lat_vecs.at(row) = math::Vector3<real_t>{
        static_cast<real_t>(vx_val * scale),
        static_cast<real_t>(vy_val * scale),
        static_cast<real_t>(vz_val * scale),
    };
  }

  core::Cell cell(lat_vecs[0], lat_vecs[1], lat_vecs[2]);

  std::string species_or_counts_line;
  if (!std::getline(ifs, species_or_counts_line)) {
    return std::unexpected("VaspVolumetricReader: missing species/counts line.");
  }
  auto tokens = splitWhitespace(species_or_counts_line);
  std::vector<std::string> species;
  std::vector<size_t> counts;

  if (isAllIntegers(tokens)) {
    for (size_t idx = 0U; idx < tokens.size(); ++idx) {
      size_t parsed_count = 0U;
      const auto [ptr, ec] =
          std::from_chars(tokens[idx].data(), tokens[idx].data() + tokens[idx].size(), parsed_count);
      if (ec != std::errc{} || ptr != tokens[idx].data() + tokens[idx].size()) {
        return std::unexpected("VaspVolumetricReader: invalid atom count.");
      }
      species.push_back("X" + std::to_string(idx + 1U));
      counts.push_back(parsed_count);
    }
  } else {
    species = tokens;
    std::string counts_line;
    if (!std::getline(ifs, counts_line)) {
      return std::unexpected("VaspVolumetricReader: missing atom counts line.");
    }
    for (const auto &tok : splitWhitespace(counts_line)) {
      size_t parsed_count = 0U;
      const auto [ptr, ec] = std::from_chars(tok.data(), tok.data() + tok.size(), parsed_count);
      if (ec != std::errc{} || ptr != tok.data() + tok.size()) {
        return std::unexpected("VaspVolumetricReader: invalid atom count.");
      }
      counts.push_back(parsed_count);
    }
  }

  std::string mode_line;
  if (!std::getline(ifs, mode_line)) {
    return std::unexpected("VaspVolumetricReader: missing coordinate mode line.");
  }
  const std::string mode_upper = toUpperCopy(mode_line);
  const bool is_direct = mode_upper.contains('D');

  for (size_t sp_idx = 0U; sp_idx < species.size() && sp_idx < counts.size(); ++sp_idx) {
    for (size_t atom_i = 0U; atom_i < counts[sp_idx]; ++atom_i) {
      std::string pos_line;
      if (!std::getline(ifs, pos_line)) {
        return std::unexpected("VaspVolumetricReader: truncated atomic coordinates.");
      }
      double c0_val = 0.0;
      double c1_val = 0.0;
      double c2_val = 0.0;
      std::istringstream(pos_line) >> c0_val >> c1_val >> c2_val;
      const math::Vector3<real_t> raw{static_cast<real_t>(c0_val), static_cast<real_t>(c1_val),
                                      static_cast<real_t>(c2_val)};
      const math::Vector3<real_t> cart =
          is_direct ? (cell.latticeVectors() * raw) : (raw * static_cast<real_t>(scale));
      cell.addAtom(species[sp_idx], cart);
    }
  }

  return cell;
}

} // namespace

bool VaspVolumetricReader::canParse(const std::filesystem::path &path) const {
  const std::string upper = toUpperCopy(path.filename().string());
  return upper == "CHGCAR" || upper == "LOCPOT" || upper == "ELFCAR" || upper == "AECCAR0" ||
         upper == "AECCAR2" || upper == "PARCHG" || upper.ends_with(".CHGCAR") ||
         upper.ends_with(".LOCPOT") || upper.ends_with(".ELFCAR");
}

std::expected<void, std::string> VaspVolumetricReader::parseInto(const std::filesystem::path &path,
                                                                 CalculationResult &target) const {
  std::ifstream ifs(path);
  if (!ifs.is_open()) {
    return std::unexpected("VaspVolumetricReader: cannot open file: " + path.string());
  }

  auto cell_res = parsePoscarHeader(ifs);
  if (!cell_res.has_value()) {
    return std::unexpected(cell_res.error());
  }
  const core::Cell &cell = cell_res.value();

  // Skip blank separator lines before NGXF NGYF NGZF.
  size_t grid_nx = 0U;
  size_t grid_ny = 0U;
  size_t grid_nz = 0U;
  std::string line;
  while (std::getline(ifs, line)) {
    const auto toks = splitWhitespace(line);
    if (toks.size() >= 3U && isAllIntegers({toks[0], toks[1], toks[2]})) {
      const auto parse_dim = [](const std::string &tok, size_t &out_dim) -> bool {
        const auto [ptr, ec] = std::from_chars(tok.data(), tok.data() + tok.size(), out_dim);
        return ec == std::errc{} && ptr == tok.data() + tok.size();
      };
      if (!parse_dim(toks[0], grid_nx) || !parse_dim(toks[1], grid_ny) ||
          !parse_dim(toks[2], grid_nz)) {
        return std::unexpected("VaspVolumetricReader: grid dimensions overflow size_t.");
      }
      break;
    }
  }
  constexpr size_t MAX_VOXELS = 256ULL * 1024ULL * 1024ULL;
  if (grid_nx == 0U || grid_ny == 0U || grid_nz == 0U) {
    return std::unexpected("VaspVolumetricReader: failed to read 3D grid dimensions.");
  }
  if (grid_nx > MAX_VOXELS || grid_ny > MAX_VOXELS / grid_nx ||
      grid_nz > MAX_VOXELS / (grid_nx * grid_ny)) {
    return std::unexpected("VaspVolumetricReader: 3D grid dimensions exceed safety limit.");
  }

  const size_t total = grid_nx * grid_ny * grid_nz;
  std::vector<double> values(total, 0.0);
  const double scale_factor =
      (isDensityFile(path) && cell.volume() > 0.0) ? (1.0 / cell.volume()) : 1.0;

  // VASP writes in Fortran column-major order: ix fastest, then iy, then iz.
  for (size_t iz = 0U; iz < grid_nz; ++iz) {
    for (size_t iy = 0U; iy < grid_ny; ++iy) {
      for (size_t ix = 0U; ix < grid_nx; ++ix) {
        double raw_val = 0.0;
        if (!(ifs >> raw_val)) {
          return std::unexpected("VaspVolumetricReader: unexpected EOF while reading grid data.");
        }
        values[(ix * grid_ny + iy) * grid_nz + iz] = raw_val * scale_factor;
      }
    }
  }

  target.origin = CodeOrigin::VASP;
  target.grids.emplace_back(cell, std::array<size_t, 3>{grid_nx, grid_ny, grid_nz},
                            std::move(values), path.filename().string(),
                            std::string(gridUnitsForFile(path)));
  return {};
}

} // namespace correlation::results::parsers
