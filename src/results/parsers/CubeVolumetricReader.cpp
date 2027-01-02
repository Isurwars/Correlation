/**
 * @file CubeVolumetricReader.cpp
 * @brief Implementation of Gaussian `.cube` volumetric reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CubeVolumetricReader.hpp"

#include "physics/AtomicNumbers.hpp"
#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <limits>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double K_BOHR_TO_ANGSTROM = 0.529177210903;

struct CubeAxis {
  size_t count{0U};
  math::Vector3<real_t> step_a;
};

[[nodiscard]] std::expected<CubeAxis, std::string> parseAxisLine(std::string_view line) {
  std::vector<std::string_view> toks;
  detail::splitTokens(line, toks);
  if (toks.size() < 4U) {
    return std::unexpected("CubeVolumetricReader: malformed axis line.");
  }
  const auto n_signed = detail::parseInt(toks[0]);
  const auto vec_x = detail::parseDouble(toks[1]);
  const auto vec_y = detail::parseDouble(toks[2]);
  const auto vec_z = detail::parseDouble(toks[3]);
  constexpr int MAX_CUBE_DIM = 16384;
  if (!n_signed || *n_signed == 0 || *n_signed == std::numeric_limits<int>::min() ||
      std::abs(*n_signed) > MAX_CUBE_DIM || !vec_x || !vec_y || !vec_z) {
    return std::unexpected("CubeVolumetricReader: invalid axis parameters.");
  }
  const double scale = (*n_signed > 0) ? K_BOHR_TO_ANGSTROM : 1.0;
  return CubeAxis{.count = static_cast<size_t>(std::abs(*n_signed)),
                  .step_a = {static_cast<real_t>(*vec_x * scale),
                             static_cast<real_t>(*vec_y * scale),
                             static_cast<real_t>(*vec_z * scale)}};
}

[[nodiscard]] std::expected<void, std::string>
parseCubeAtoms(detail::LineScanner &scanner, int natoms, const math::Vector3<double> &origin_a,
               double coord_scale, core::Cell &cell) {
  std::string_view line;
  std::vector<std::string_view> toks;
  for (int idx = 0; idx < natoms; ++idx) {
    if (!scanner.nextLine(line)) {
      return std::unexpected("CubeVolumetricReader: unexpected EOF reading atoms.");
    }
    detail::splitTokens(line, toks);
    if (toks.size() < 5U) {
      return std::unexpected("CubeVolumetricReader: malformed atom line.");
    }
    const auto z_num = detail::parseInt(toks[0]);
    const auto pos_x = detail::parseDouble(toks[2]);
    const auto pos_y = detail::parseDouble(toks[3]);
    const auto pos_z = detail::parseDouble(toks[4]);
    if (!z_num || !pos_x || !pos_y || !pos_z) {
      return std::unexpected("CubeVolumetricReader: invalid atom coordinates.");
    }
    const std::string sym(physics::symbolFromAtomicNumber(*z_num));
    const math::Vector3<real_t> pos{static_cast<real_t>(*pos_x * coord_scale - origin_a.x()),
                                    static_cast<real_t>(*pos_y * coord_scale - origin_a.y()),
                                    static_cast<real_t>(*pos_z * coord_scale - origin_a.z())};
    cell.addAtom(sym, pos);
  }
  return {};
}

[[nodiscard]] std::expected<std::vector<double>, std::string>
parseCubeValues(detail::LineScanner &scanner, size_t total) {
  std::vector<double> values;
  values.reserve(total);
  std::string_view line;
  std::vector<std::string_view> toks;
  while (values.size() < total && scanner.nextLine(line)) {
    detail::splitTokens(line, toks);
    for (const auto tok : toks) {
      if (values.size() >= total) {
        break;
      }
      const auto val = detail::parseDouble(tok);
      if (!val.has_value()) {
        return std::unexpected("CubeVolumetricReader: non-numeric grid value.");
      }
      values.push_back(*val);
    }
  }
  if (values.size() != total) {
    return std::unexpected("CubeVolumetricReader: unexpected EOF in volumetric grid data.");
  }
  return values;
}

} // namespace

bool CubeVolumetricReader::canParse(const std::filesystem::path &path) const {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return ext == ".cube" || ext == ".cub";
}

std::expected<void, std::string> CubeVolumetricReader::parseInto(const std::filesystem::path &path,
                                                                 CalculationResult &target) const {
  try {
    detail::LineScanner scanner(path);
    std::string_view line;
    if (!scanner.nextLine(line) || !scanner.nextLine(line)) {
      return std::unexpected("CubeVolumetricReader: missing cube comment lines.");
    }
    if (!scanner.nextLine(line)) {
      return std::unexpected("CubeVolumetricReader: missing NATOMS/origin line.");
    }
    std::vector<std::string_view> toks;
    detail::splitTokens(line, toks);
    if (toks.size() < 4U) {
      return std::unexpected("CubeVolumetricReader: malformed NATOMS/origin line.");
    }
    const auto natoms_signed = detail::parseInt(toks[0]);
    const auto orig_x = detail::parseDouble(toks[1]);
    const auto orig_y = detail::parseDouble(toks[2]);
    const auto orig_z = detail::parseDouble(toks[3]);
    constexpr int MAX_CUBE_ATOMS = 10'000'000;
    if (!natoms_signed || *natoms_signed == std::numeric_limits<int>::min() ||
        std::abs(*natoms_signed) > MAX_CUBE_ATOMS || !orig_x || !orig_y || !orig_z) {
      return std::unexpected("CubeVolumetricReader: invalid NATOMS/origin values.");
    }
    const bool has_mo_header = (*natoms_signed < 0);
    const int natoms = std::abs(*natoms_signed);

    std::array<CubeAxis, 3> axes{};
    for (size_t idx = 0U; idx < 3U; ++idx) {
      if (!scanner.nextLine(line)) {
        return std::unexpected("CubeVolumetricReader: missing voxel axis line.");
      }
      auto axis_res = parseAxisLine(line);
      if (!axis_res) {
        return std::unexpected(axis_res.error());
      }
      axes.at(idx) = *axis_res;
    }

    const math::Vector3<real_t> vec_a = axes[0].step_a * static_cast<real_t>(axes[0].count);
    const math::Vector3<real_t> vec_b = axes[1].step_a * static_cast<real_t>(axes[1].count);
    const math::Vector3<real_t> vec_c = axes[2].step_a * static_cast<real_t>(axes[2].count);
    core::Cell cell(vec_a, vec_b, vec_c);

    const math::Vector3<double> origin_a{*orig_x * K_BOHR_TO_ANGSTROM, *orig_y * K_BOHR_TO_ANGSTROM,
                                         *orig_z * K_BOHR_TO_ANGSTROM};
    auto atoms_res = parseCubeAtoms(scanner, natoms, origin_a, K_BOHR_TO_ANGSTROM, cell);
    if (!atoms_res) {
      return atoms_res;
    }

    if (has_mo_header && !scanner.nextLine(line)) {
      return std::unexpected("CubeVolumetricReader: missing MO header line.");
    }

    constexpr size_t MAX_VOXELS = 256ULL * 1024ULL * 1024ULL;
    if (axes[0].count > MAX_VOXELS || axes[1].count > MAX_VOXELS / axes[0].count ||
        axes[2].count > MAX_VOXELS / (axes[0].count * axes[1].count)) {
      return std::unexpected("CubeVolumetricReader: 3D grid dimensions exceed safety limit.");
    }
    const size_t total = axes[0].count * axes[1].count * axes[2].count;
    auto vals_res = parseCubeValues(scanner, total);
    if (!vals_res) {
      return std::unexpected(vals_res.error());
    }

    target.grids.emplace_back(cell,
                              std::array<size_t, 3>{axes[0].count, axes[1].count, axes[2].count},
                              std::move(*vals_res), path.filename().string(), "e/bohr^3");
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("CubeVolumetricReader: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
