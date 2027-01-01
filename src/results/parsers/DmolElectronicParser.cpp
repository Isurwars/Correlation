/**
 * @file DmolElectronicParser.cpp
 * @brief Implementation of DMol3 .dos and .band electronic parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/DmolElectronicParser.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <cctype>
#include <fstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double HARTREE_TO_EV = 27.211386245988;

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

} // namespace

bool DmolDosParser::canParse(const std::filesystem::path &path) const {
  return toLowerCopy(path.extension().string()) == ".dos";
}

std::expected<void, std::string> DmolDosParser::parseInto(const std::filesystem::path &path,
                                                          CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("DmolDosParser: failed to open " + path.string());
  }

  DosData dos{};
  std::vector<double> spin0;
  std::vector<double> spin1;
  bool polarized = false;
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.size() < 2U || tokens[0].starts_with('#') || tokens[0].starts_with('!')) {
      continue;
    }
    const auto energy = utils::parseDouble(tokens[0]);
    const auto val0 = utils::parseDouble(tokens[1]);
    if (!energy || !val0) {
      continue;
    }
    dos.energies_ev.push_back(*energy);
    spin0.push_back(*val0);
    if (tokens.size() >= 3U) {
      if (const auto val1 = utils::parseDouble(tokens[2])) {
        polarized = true;
        spin1.push_back(*val1);
      }
    }
  }
  if (dos.energies_ev.empty()) {
    return std::unexpected("DmolDosParser: no valid DOS rows found in " + path.string());
  }
  dos.num_spins = (polarized && spin1.size() == spin0.size()) ? 2 : 1;
  dos.total_dos.push_back(std::move(spin0));
  if (dos.num_spins == 2) {
    dos.total_dos.push_back(std::move(spin1));
  }
  if (result.fermi_energy_ev.has_value()) {
    dos.fermi_energy_ev = *result.fermi_energy_ev;
  }
  result.origin = CodeOrigin::DMol3;
  result.dos = std::move(dos);
  return {};
}

bool DmolBandParser::canParse(const std::filesystem::path &path) const {
  return toLowerCopy(path.extension().string()) == ".band";
}

std::expected<void, std::string> DmolBandParser::parseInto(const std::filesystem::path &path,
                                                           CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("DmolBandParser: failed to open " + path.string());
  }

  ElectronicBands bands{};
  bands.num_spins = 1;
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.size() < 2U || tokens[0].starts_with('#')) {
      continue;
    }
    const auto k_coord = utils::parseDouble(tokens[0]);
    if (!k_coord) {
      continue;
    }
    std::vector<double> row_eigs;
    for (std::size_t idx = 1U; idx < tokens.size(); ++idx) {
      if (const auto eig = utils::parseDouble(tokens[idx])) {
        row_eigs.push_back(*eig * HARTREE_TO_EV);
      }
    }
    if (row_eigs.empty()) {
      continue;
    }
    if (bands.num_bands == 0) {
      bands.num_bands = static_cast<int>(row_eigs.size());
    }
    if (std::cmp_not_equal(row_eigs.size(), bands.num_bands)) {
      continue;
    }
    bands.kpoints.push_back({*k_coord, 0.0, 0.0});
    bands.eigenvalues_ev.insert(bands.eigenvalues_ev.end(), row_eigs.begin(), row_eigs.end());
  }
  if (bands.kpoints.empty()) {
    return std::unexpected("DmolBandParser: no valid band rows found in " + path.string());
  }
  bands.num_kpoints = static_cast<int>(bands.kpoints.size());
  bands.kpoint_weights.assign(bands.kpoints.size(), 1.0 / static_cast<double>(bands.num_kpoints));
  if (result.fermi_energy_ev.has_value()) {
    bands.fermi_energy_ev = *result.fermi_energy_ev;
  }
  result.origin = CodeOrigin::DMol3;
  result.bands = std::move(bands);
  return {};
}

} // namespace correlation::results::parsers
