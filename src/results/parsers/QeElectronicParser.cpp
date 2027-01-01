/**
 * @file QeElectronicParser.cpp
 * @brief Implementation of Quantum ESPRESSO bands.x and dos.x result parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/QeElectronicParser.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <optional>
#include <string>
#include <string_view>
#include <utility>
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

[[nodiscard]] std::optional<int> parseIntegerAfterKey(std::string_view line, std::string_view key) {
  const std::size_t pos = line.find(key);
  if (pos == std::string_view::npos) {
    return std::nullopt;
  }
  std::size_t cursor = pos + key.size();
  while (cursor < line.size() &&
         (line[cursor] == ' ' || line[cursor] == '\t' || line[cursor] == '=')) {
    ++cursor;
  }
  std::size_t end = cursor;
  while (end < line.size() && std::isdigit(static_cast<unsigned char>(line[end])) != 0) {
    ++end;
  }
  if (end == cursor) {
    return std::nullopt;
  }
  return utils::parseInt<int>(line.substr(cursor, end - cursor));
}

[[nodiscard]] std::expected<std::pair<int, int>, std::string>
parseBandsHeader(std::string_view header) {
  const auto nbnd = parseIntegerAfterKey(header, "nbnd");
  const auto nks = parseIntegerAfterKey(header, "nks");
  if (!nbnd || !nks || *nbnd <= 0 || *nks <= 0) {
    return std::unexpected("QeBandsParser: malformed &plot header (missing nbnd/nks).");
  }
  return std::pair<int, int>{*nbnd, *nks};
}

[[nodiscard]] std::expected<void, std::string>
readSingleKpointBlock(std::istream &input, int nbnd, ElectronicBands &bands) {
  std::string line;
  std::vector<std::string_view> ktokens;
  while (std::getline(input, line)) {
    ktokens = splitWhitespace(line);
    if (!ktokens.empty()) {
      break;
    }
  }
  if (ktokens.size() < 3U) {
    return std::unexpected("QeBandsParser: truncated k-point coordinates.");
  }
  const auto kpt_x = utils::parseDouble(ktokens[0]);
  const auto kpt_y = utils::parseDouble(ktokens[1]);
  const auto kpt_z = utils::parseDouble(ktokens[2]);
  if (!kpt_x || !kpt_y || !kpt_z) {
    return std::unexpected("QeBandsParser: invalid k-point coordinate.");
  }
  bands.kpoints.push_back({*kpt_x, *kpt_y, *kpt_z});

  int read_bands = 0;
  while (read_bands < nbnd && std::getline(input, line)) {
    for (const auto tok : splitWhitespace(line)) {
      const auto eig = utils::parseDouble(tok);
      if (!eig) {
        return std::unexpected("QeBandsParser: invalid eigenvalue token.");
      }
      bands.eigenvalues_ev.push_back(*eig);
      if (++read_bands == nbnd) {
        break;
      }
    }
  }
  if (read_bands < nbnd) {
    return std::unexpected("QeBandsParser: truncated eigenvalue block.");
  }
  return {};
}

[[nodiscard]] std::expected<ElectronicBands, std::string> parseBandsStream(std::istream &input) {
  std::string line;
  if (!std::getline(input, line)) {
    return std::unexpected("QeBandsParser: empty file.");
  }
  const auto header = parseBandsHeader(line);
  if (!header) {
    return std::unexpected(header.error());
  }
  const auto [nbnd, nks] = *header;

  ElectronicBands bands;
  bands.num_spins = 1;
  bands.num_kpoints = nks;
  bands.num_bands = nbnd;
  bands.kpoints.reserve(static_cast<std::size_t>(nks));
  bands.kpoint_weights.assign(static_cast<std::size_t>(nks), 1.0 / static_cast<double>(nks));
  bands.eigenvalues_ev.reserve(static_cast<std::size_t>(nks) * static_cast<std::size_t>(nbnd));

  for (int kpt = 0; kpt < nks; ++kpt) {
    if (const auto status = readSingleKpointBlock(input, nbnd, bands); !status) {
      return std::unexpected(status.error());
    }
  }
  return bands;
}

[[nodiscard]] std::optional<double> extractFermiFromHeader(std::string_view header) {
  const std::size_t tag = header.find("EFermi");
  if (tag == std::string_view::npos) {
    return std::nullopt;
  }
  const auto tokens = splitWhitespace(header.substr(tag + 6U));
  for (const auto tok : tokens) {
    if (const auto val = utils::parseDouble(tok); val) {
      return val;
    }
  }
  return std::nullopt;
}

[[nodiscard]] std::expected<DosData, std::string> parseDosStream(std::istream &input) {
  DosData dos;
  std::vector<double> spin0;
  std::vector<double> spin1;
  std::vector<double> int_dos;
  bool polarized = false;

  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.empty()) {
      continue;
    }
    if (tokens[0].starts_with('#')) {
      if (const auto fermi = extractFermiFromHeader(line)) {
        dos.fermi_energy_ev = *fermi;
      }
      continue;
    }
    if (tokens.size() < 3U) {
      continue;
    }
    const auto energy = utils::parseDouble(tokens[0]);
    const auto col1 = utils::parseDouble(tokens[1]);
    const auto col2 = utils::parseDouble(tokens[2]);
    if (!energy || !col1 || !col2) {
      continue;
    }
    dos.energies_ev.push_back(*energy);
    if (tokens.size() >= 4U) {
      if (const auto col3 = utils::parseDouble(tokens[3])) {
        polarized = true;
        spin0.push_back(*col1);
        spin1.push_back(*col2);
        int_dos.push_back(*col3);
        continue;
      }
    }
    spin0.push_back(*col1);
    int_dos.push_back(*col2);
  }

  if (dos.energies_ev.empty()) {
    return std::unexpected("QeDosParser: no valid DOS data rows found.");
  }
  dos.num_spins = polarized ? 2 : 1;
  dos.total_dos.push_back(std::move(spin0));
  if (polarized) {
    dos.total_dos.push_back(std::move(spin1));
  }
  dos.integrated_dos.push_back(std::move(int_dos));
  return dos;
}

} // namespace

bool QeBandsParser::canParse(const std::filesystem::path &path) const {
  const std::string fname = toLowerCopy(path.filename().string());
  return fname.ends_with(".bands.dat") || fname == "bands.dat";
}

std::expected<void, std::string> QeBandsParser::parseInto(const std::filesystem::path &path,
                                                          CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("QeBandsParser: failed to open " + path.string());
  }
  auto parsed = parseBandsStream(input);
  if (!parsed) {
    return std::unexpected(parsed.error());
  }
  if (result.fermi_energy_ev.has_value()) {
    parsed->fermi_energy_ev = *result.fermi_energy_ev;
  }
  result.origin = CodeOrigin::QuantumEspresso;
  result.bands = std::move(*parsed);
  return {};
}

bool QeDosParser::canParse(const std::filesystem::path &path) const {
  const std::string fname = toLowerCopy(path.filename().string());
  return fname.ends_with(".dos.dat") || fname == "dos.dat" || fname.ends_with(".pdos_tot");
}

std::expected<void, std::string> QeDosParser::parseInto(const std::filesystem::path &path,
                                                        CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("QeDosParser: failed to open " + path.string());
  }
  auto parsed = parseDosStream(input);
  if (!parsed) {
    return std::unexpected(parsed.error());
  }
  result.origin = CodeOrigin::QuantumEspresso;
  if (!result.fermi_energy_ev.has_value() && parsed->fermi_energy_ev != 0.0) {
    result.fermi_energy_ev = parsed->fermi_energy_ev;
  }
  result.dos = std::move(*parsed);
  return {};
}

} // namespace correlation::results::parsers
