/**
 * @file QePhononParser.cpp
 * @brief Implementation of Quantum ESPRESSO matdyn.x (.freq, .phdos) phonon parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/QePhononParser.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <optional>
#include <ranges>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double CM1_PER_THZ = 33.3564095198152;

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

[[nodiscard]] std::vector<PhononMode>
cm1ToThzAndBuildModes(const std::vector<double> &freqs_cm1) {
  return freqs_cm1 | std::views::transform([](double freq) {
           PhononMode mode{};
           mode.frequency_cm1 = freq;
           mode.frequency_thz = freq / CM1_PER_THZ;
           return mode;
         }) |
         std::ranges::to<std::vector>();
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

[[nodiscard]] std::expected<void, std::string>
readQpointBlock(std::istream &input, int num_modes, PhononData &phonons) {
  std::string line;
  std::vector<std::string_view> qtokens;
  while (std::getline(input, line)) {
    qtokens = splitWhitespace(line);
    if (!qtokens.empty()) {
      break;
    }
  }
  if (qtokens.size() < 3U) {
    return std::unexpected("QePhononParser: truncated q-point coordinates.");
  }
  const auto qpt_x = utils::parseDouble(qtokens[0]);
  const auto qpt_y = utils::parseDouble(qtokens[1]);
  const auto qpt_z = utils::parseDouble(qtokens[2]);
  if (!qpt_x || !qpt_y || !qpt_z) {
    return std::unexpected("QePhononParser: invalid q-point coordinates.");
  }
  phonons.qpoints.push_back({*qpt_x, *qpt_y, *qpt_z});

  const auto target = static_cast<std::size_t>(num_modes);
  std::vector<double> freqs_cm1;
  freqs_cm1.reserve(target);
  while (freqs_cm1.size() < target && std::getline(input, line)) {
    for (const auto tok : splitWhitespace(line)) {
      const auto freq = utils::parseDouble(tok);
      if (!freq) {
        return std::unexpected("QePhononParser: invalid phonon frequency token.");
      }
      freqs_cm1.push_back(*freq);
      if (freqs_cm1.size() == target) {
        break;
      }
    }
  }
  if (freqs_cm1.size() < target) {
    return std::unexpected("QePhononParser: truncated phonon frequency block.");
  }
  phonons.modes_by_qpoint.push_back(cm1ToThzAndBuildModes(freqs_cm1));
  return {};
}

[[nodiscard]] std::expected<void, std::string> parseFreqFile(std::istream &input,
                                                             PhononData &phonons) {
  std::string header;
  if (!std::getline(input, header)) {
    return std::unexpected("QePhononParser: empty .freq file.");
  }
  const auto nbnd = parseIntegerAfterKey(header, "nbnd");
  const auto nks = parseIntegerAfterKey(header, "nks");
  if (!nbnd || !nks || *nbnd <= 0 || *nks <= 0) {
    return std::unexpected("QePhononParser: malformed &plot header in .freq file.");
  }
  phonons.num_atoms = std::max(1, *nbnd / 3);
  phonons.qpoints.clear();
  phonons.modes_by_qpoint.clear();
  phonons.qpoint_weights.assign(static_cast<std::size_t>(*nks), 1.0 / static_cast<double>(*nks));
  for (int qpt = 0; qpt < *nks; ++qpt) {
    if (const auto status = readQpointBlock(input, *nbnd, phonons); !status) {
      return status;
    }
  }
  return {};
}

[[nodiscard]] std::expected<void, std::string> parsePhdosFile(std::istream &input,
                                                              PhononData &phonons) {
  phonons.dos_frequencies_cm1.clear();
  phonons.dos_values.clear();
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.size() < 2U || tokens[0].starts_with('#')) {
      continue;
    }
    const auto freq = utils::parseDouble(tokens[0]);
    const auto val = utils::parseDouble(tokens[1]);
    if (freq && val) {
      phonons.dos_frequencies_cm1.push_back(*freq);
      phonons.dos_values.push_back(*val);
    }
  }
  if (phonons.dos_frequencies_cm1.empty()) {
    return std::unexpected("QePhononParser: no valid rows found in .phdos file.");
  }
  return {};
}

} // namespace

bool QePhononParser::canParse(const std::filesystem::path &path) const {
  const std::string ext = toLowerCopy(path.extension().string());
  return ext == ".freq" || ext == ".phdos";
}

std::expected<void, std::string> QePhononParser::parseInto(const std::filesystem::path &path,
                                                           CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("QePhononParser: failed to open " + path.string());
  }
  if (!result.phonons.has_value()) {
    result.phonons = PhononData{};
  }
  result.origin = CodeOrigin::QuantumEspresso;
  const std::string ext = toLowerCopy(path.extension().string());
  if (ext == ".phdos") {
    return parsePhdosFile(input, *result.phonons);
  }
  return parseFreqFile(input, *result.phonons);
}

} // namespace correlation::results::parsers
