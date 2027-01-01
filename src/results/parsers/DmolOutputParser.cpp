/**
 * @file DmolOutputParser.cpp
 * @brief Implementation of DMol3 .outmol result parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/DmolOutputParser.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <format>
#include <fstream>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double HARTREE_TO_EV = 27.211386245988;
constexpr double HA_BOHR_TO_EV_ANGSTROM = 51.42208619083232;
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

[[nodiscard]] std::optional<IonicStep> parseDmolOptLine(std::string_view line) {
  const auto fields = splitWhitespace(line);
  if (fields.size() < 4U || !fields.front().starts_with("opt")) {
    return std::nullopt;
  }
  const auto step_number = utils::parseInt<int>(fields[1]);
  const auto energy_hartree = utils::parseDouble(fields[2]);
  const auto grad_token = (fields.size() >= 5U) ? fields[4] : fields[3];
  const auto gradient_ha_bohr = utils::parseDouble(grad_token);
  if (!step_number || !energy_hartree || !gradient_ha_bohr) {
    return std::nullopt;
  }
  IonicStep step{};
  step.step = *step_number;
  step.total_energy_ev = *energy_hartree * HARTREE_TO_EV;
  step.max_force_ev_a = std::abs(*gradient_ha_bohr) * HA_BOHR_TO_EV_ANGSTROM;
  return step;
}

[[nodiscard]] std::optional<PhononMode> parseDmolFreqLine(std::string_view line) {
  const auto field_list = splitWhitespace(line);
  if (field_list.size() < 3U) {
    return std::nullopt;
  }
  const auto mode_index = utils::parseInt<int>(field_list[0U]);
  const auto freq_value = utils::parseDouble(field_list[1U]);
  if (!mode_index || !freq_value) {
    return std::nullopt;
  }
  PhononMode mode{};
  mode.frequency_cm1 = *freq_value;
  mode.frequency_thz = *freq_value / CM1_PER_THZ;
  if (const auto ir_value = utils::parseDouble(field_list[2U])) {
    mode.ir_intensity = ir_value;
  }
  return mode;
}

void parseChargeBlock(std::istream &input, std::vector<double> &target) {
  std::vector<double> parsed;
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.empty()) {
      if (!parsed.empty()) {
        break;
      }
      continue;
    }
    if (tokens.size() >= 3U) {
      if (const auto charge = utils::parseDouble(tokens[2])) {
        parsed.push_back(*charge);
        continue;
      }
    }
    if (!parsed.empty()) {
      break;
    }
  }
  if (!parsed.empty()) {
    target = std::move(parsed);
  }
}

void parseVibrationalBlock(std::istream &input, CalculationResult &result) {
  std::vector<PhononMode> modes;
  std::string line;
  while (std::getline(input, line)) {
    const auto tokens = splitWhitespace(line);
    if (tokens.empty()) {
      if (!modes.empty()) {
        break;
      }
      continue;
    }
    if (auto mode = parseDmolFreqLine(line)) {
      modes.push_back(std::move(*mode));
    } else if (!modes.empty()) {
      break;
    }
  }
  if (!modes.empty()) {
    PhononData phonons{};
    phonons.num_atoms = std::max(1, static_cast<int>(modes.size()) / 3);
    phonons.qpoints.push_back({0.0, 0.0, 0.0});
    phonons.qpoint_weights.push_back(1.0);
    phonons.modes_by_qpoint.push_back(std::move(modes));
    result.phonons = std::move(phonons);
  }
}

void processOutmolLine(std::string_view view, std::istream &input, CalculationResult &result) {
  if (view.contains("DMol3 job finished successfully")) {
    result.converged = true;
  }
  if (const auto opt_step = parseDmolOptLine(view)) {
    result.total_energy_ev = opt_step->total_energy_ev;
    result.ionic_history.push_back(*opt_step);
    return;
  }
  if (view.contains("Ef ") && view.contains("Ha")) {
    const auto tokens = splitWhitespace(view);
    for (const auto tok : tokens) {
      if (const auto val = utils::parseDouble(tok)) {
        result.total_energy_ev = *val * HARTREE_TO_EV;
        break;
      }
    }
  } else if (view.contains("Fermi Energy:")) {
    const std::size_t pos = view.find(':');
    for (const auto tok : splitWhitespace(view.substr(pos + 1U))) {
      if (const auto val = utils::parseDouble(tok)) {
        result.fermi_energy_ev = *val * HARTREE_TO_EV;
        break;
      }
    }
  } else if (view.contains("Total energy + COSMO")) {
    for (const auto tok : splitWhitespace(view)) {
      if (const auto val = utils::parseDouble(tok)) {
        result.metadata["cosmo_energy_ev"] = std::format("{:.6f}", *val * HARTREE_TO_EV);
        break;
      }
    }
  } else if (view.contains("Mulliken atomic charges")) {
    parseChargeBlock(input, result.mulliken_charges);
  } else if (view.contains("Hirshfeld atomic charges")) {
    parseChargeBlock(input, result.hirshfeld_charges);
  } else if (view.contains("vibrational frequencies, intensities")) {
    parseVibrationalBlock(input, result);
  }
}

} // namespace

bool DmolOutputParser::canParse(const std::filesystem::path &path) const {
  return toLowerCopy(path.extension().string()) == ".outmol";
}

std::expected<void, std::string> DmolOutputParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("DmolOutputParser: failed to open " + path.string());
  }
  result.origin = CodeOrigin::DMol3;
  std::string line;
  while (std::getline(input, line)) {
    processOutmolLine(line, input, result);
  }
  return {};
}

} // namespace correlation::results::parsers
