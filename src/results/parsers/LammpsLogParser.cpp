/**
 * @file LammpsLogParser.cpp
 * @brief Implementation of LAMMPS `log.lammps` multi-run thermo parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/LammpsLogParser.hpp"

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string toLowerCopy(std::string_view input) {
  std::string out(input);
  std::ranges::transform(out, out.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return out;
}

[[nodiscard]] std::string trimCopy(std::string_view input) {
  while (!input.empty() && std::isspace(static_cast<unsigned char>(input.front())) != 0) {
    input.remove_prefix(1);
  }
  while (!input.empty() && std::isspace(static_cast<unsigned char>(input.back())) != 0) {
    input.remove_suffix(1);
  }
  return std::string(input);
}

[[nodiscard]] std::vector<std::string> splitWhitespace(std::string_view input) {
  std::vector<std::string> tokens;
  std::istringstream iss{std::string(input)};
  std::string tok;
  while (iss >> tok) {
    tokens.push_back(std::move(tok));
  }
  return tokens;
}

[[nodiscard]] std::optional<double> parseDouble(std::string_view tok) {
  double val = 0.0;
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end && std::isfinite(val)) {
    return val;
  }
  return std::nullopt;
}

[[nodiscard]] bool isThermoHeaderLine(const std::vector<std::string> &tokens) {
  if (tokens.size() < 2 || tokens[0] != "Step") {
    return false;
  }
  // Ensure header tokens are column identifiers, not numbers or prose.
  return std::ranges::all_of(tokens, [](const std::string &tok) {
    return !tok.empty() && std::isalpha(static_cast<unsigned char>(tok[0])) != 0;
  });
}

enum class LogMode : uint8_t {
  Scanning,
  TabularThermo,
  MultiThermo,
};

struct LogParseState {
  LogMode mode{LogMode::Scanning};
  ThermoSeries current_run;
  bool saw_loop_time{false};
};

void flushCurrentRun(LogParseState &state, CalculationResult &result) {
  if (state.current_run.rowCount() > 0) {
    result.thermo_runs.push_back(std::move(state.current_run));
  }
  state.current_run = ThermoSeries{};
  state.mode = LogMode::Scanning;
}

void parseMetadataLine(std::string_view clean, CalculationResult &result) {
  if (clean.starts_with("LAMMPS (")) {
    result.code_version = std::string(clean);
    return;
  }
  if (clean.starts_with("units ")) {
    const auto tokens = splitWhitespace(clean);
    if (tokens.size() >= 2) {
      result.metadata["lammps_units"] = tokens[1];
    }
  }
}

void parseMultiHeaderStep(std::string_view clean, LogParseState &state) {
  const auto tokens = splitWhitespace(clean);
  for (size_t idx = 0; idx + 1 < tokens.size(); ++idx) {
    if (tokens[idx] == "Step") {
      if (const auto step_val = parseDouble(tokens[idx + 1])) {
        if (!state.current_run.hasColumn("Step")) {
          state.current_run.column_names.emplace_back("Step");
        }
        state.current_run.columns["Step"].push_back(*step_val);
      }
      return;
    }
  }
}

void parseMultiKeyValues(std::string_view clean, LogParseState &state) {
  const auto tokens = splitWhitespace(clean);
  // Format: Key1 = Val1  Key2 = Val2 ...
  for (size_t idx = 0; idx + 2 < tokens.size(); ++idx) {
    if (tokens[idx + 1] != "=") {
      continue;
    }
    const auto val = parseDouble(tokens[idx + 2]);
    if (!val) {
      continue;
    }
    const std::string &key = tokens[idx];
    if (!state.current_run.hasColumn(key)) {
      state.current_run.column_names.push_back(key);
    }
    state.current_run.columns[key].push_back(*val);
    idx += 2;
  }
}

void handleTabularLine(std::string_view clean, LogParseState &state, CalculationResult &result) {
  if (clean.starts_with("Loop time") || clean.starts_with("WARNING:") || clean.empty()) {
    if (clean.starts_with("Loop time")) {
      state.saw_loop_time = true;
    }
    if (!clean.starts_with("WARNING:")) {
      flushCurrentRun(state, result);
    }
    return;
  }

  const auto tokens = splitWhitespace(clean);
  if (tokens.size() != state.current_run.column_names.size()) {
    flushCurrentRun(state, result);
    return;
  }

  std::vector<double> parsed_row;
  parsed_row.reserve(tokens.size());
  for (const auto &tok : tokens) {
    const auto val = parseDouble(tok);
    if (!val) {
      flushCurrentRun(state, result);
      return;
    }
    parsed_row.push_back(*val);
  }

  for (size_t col = 0; col < parsed_row.size(); ++col) {
    state.current_run.columns[state.current_run.column_names[col]].push_back(parsed_row[col]);
  }
}

void handleMultiLine(std::string_view clean, LogParseState &state, CalculationResult &result) {
  if (clean.starts_with("Loop time")) {
    state.saw_loop_time = true;
    flushCurrentRun(state, result);
    return;
  }
  if (clean.starts_with("------------ Step")) {
    parseMultiHeaderStep(clean, state);
    return;
  }
  if (clean.contains('=')) {
    parseMultiKeyValues(clean, state);
    return;
  }
  if (!clean.empty() && !clean.starts_with("WARNING:")) {
    flushCurrentRun(state, result);
  }
}

void handleScanningLine(std::string_view clean, LogParseState &state, CalculationResult &result) {
  parseMetadataLine(clean, result);
  if (clean.starts_with("Loop time")) {
    state.saw_loop_time = true;
    return;
  }
  if (clean.starts_with("------------ Step")) {
    state.mode = LogMode::MultiThermo;
    state.current_run = ThermoSeries{};
    parseMultiHeaderStep(clean, state);
    return;
  }
  const auto tokens = splitWhitespace(clean);
  if (isThermoHeaderLine(tokens)) {
    state.mode = LogMode::TabularThermo;
    state.current_run = ThermoSeries{};
    state.current_run.column_names = tokens;
    for (const auto &col : tokens) {
      state.current_run.columns[col] = {};
    }
  }
}

} // namespace

bool LammpsLogParser::canParse(const std::filesystem::path &path) const {
  const std::string fname = toLowerCopy(path.filename().string());
  const std::string ext = toLowerCopy(path.extension().string());
  return fname == "log.lammps" || fname.starts_with("log.") || ext == ".log" || ext == ".lammps";
}

std::expected<void, std::string> LammpsLogParser::parseInto(const std::filesystem::path &path,
                                                            CalculationResult &result) const {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("LammpsLogParser: cannot open file: " + path.string());
  }

  LogParseState state;
  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (state.mode == LogMode::TabularThermo) {
      handleTabularLine(clean, state, result);
    } else if (state.mode == LogMode::MultiThermo) {
      handleMultiLine(clean, state, result);
    } else {
      handleScanningLine(clean, state, result);
    }
  }
  flushCurrentRun(state, result);

  if (result.thermo_runs.empty()) {
    return std::unexpected("LammpsLogParser: no LAMMPS thermo blocks found in " + path.string());
  }

  result.origin = CodeOrigin::LAMMPS;
  result.converged = state.saw_loop_time;

  const auto &last_run = result.thermo_runs.back();
  const auto units_it = result.metadata.find("lammps_units");
  if (units_it != result.metadata.end() && units_it->second == "metal") {
    if (last_run.hasColumn("TotEng") && !last_run.columns.at("TotEng").empty()) {
      result.total_energy_ev = last_run.columns.at("TotEng").back();
    } else if (last_run.hasColumn("PotEng") && !last_run.columns.at("PotEng").empty()) {
      result.total_energy_ev = last_run.columns.at("PotEng").back();
    }
  }
  return {};
}

} // namespace correlation::results::parsers
