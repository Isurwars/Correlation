/**
 * @file LammpsFixAveParser.cpp
 * @brief Implementation of LAMMPS `fix ave/time` and `fix ave/chunk` parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/LammpsFixAveParser.hpp"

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

[[nodiscard]] std::optional<size_t> parseCount(std::string_view tok) {
  long long val = 0;
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end && val >= 0) {
    return static_cast<size_t>(val);
  }
  return std::nullopt;
}

[[nodiscard]] std::vector<std::string> parseCommentColumns(std::string_view comment) {
  if (!comment.empty() && comment.front() == '#') {
    comment.remove_prefix(1);
  }
  return splitWhitespace(comment);
}

void appendNumericRow(const std::vector<std::string> &tokens, ThermoSeries &series) {
  if (series.column_names.empty()) {
    for (size_t idx = 0; idx < tokens.size(); ++idx) {
      const std::string col = "col_" + std::to_string(idx);
      series.column_names.push_back(col);
      series.columns[col] = {};
    }
  }
  if (tokens.size() != series.column_names.size()) {
    return;
  }
  std::vector<double> vals;
  vals.reserve(tokens.size());
  for (const auto &tok : tokens) {
    const auto parsed = parseDouble(tok);
    if (!parsed) {
      return;
    }
    vals.push_back(*parsed);
  }
  for (size_t col = 0; col < vals.size(); ++col) {
    series.columns[series.column_names[col]].push_back(vals[col]);
  }
}

std::expected<void, std::string> parseChunkBlocks(const std::vector<std::string> &data_lines,
                                                  const std::vector<std::string> &chunk_cols,
                                                  CalculationResult &result) {
  size_t line_idx = 0;
  while (line_idx < data_lines.size()) {
    const auto hdr_tokens = splitWhitespace(data_lines[line_idx]);
    ++line_idx;
    if (hdr_tokens.size() < 2) {
      continue;
    }
    const auto step_val = parseDouble(hdr_tokens[0]);
    const auto n_chunks = parseCount(hdr_tokens[1]);
    if (!step_val || !n_chunks) {
      continue;
    }

    ThermoSeries block;
    block.column_names = chunk_cols;
    for (const auto &col : block.column_names) {
      block.columns[col] = {};
    }
    for (size_t row = 0; row < *n_chunks && line_idx < data_lines.size(); ++row, ++line_idx) {
      appendNumericRow(splitWhitespace(data_lines[line_idx]), block);
    }
    if (block.rowCount() > 0) {
      block.column_names.emplace_back("Timestep");
      block.columns["Timestep"].assign(block.rowCount(), *step_val);
      result.thermo_runs.push_back(std::move(block));
    }
  }
  return {};
}

void parseAveTimeRows(const std::vector<std::string> &data_lines,
                      const std::vector<std::string> &header_cols, CalculationResult &result) {
  ThermoSeries series;
  series.column_names = header_cols;
  for (const auto &col : series.column_names) {
    series.columns[col] = {};
  }
  for (const auto &row_line : data_lines) {
    appendNumericRow(splitWhitespace(row_line), series);
  }
  if (series.rowCount() > 0) {
    result.thermo_runs.push_back(std::move(series));
  }
}

void collectFixAveLines(std::ifstream &file, bool &is_chunk_mode,
                        std::vector<std::string> &header_cols,
                        std::vector<std::string> &data_lines) {
  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.empty()) {
      continue;
    }
    if (clean.front() != '#') {
      data_lines.push_back(clean);
      continue;
    }
    if (clean.contains("Chunk-averaged") || clean.contains("Number-of-chunks")) {
      is_chunk_mode = true;
      continue;
    }
    const auto cols = parseCommentColumns(clean);
    if (cols.size() >= 2 && cols[0] != "Time-averaged") {
      header_cols = cols;
    }
  }
}

} // namespace

bool LammpsFixAveParser::canParse(const std::filesystem::path &path) const {
  const std::string ext = toLowerCopy(path.extension().string());
  return ext == ".ave" || ext == ".profile" || ext == ".chunk";
}

std::expected<void, std::string> LammpsFixAveParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &result) const {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("LammpsFixAveParser: cannot open file: " + path.string());
  }

  bool is_chunk_mode = false;
  std::vector<std::string> header_cols;
  std::vector<std::string> data_lines;
  collectFixAveLines(file, is_chunk_mode, header_cols, data_lines);

  if (data_lines.empty()) {
    return std::unexpected("LammpsFixAveParser: no numeric data found in " + path.string());
  }

  const size_t before_count = result.thermo_runs.size();
  if (is_chunk_mode) {
    if (auto status = parseChunkBlocks(data_lines, header_cols, result); !status) {
      return status;
    }
  } else {
    parseAveTimeRows(data_lines, header_cols, result);
  }

  if (result.thermo_runs.size() == before_count) {
    return std::unexpected("LammpsFixAveParser: failed to parse any valid rows in " +
                           path.string());
  }

  if (result.origin == CodeOrigin::Unknown) {
    result.origin = CodeOrigin::LAMMPS;
  }
  return {};
}

} // namespace correlation::results::parsers
