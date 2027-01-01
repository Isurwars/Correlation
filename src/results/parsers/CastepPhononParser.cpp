/**
 * @file CastepPhononParser.cpp
 * @brief Implementation of CASTEP `.phonon` and `.phonon_dos` parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepPhononParser.hpp"
#include "utils/NumberParse.hpp"
#include "utils/TextParse.hpp"

#include <algorithm>
#include <complex>
#include <fstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double K_CM1_TO_THZ = 0.0299792458;

using correlation::utils::lowerExtension;
using correlation::utils::parseDouble;
using correlation::utils::splitWhitespace;
using correlation::utils::trimCopy;

[[nodiscard]] std::optional<int> parseInt(std::string_view tok) {
  return correlation::utils::parseInt<int>(tok);
}

struct PhononParseState {
  bool in_header{false};
  bool in_eigenvectors{false};
  int num_ions{0};
  int num_branches{0};
};

void parseHeaderLine(std::string_view clean, PhononParseState &state) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.empty()) {
    return;
  }
  if (clean.starts_with("Number of ions")) {
    if (const auto count = parseInt(tokens.back())) {
      state.num_ions = *count;
    }
  } else if (clean.starts_with("Number of branches")) {
    if (const auto count = parseInt(tokens.back())) {
      state.num_branches = *count;
    }
  }
}

void parseQPointLine(std::string_view clean, PhononParseState &state, PhononData &data) {
  const auto tokens = splitWhitespace(clean);
  // Format: q-pt= <idx> <qx> <qy> <qz> <weight>
  if (tokens.size() < 6) {
    return;
  }
  const auto q_x = parseDouble(tokens[2]);
  const auto q_y = parseDouble(tokens[3]);
  const auto q_z = parseDouble(tokens[4]);
  const auto weight = parseDouble(tokens[5]);
  if (!q_x || !q_y || !q_z || !weight) {
    return;
  }
  data.qpoints.push_back({*q_x, *q_y, *q_z});
  data.qpoint_weights.push_back(*weight);
  data.modes_by_qpoint.emplace_back();
  state.in_eigenvectors = false;
}

void parseFrequencyLine(std::string_view clean, PhononData &data) {
  if (data.modes_by_qpoint.empty()) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 2) {
    return;
  }
  const auto branch = parseInt(tokens[0]);
  const auto freq = parseDouble(tokens[1]);
  if (!branch || !freq) {
    return;
  }
  PhononMode mode;
  mode.frequency_cm1 = *freq;
  mode.frequency_thz = *freq * K_CM1_TO_THZ;
  if (tokens.size() >= 3) {
    mode.ir_intensity = parseDouble(tokens[2]);
  }
  if (tokens.size() >= 4) {
    mode.raman_activity = parseDouble(tokens[3]);
  }
  data.modes_by_qpoint.back().push_back(std::move(mode));
}

void parseEigenvectorLine(std::string_view clean, const PhononParseState &state, PhononData &data) {
  if (data.modes_by_qpoint.empty()) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  // Format: <mode_1based> <ion_1based> Re_x Im_x Re_y Im_y Re_z Im_z
  if (tokens.size() < 8) {
    return;
  }
  const auto mode_idx = parseInt(tokens[0]);
  const auto ion_idx = parseInt(tokens[1]);
  const auto re_x = parseDouble(tokens[2]);
  const auto im_x = parseDouble(tokens[3]);
  const auto re_y = parseDouble(tokens[4]);
  const auto im_y = parseDouble(tokens[5]);
  const auto re_z = parseDouble(tokens[6]);
  const auto im_z = parseDouble(tokens[7]);
  if (!mode_idx || !ion_idx || !re_x || !im_x || !re_y || !im_y || !re_z || !im_z) {
    return;
  }
  auto &modes = data.modes_by_qpoint.back();
  const int mode = *mode_idx - 1;
  const int ion = *ion_idx - 1;
  if (mode < 0 || static_cast<size_t>(mode) >= modes.size() || ion < 0) {
    return;
  }
  auto &vecs = modes[static_cast<size_t>(mode)].eigenvectors;
  const size_t needed = std::max(static_cast<size_t>(state.num_ions), static_cast<size_t>(ion + 1));
  if (vecs.size() < needed) {
    vecs.resize(needed);
  }
  vecs[static_cast<size_t>(ion)] = {
      std::complex<double>{*re_x, *im_x},
      std::complex<double>{*re_y, *im_y},
      std::complex<double>{*re_z, *im_z},
  };
}

std::expected<void, std::string> parsePhononFile(const std::filesystem::path &path,
                                                 PhononData &data) {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepPhononParser: cannot open file: " + path.string());
  }

  PhononParseState state;
  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.empty()) {
      continue;
    }
    if (clean == "BEGIN header") {
      state.in_header = true;
      continue;
    }
    if (clean == "END header") {
      state.in_header = false;
      data.num_atoms = state.num_ions;
      continue;
    }
    if (state.in_header) {
      parseHeaderLine(clean, state);
      continue;
    }
    if (clean.starts_with("q-pt=")) {
      parseQPointLine(clean, state, data);
      continue;
    }
    if (clean.starts_with("Phonon Eigenvectors")) {
      state.in_eigenvectors = true;
      continue;
    }
    if (state.in_eigenvectors) {
      parseEigenvectorLine(clean, state, data);
    } else {
      parseFrequencyLine(clean, data);
    }
  }

  if (data.qpoints.empty()) {
    return std::unexpected("CastepPhononParser: no q-points found in " + path.string());
  }
  return {};
}

std::expected<void, std::string> parsePhononDosFile(const std::filesystem::path &path,
                                                    PhononData &data) {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepPhononParser: cannot open file: " + path.string());
  }

  data.dos_frequencies_cm1.clear();
  data.dos_values.clear();

  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.empty() || clean.front() == '#' || clean.front() == '!') {
      continue;
    }
    const auto tokens = splitWhitespace(clean);
    if (tokens.size() < 2) {
      continue;
    }
    const auto freq = parseDouble(tokens[0]);
    const auto val = parseDouble(tokens[1]);
    if (freq && val) {
      data.dos_frequencies_cm1.push_back(*freq);
      data.dos_values.push_back(*val);
    }
  }

  if (data.dos_frequencies_cm1.empty()) {
    return std::unexpected("CastepPhononParser: no DOS data found in " + path.string());
  }
  return {};
}

} // namespace

bool CastepPhononParser::canParse(const std::filesystem::path &path) const {
  const std::string ext = lowerExtension(path);
  return ext == ".phonon" || ext == ".phonon_dos";
}

std::expected<void, std::string> CastepPhononParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &result) const {
  if (!result.phonons.has_value()) {
    result.phonons = PhononData{};
  }
  const std::string ext = lowerExtension(path);
  auto status = (ext == ".phonon_dos") ? parsePhononDosFile(path, *result.phonons)
                                       : parsePhononFile(path, *result.phonons);
  if (!status) {
    return status;
  }
  if (result.origin == CodeOrigin::Unknown) {
    result.origin = CodeOrigin::CASTEP;
  }
  return {};
}

} // namespace correlation::results::parsers
