/**
 * @file CastepPhononParser.cpp
 * @brief Implementation of CASTEP `.phonon` and `.phonon_dos` parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepPhononParser.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <complex>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double kCm1ToThz = 0.0299792458;

[[nodiscard]] std::string lowerExtension(const std::filesystem::path &path) {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
  return ext;
}

[[nodiscard]] std::string trimCopy(std::string_view sv) {
  while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.front())) != 0) {
    sv.remove_prefix(1);
  }
  while (!sv.empty() && std::isspace(static_cast<unsigned char>(sv.back())) != 0) {
    sv.remove_suffix(1);
  }
  return std::string(sv);
}

[[nodiscard]] std::vector<std::string> splitWhitespace(std::string_view sv) {
  std::vector<std::string> tokens;
  std::istringstream iss{std::string(sv)};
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

[[nodiscard]] std::optional<int> parseInt(std::string_view tok) {
  int val = 0;
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end) {
    return val;
  }
  return std::nullopt;
}

struct PhononParseState {
  bool in_header{false};
  bool in_eigenvectors{false};
  int num_ions{0};
  int num_branches{0};
};

void parseHeaderLine(std::string_view clean, PhononParseState &st) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.empty()) {
    return;
  }
  if (clean.starts_with("Number of ions")) {
    if (const auto n = parseInt(tokens.back())) {
      st.num_ions = *n;
    }
  } else if (clean.starts_with("Number of branches")) {
    if (const auto n = parseInt(tokens.back())) {
      st.num_branches = *n;
    }
  }
}

void parseQPointLine(std::string_view clean, PhononParseState &st, PhononData &data) {
  const auto tokens = splitWhitespace(clean);
  // Format: q-pt= <idx> <qx> <qy> <qz> <weight>
  if (tokens.size() < 6) {
    return;
  }
  const auto qx = parseDouble(tokens[2]);
  const auto qy = parseDouble(tokens[3]);
  const auto qz = parseDouble(tokens[4]);
  const auto wt = parseDouble(tokens[5]);
  if (!qx || !qy || !qz || !wt) {
    return;
  }
  data.qpoints.push_back({*qx, *qy, *qz});
  data.qpoint_weights.push_back(*wt);
  data.modes_by_qpoint.emplace_back();
  st.in_eigenvectors = false;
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
  mode.frequency_thz = *freq * kCm1ToThz;
  if (tokens.size() >= 3) {
    mode.ir_intensity = parseDouble(tokens[2]);
  }
  if (tokens.size() >= 4) {
    mode.raman_activity = parseDouble(tokens[3]);
  }
  data.modes_by_qpoint.back().push_back(std::move(mode));
}

void parseEigenvectorLine(std::string_view clean, const PhononParseState &st, PhononData &data) {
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
  const auto rx = parseDouble(tokens[2]);
  const auto ix = parseDouble(tokens[3]);
  const auto ry = parseDouble(tokens[4]);
  const auto iy = parseDouble(tokens[5]);
  const auto rz = parseDouble(tokens[6]);
  const auto iz = parseDouble(tokens[7]);
  if (!mode_idx || !ion_idx || !rx || !ix || !ry || !iy || !rz || !iz) {
    return;
  }
  auto &modes = data.modes_by_qpoint.back();
  const int m = *mode_idx - 1;
  const int ion = *ion_idx - 1;
  if (m < 0 || static_cast<size_t>(m) >= modes.size() || ion < 0) {
    return;
  }
  auto &vecs = modes[static_cast<size_t>(m)].eigenvectors;
  const size_t needed = std::max(static_cast<size_t>(st.num_ions), static_cast<size_t>(ion + 1));
  if (vecs.size() < needed) {
    vecs.resize(needed);
  }
  vecs[static_cast<size_t>(ion)] = {
      std::complex<double>{*rx, *ix},
      std::complex<double>{*ry, *iy},
      std::complex<double>{*rz, *iz},
  };
}

std::expected<void, std::string> parsePhononFile(const std::filesystem::path &path,
                                                 PhononData &data) {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepPhononParser: cannot open file: " + path.string());
  }

  PhononParseState st;
  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.empty()) {
      continue;
    }
    if (clean == "BEGIN header") {
      st.in_header = true;
      continue;
    }
    if (clean == "END header") {
      st.in_header = false;
      data.num_atoms = st.num_ions;
      continue;
    }
    if (st.in_header) {
      parseHeaderLine(clean, st);
      continue;
    }
    if (clean.starts_with("q-pt=")) {
      parseQPointLine(clean, st, data);
      continue;
    }
    if (clean.starts_with("Phonon Eigenvectors")) {
      st.in_eigenvectors = true;
      continue;
    }
    if (st.in_eigenvectors) {
      parseEigenvectorLine(clean, st, data);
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
