/**
 * @file CastepBandsParser.cpp
 * @brief Implementation of CASTEP `.bands` electronic eigenvalue parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepBandsParser.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <charconv>
#include <cmath>
#include <fstream>
#include <numeric>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double kHartreeToEv = 27.211386245988;

struct RawKPointBlock {
  int kpt_index{0};
  std::array<double, 3> coords{};
  double weight{1.0};
  std::vector<std::vector<double>> spin_eigs_ha;
};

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

struct BandsHeader {
  int num_kpoints{0};
  int num_spins{1};
  int num_bands{0};
  double num_electrons{0.0};
  std::optional<double> fermi_ha;
};

bool tryParseHeaderLine(std::string_view clean, BandsHeader &hdr) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.empty()) {
    return true;
  }
  if (clean.starts_with("Number of k-points")) {
    if (const auto val = parseInt(tokens.back())) {
      hdr.num_kpoints = *val;
    }
    return true;
  }
  if (clean.starts_with("Number of spin components")) {
    if (const auto val = parseInt(tokens.back())) {
      hdr.num_spins = std::max(1, *val);
    }
    return true;
  }
  if (clean.starts_with("Number of electrons")) {
    double sum = 0.0;
    for (size_t i = 3; i < tokens.size(); ++i) {
      if (const auto val = parseDouble(tokens[i])) {
        sum += *val;
      }
    }
    hdr.num_electrons = sum;
    return true;
  }
  if (clean.starts_with("Number of eigenvalues")) {
    if (const auto val = parseInt(tokens.back())) {
      hdr.num_bands = *val;
    }
    return true;
  }
  if (clean.find("Fermi energy") != std::string_view::npos &&
      clean.find("atomic units") != std::string_view::npos) {
    std::vector<double> vals;
    for (const auto &tok : tokens) {
      if (const auto v = parseDouble(tok)) {
        vals.push_back(*v);
      }
    }
    if (!vals.empty()) {
      hdr.fermi_ha =
          std::accumulate(vals.begin(), vals.end(), 0.0) / static_cast<double>(vals.size());
    }
    return true;
  }
  return false;
}

std::optional<RawKPointBlock> parseKPointHeader(std::string_view clean, int num_spins) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 6) {
    return std::nullopt;
  }
  const auto idx = parseInt(tokens[1]);
  const auto kx = parseDouble(tokens[2]);
  const auto ky = parseDouble(tokens[3]);
  const auto kz = parseDouble(tokens[4]);
  const auto wt = parseDouble(tokens[5]);
  if (!idx || !kx || !ky || !kz || !wt) {
    return std::nullopt;
  }
  RawKPointBlock blk;
  blk.kpt_index = *idx;
  blk.coords = {*kx, *ky, *kz};
  blk.weight = *wt;
  blk.spin_eigs_ha.resize(static_cast<size_t>(num_spins));
  return blk;
}

void buildElectronicBands(const BandsHeader &hdr, std::vector<RawKPointBlock> &blocks,
                          CalculationResult &result) {
  std::ranges::sort(blocks, [](const RawKPointBlock &a, const RawKPointBlock &b) {
    return a.kpt_index < b.kpt_index;
  });

  ElectronicBands bands;
  bands.num_spins = hdr.num_spins;
  bands.num_kpoints = static_cast<int>(blocks.size());
  bands.num_bands =
      hdr.num_bands > 0 ? hdr.num_bands : static_cast<int>(blocks.front().spin_eigs_ha[0].size());
  bands.num_electrons = hdr.num_electrons;
  if (hdr.fermi_ha.has_value()) {
    bands.fermi_energy_ev = *hdr.fermi_ha * kHartreeToEv;
  }
  const auto soc_it = result.metadata.find("spin_orbit_coupling");
  bands.is_spin_orbit = (soc_it != result.metadata.end() && soc_it->second == "on");

  bands.kpoints.reserve(blocks.size());
  bands.kpoint_weights.reserve(blocks.size());
  double weight_sum = 0.0;
  for (const auto &blk : blocks) {
    bands.kpoints.push_back(blk.coords);
    bands.kpoint_weights.push_back(blk.weight);
    weight_sum += blk.weight;
  }
  if (weight_sum > 0.0) {
    for (double &w : bands.kpoint_weights) {
      w /= weight_sum;
    }
  }

  const size_t total_vals = static_cast<size_t>(bands.num_spins) *
                            static_cast<size_t>(bands.num_kpoints) *
                            static_cast<size_t>(bands.num_bands);
  bands.eigenvalues_ev.assign(total_vals, 0.0);

  for (size_t k = 0; k < blocks.size(); ++k) {
    for (int s = 0; s < bands.num_spins; ++s) {
      const auto &src = blocks[k].spin_eigs_ha[static_cast<size_t>(s)];
      const size_t copy_n = std::min(src.size(), static_cast<size_t>(bands.num_bands));
      const size_t base = (static_cast<size_t>(s) * static_cast<size_t>(bands.num_kpoints) + k) *
                          static_cast<size_t>(bands.num_bands);
      for (size_t b = 0; b < copy_n; ++b) {
        bands.eigenvalues_ev[base + b] = src[b] * kHartreeToEv;
      }
    }
  }

  if (result.origin == CodeOrigin::Unknown) {
    result.origin = CodeOrigin::CASTEP;
  }
  if (!result.fermi_energy_ev.has_value() && hdr.fermi_ha.has_value()) {
    result.fermi_energy_ev = bands.fermi_energy_ev;
  }
  result.bands = std::move(bands);
}

void processBandsLine(std::string_view clean, BandsHeader &hdr,
                      std::vector<RawKPointBlock> &blocks, int &current_spin) {
  if (clean.empty()) {
    return;
  }
  if (blocks.empty() && tryParseHeaderLine(clean, hdr)) {
    return;
  }
  if (clean.starts_with("K-point")) {
    if (auto blk = parseKPointHeader(clean, hdr.num_spins)) {
      blocks.push_back(std::move(*blk));
      current_spin = -1;
    }
    return;
  }
  if (clean.starts_with("Spin component")) {
    const auto tokens = splitWhitespace(clean);
    if (!tokens.empty()) {
      if (const auto sp = parseInt(tokens.back())) {
        current_spin = *sp - 1;
      }
    }
    return;
  }
  if (!blocks.empty() && current_spin >= 0 && current_spin < hdr.num_spins) {
    if (const auto eig = parseDouble(clean)) {
      blocks.back().spin_eigs_ha[static_cast<size_t>(current_spin)].push_back(*eig);
    }
  }
}

} // namespace

bool CastepBandsParser::canParse(const std::filesystem::path &path) const {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
  return ext == ".bands";
}

std::expected<void, std::string> CastepBandsParser::parseInto(const std::filesystem::path &path,
                                                              CalculationResult &result) const {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepBandsParser: cannot open file: " + path.string());
  }

  BandsHeader hdr;
  std::vector<RawKPointBlock> blocks;
  int current_spin = -1;

  std::string line;
  while (std::getline(file, line)) {
    processBandsLine(trimCopy(line), hdr, blocks, current_spin);
  }

  if (blocks.empty()) {
    return std::unexpected("CastepBandsParser: no k-point eigenvalue blocks found in " +
                           path.string());
  }

  buildElectronicBands(hdr, blocks, result);
  return {};
}

} // namespace correlation::results::parsers
