/**
 * @file PotcarAssembler.cpp
 * @brief Implementation of local-only VASP POTCAR assembler (reads user VASP_PP_PATH).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "decks/PotcarAssembler.hpp"

#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::decks {

namespace {

[[nodiscard]] std::filesystem::path resolveRootPath(const std::filesystem::path &pp_root) {
  if (!pp_root.empty()) {
    return pp_root;
  }
  if (const char *env_val = std::getenv("VASP_PP_PATH"); env_val != nullptr && *env_val != '\0') {
    return {env_val};
  }
  return {};
}

[[nodiscard]] std::string_view recommendedSuffix(std::string_view symbol) noexcept {
  static const std::map<std::string_view, std::string_view> VARIANTS = {
      {"Li", "_sv"}, {"Be", "_sv"}, {"Na", "_pv"}, {"Mg", "_pv"}, {"K", "_sv"},
      {"Ca", "_sv"}, {"Sc", "_sv"}, {"Ti", "_pv"}, {"V", "_pv"},  {"Cr", "_pv"},
      {"Mn", "_pv"}, {"Fe", "_pv"}, {"Co", "_pv"}, {"Ni", "_pv"}, {"Cu", "_pv"},
      {"Ga", "_d"},  {"Ge", "_d"},  {"Rb", "_sv"}, {"Sr", "_sv"}, {"Y", "_sv"},
      {"Zr", "_sv"}, {"Nb", "_pv"}, {"Mo", "_pv"}, {"Ba", "_sv"}, {"W", "_sv"},
      {"Bi", "_d"},  {"Pb", "_d"},  {"Sn", "_d"},  {"In", "_d"},
  };
  if (const auto iter = VARIANTS.find(symbol); iter != VARIANTS.end()) {
    return iter->second;
  }
  return "";
}

[[nodiscard]] std::vector<std::string> candidateDirNames(const std::string &symbol,
                                                         PotcarProfile profile) {
  std::vector<std::string> names;
  const std::string rec = std::string(recommendedSuffix(symbol));
  if (profile == PotcarProfile::GW) {
    if (!rec.empty()) {
      names.push_back(symbol + rec + "_GW");
    }
    names.push_back(symbol + "_GW");
  }
  if (profile != PotcarProfile::Standard && !rec.empty()) {
    names.push_back(symbol + rec);
  }
  names.push_back(symbol);
  return names;
}

[[nodiscard]] double extractEnmax(std::string_view content) {
  double max_enmax = 0.0;
  std::istringstream iss{std::string(content)};
  std::string line;
  while (std::getline(iss, line)) {
    const auto pos = line.find("ENMAX");
    if (pos == std::string::npos) {
      continue;
    }
    const auto eq_pos = line.find('=', pos);
    if (eq_pos == std::string::npos) {
      continue;
    }
    std::istringstream val_ss(line.substr(eq_pos + 1U));
    double enmax = 0.0;
    if (val_ss >> enmax) {
      max_enmax = std::max(max_enmax, enmax);
    }
  }
  return max_enmax;
}

[[nodiscard]] std::expected<std::pair<std::string, std::string>, std::string>
readSinglePotcar(const std::filesystem::path &root, const std::string &symbol,
                 PotcarProfile profile) {
  for (const auto &cand : candidateDirNames(symbol, profile)) {
    const auto pot_path = root / cand / "POTCAR";
    if (!std::filesystem::exists(pot_path)) {
      continue;
    }
    std::ifstream input(pot_path, std::ios::binary);
    if (!input.is_open()) {
      return std::unexpected("PotcarAssembler: cannot open " + pot_path.string());
    }
    std::ostringstream buf;
    buf << input.rdbuf();
    return std::make_pair(cand, buf.str());
  }
  return std::unexpected("PotcarAssembler: no POTCAR found for element '" + symbol + "' under " +
                         root.string());
}

} // namespace

std::expected<PotcarAssemblyResult, std::string>
PotcarAssembler::assemble(std::span<const std::string> species,
                          const std::filesystem::path &pp_root, PotcarProfile profile) {
  if (species.empty()) {
    return std::unexpected("PotcarAssembler: species list is empty.");
  }
  const std::filesystem::path root = resolveRootPath(pp_root);
  if (root.empty() || !std::filesystem::is_directory(root)) {
    return std::unexpected(
        "PotcarAssembler: VASP_PP_PATH is unset or directory does not exist: " + root.string());
  }

  PotcarAssemblyResult result{};
  for (const auto &sym : species) {
    auto entry = readSinglePotcar(root, sym, profile);
    if (!entry) {
      return std::unexpected(entry.error());
    }
    result.resolved_dirs.push_back(entry->first);
    result.max_enmax_ev = std::max(result.max_enmax_ev, extractEnmax(entry->second));
    result.potcar_content += entry->second;
    if (!result.potcar_content.empty() && result.potcar_content.back() != '\n') {
      result.potcar_content.push_back('\n');
    }
  }
  return result;
}

std::expected<PotcarAssemblyResult, std::string>
PotcarAssembler::assembleToFile(std::span<const std::string> species,
                                const std::filesystem::path &output_potcar,
                                const std::filesystem::path &pp_root, PotcarProfile profile) {
  auto assembled = assemble(species, pp_root, profile);
  if (!assembled) {
    return std::unexpected(assembled.error());
  }
  std::ofstream out(output_potcar, std::ios::binary | std::ios::trunc);
  if (!out.is_open()) {
    return std::unexpected("PotcarAssembler: cannot write " + output_potcar.string());
  }
  out << assembled->potcar_content;
  if (!out.good()) {
    return std::unexpected("PotcarAssembler: write failed on " + output_potcar.string());
  }
  return assembled;
}

} // namespace correlation::decks
