/**
 * @file VaspOszicarParser.cpp
 * @brief Implementation of VASP OSZICAR parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspOszicarParser.hpp"

#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <cctype>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string toUpperCopy(std::string text) {
  std::ranges::transform(text, text.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return text;
}

[[nodiscard]] bool parseScfLine(std::string_view trimmed, ScfStep &out_step) {
  const size_t colon = trimmed.find(':');
  if (colon == std::string_view::npos || colon == 0U || colon > 8U) {
    return false;
  }
  for (size_t idx = 0U; idx < colon; ++idx) {
    const auto chr = static_cast<unsigned char>(trimmed[idx]);
    if (std::isalpha(chr) == 0 && std::isspace(chr) == 0) {
      return false;
    }
  }
  std::vector<std::string_view> toks;
  detail::splitTokens(trimmed.substr(colon + 1U), toks);
  if (toks.size() < 3U) {
    return false;
  }
  const auto iter_num = detail::parseInt(toks[0]);
  const auto energy = detail::parseDouble(toks[1]);
  const auto delta_e = detail::parseDouble(toks[2]);
  if (!iter_num.has_value() || !energy.has_value() || !delta_e.has_value()) {
    return false;
  }
  out_step.iteration = *iter_num;
  out_step.energy_ev = *energy;
  out_step.delta_energy_ev = *delta_e;
  return true;
}

[[nodiscard]] std::optional<double> extractKeyValue(std::string_view line, std::string_view key) {
  size_t pos = line.find(key);
  while (pos != std::string_view::npos) {
    const bool left_ok = (pos == 0U || line[pos - 1U] == ' ' || line[pos - 1U] == '\t');
    if (left_ok) {
      std::string_view rest = line.substr(pos + key.size());
      const std::string_view val_tok = detail::nextToken(rest);
      if (auto parsed = detail::parseDouble(val_tok)) {
        return parsed;
      }
    }
    pos = line.find(key, pos + 1U);
  }
  return std::nullopt;
}

[[nodiscard]] bool parseIonicLine(std::string_view trimmed, IonicStep &out_step) {
  std::string_view cursor = trimmed;
  const std::string_view first = detail::nextToken(cursor);
  const auto step_idx = detail::parseInt(first);
  if (!step_idx.has_value()) {
    return false;
  }
  const auto free_e = extractKeyValue(cursor, "F=");
  const auto e0_val = extractKeyValue(cursor, "E0=");
  if (!free_e.has_value() && !e0_val.has_value()) {
    return false;
  }
  out_step.step = *step_idx;
  out_step.free_energy_ev = free_e.value_or(e0_val.value_or(0.0));
  out_step.total_energy_ev = e0_val.value_or(out_step.free_energy_ev);
  if (const auto temp = extractKeyValue(cursor, "T=")) {
    out_step.temperature_k = *temp;
  }
  return true;
}

} // namespace

bool VaspOszicarParser::canParse(const std::filesystem::path &path) const {
  const std::string upper = toUpperCopy(path.filename().string());
  return upper == "OSZICAR" || upper.ends_with(".OSZICAR") || upper.starts_with("OSZICAR.");
}

std::expected<void, std::string> VaspOszicarParser::parseInto(const std::filesystem::path &path,
                                                              CalculationResult &target) const {
  try {
    detail::LineScanner scanner(path);
    std::vector<IonicStep> steps;
    std::vector<ScfStep> pending_scf;

    std::string_view raw_line;
    while (scanner.nextLine(raw_line)) {
      const std::string_view trimmed = detail::trimView(raw_line);
      if (trimmed.empty()) {
        continue;
      }
      ScfStep scf{};
      if (parseScfLine(trimmed, scf)) {
        pending_scf.push_back(scf);
        continue;
      }
      IonicStep ionic{};
      if (parseIonicLine(trimmed, ionic)) {
        ionic.scf_steps = std::move(pending_scf);
        pending_scf.clear();
        steps.push_back(std::move(ionic));
      }
    }

    if (steps.empty()) {
      return std::unexpected("VaspOszicarParser: no ionic steps found in " + path.string());
    }

    if (target.origin == CodeOrigin::Unknown) {
      target.origin = CodeOrigin::VASP;
    }
    if (target.ionic_history.empty()) {
      target.ionic_history = std::move(steps);
    } else if (target.ionic_history.size() == steps.size()) {
      for (size_t idx = 0U; idx < steps.size(); ++idx) {
        if (target.ionic_history[idx].scf_steps.empty()) {
          target.ionic_history[idx].scf_steps = std::move(steps[idx].scf_steps);
        }
      }
    }

    const auto &last = target.ionic_history.back();
    if (!target.total_energy_ev.has_value()) {
      target.total_energy_ev = last.total_energy_ev;
    }
    if (!target.free_energy_ev.has_value()) {
      target.free_energy_ev = last.free_energy_ev;
    }
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("VaspOszicarParser: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
