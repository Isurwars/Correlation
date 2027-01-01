/**
 * @file QeOutputParser.cpp
 * @brief Implementation of Quantum ESPRESSO pw.x stdout and data-file-schema.xml result parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/QeOutputParser.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double RY_TO_EV = 13.605693122994;
constexpr double HA_TO_EV = 27.211386245988;
constexpr double RY_BOHR_TO_EV_ANG = 25.71104309541616;
constexpr double KBAR_TO_GPA = 0.1;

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

[[nodiscard]] std::optional<double> parseFirstDoubleAfter(std::string_view line,
                                                          std::size_t start_pos) {
  const auto tokens = splitWhitespace(line.substr(start_pos));
  for (const auto tok : tokens) {
    if (const auto parsed = utils::parseDouble(tok); parsed) {
      return parsed;
    }
  }
  return std::nullopt;
}

[[nodiscard]] std::optional<std::string_view> extractXmlTagBody(std::string_view xml,
                                                                std::string_view tag) {
  const std::string open_tag = "<" + std::string(tag) + ">";
  const std::string close_tag = "</" + std::string(tag) + ">";
  const std::size_t open_pos = xml.find(open_tag);
  if (open_pos == std::string_view::npos) {
    return std::nullopt;
  }
  const std::size_t body_start = open_pos + open_tag.size();
  const std::size_t close_pos = xml.find(close_tag, body_start);
  if (close_pos == std::string_view::npos) {
    return std::nullopt;
  }
  return xml.substr(body_start, close_pos - body_start);
}

void parseStressBlock(std::istream &input, CalculationResult &result) {
  StressTensor tensor{};
  bool valid = true;
  std::string row_line;
  for (std::size_t row = 0U; row < 3U; ++row) {
    if (!std::getline(input, row_line)) {
      valid = false;
      break;
    }
    const auto tokens = splitWhitespace(row_line);
    if (tokens.size() < 6U) {
      valid = false;
      break;
    }
    for (std::size_t col = 0U; col < 3U; ++col) {
      const auto kbar = utils::parseDouble(tokens[col + 3U]);
      if (!kbar) {
        valid = false;
        break;
      }
      tensor.gpa.at(row).at(col) = *kbar * KBAR_TO_GPA;
    }
  }
  if (valid) {
    result.stress = tensor;
  }
}

void parseForceLine(std::string_view line, std::vector<math::Vector3<double>> &forces) {
  const std::size_t eq_pos = line.find('=');
  if (eq_pos == std::string_view::npos) {
    return;
  }
  const auto tokens = splitWhitespace(line.substr(eq_pos + 1U));
  if (tokens.size() < 3U) {
    return;
  }
  const auto fx_val = utils::parseDouble(tokens[0]);
  const auto fy_val = utils::parseDouble(tokens[1]);
  const auto fz_val = utils::parseDouble(tokens[2]);
  if (fx_val && fy_val && fz_val) {
    forces.emplace_back(*fx_val * RY_BOHR_TO_EV_ANG, *fy_val * RY_BOHR_TO_EV_ANG,
                        *fz_val * RY_BOHR_TO_EV_ANG);
  }
}

std::expected<void, std::string> parseQeXml(const std::istream &input, CalculationResult &result) {
  std::ostringstream buf;
  buf << input.rdbuf();
  const std::string content = buf.str();
  const std::string_view view(content);

  if (const auto conv = extractXmlTagBody(view, "convergence_achieved")) {
    result.converged = toLowerCopy(*conv).contains("true");
  }
  if (const auto etot = extractXmlTagBody(view, "etot")) {
    if (const auto val = parseFirstDoubleAfter(*etot, 0U)) {
      result.total_energy_ev = *val * HA_TO_EV;
    }
  }
  if (const auto fermi = extractXmlTagBody(view, "fermi_energy")) {
    if (const auto val = parseFirstDoubleAfter(*fermi, 0U)) {
      result.fermi_energy_ev = *val * HA_TO_EV;
    }
  }
  return {};
}

struct QeStdoutState {
  int step_counter{0};
  bool reading_forces{false};
  std::vector<math::Vector3<double>> current_forces;
};

void handleEnergyLine(std::string_view view, QeStdoutState &state, CalculationResult &result) {
  const std::size_t eq_pos = view.find('=');
  if (eq_pos == std::string_view::npos) {
    return;
  }
  const auto energy_ry = parseFirstDoubleAfter(view, eq_pos + 1U);
  if (!energy_ry) {
    return;
  }
  const double energy_ev = *energy_ry * RY_TO_EV;
  result.total_energy_ev = energy_ev;
  ++state.step_counter;
  IonicStep step{};
  step.step = state.step_counter;
  step.total_energy_ev = energy_ev;
  result.ionic_history.push_back(std::move(step));
}

void processQeStdoutLine(std::string_view view, std::istream &input, QeStdoutState &state,
                         CalculationResult &result) {
  if (view.contains("JOB DONE.")) {
    result.converged = true;
  }
  if (view.contains("!    total energy")) {
    handleEnergyLine(view, state, result);
  } else if (view.contains("the Fermi energy is")) {
    const std::size_t pos = view.find("is");
    if (const auto fermi = parseFirstDoubleAfter(view, pos + 2U)) {
      result.fermi_energy_ev = fermi;
    }
  } else if (view.contains("highest occupied")) {
    if (const auto homo = parseFirstDoubleAfter(view, 0U)) {
      result.fermi_energy_ev = homo;
    }
  } else if (view.contains("total   stress  (Ry/bohr**3)")) {
    parseStressBlock(input, result);
  } else if (view.contains("Forces acting on atoms")) {
    state.reading_forces = true;
    state.current_forces.clear();
  } else if (state.reading_forces && view.contains("atom ") && view.contains("force =")) {
    parseForceLine(view, state.current_forces);
  } else if (state.reading_forces && view.contains("Total force =")) {
    state.reading_forces = false;
    if (!state.current_forces.empty()) {
      result.forces_ev_a = state.current_forces;
    }
  }
}

std::expected<void, std::string> parseQeStdout(std::istream &input, CalculationResult &result) {
  std::string line;
  QeStdoutState state{};
  while (std::getline(input, line)) {
    processQeStdoutLine(line, input, state, result);
  }
  return {};
}

} // namespace

bool QeOutputParser::canParse(const std::filesystem::path &path) const {
  const std::string ext = toLowerCopy(path.extension().string());
  const std::string fname = toLowerCopy(path.filename().string());
  if (ext == ".pwo" || fname == "data-file-schema.xml") {
    return true;
  }
  if (ext == ".out") {
    std::ifstream probe(path);
    std::string line;
    for (int idx = 0; idx < 20 && std::getline(probe, line); ++idx) {
      if (line.contains("Program PWSCF")) {
        return true;
      }
    }
  }
  return false;
}

std::expected<void, std::string> QeOutputParser::parseInto(const std::filesystem::path &path,
                                                           CalculationResult &result) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("QeOutputParser: failed to open " + path.string());
  }
  result.origin = CodeOrigin::QuantumEspresso;
  const std::string fname = toLowerCopy(path.filename().string());
  if (fname == "data-file-schema.xml") {
    return parseQeXml(input, result);
  }
  return parseQeStdout(input, result);
}

} // namespace correlation::results::parsers
