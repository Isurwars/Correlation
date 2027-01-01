/**
 * @file CastepOutputParser.cpp
 * @brief Implementation of CASTEP `.castep` output file parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepOutputParser.hpp"
#include "utils/NumberParse.hpp"
#include "utils/TextParse.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

enum class Section : uint8_t {
  None,
  Lattice,
  Positions,
  Forces,
  Stress,
  Mulliken,
  Hirshfeld,
};

struct ParseState {
  Section section{Section::None};
  std::vector<std::array<double, 3>> lattice_rows;
  std::vector<std::string> species;
  std::vector<std::array<double, 3>> frac_coords;
  std::vector<math::Vector3<double>> forces;
  std::vector<std::array<double, 3>> stress_rows;
  std::vector<double> mulliken_charges;
  std::vector<double> mulliken_spins;
  std::vector<double> hirshfeld_charges;
  std::vector<ScfStep> current_scf;
  std::optional<double> final_energy;
  std::optional<double> corrected_energy;
  std::optional<double> free_energy;
  std::optional<double> fermi_ev;
  bool scf_failed{false};
};

using correlation::utils::splitWhitespace;
using correlation::utils::trimCopy;

[[nodiscard]] std::optional<double> parseDoubleToken(const std::string &tok) {
  return correlation::utils::parseDouble(tok);
}

[[nodiscard]] std::optional<int> parseIntToken(const std::string &tok) {
  return correlation::utils::parseInt<int>(tok);
}

[[nodiscard]] std::optional<double> extractNumberAfterEquals(std::string_view line) {
  const size_t eq_pos = line.find('=');
  if (eq_pos == std::string_view::npos) {
    return std::nullopt;
  }
  const auto tokens = splitWhitespace(line.substr(eq_pos + 1));
  if (tokens.empty()) {
    return std::nullopt;
  }
  return parseDoubleToken(tokens.front());
}

void parseScfLine(std::string_view clean, ParseState &state) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 4 || tokens[0] == "Initial" || tokens[0] == "SCF" ||
      tokens[0].contains("---")) {
    return;
  }
  const auto iter = parseIntToken(tokens[0]);
  const auto energy = parseDoubleToken(tokens[1]);
  if (!iter || !energy) {
    return;
  }
  ScfStep step;
  step.iteration = *iter;
  step.energy_ev = *energy;
  if (tokens.size() >= 5) {
    if (const auto fermi_val = parseDoubleToken(tokens[2])) {
      step.fermi_energy_ev = *fermi_val;
    }
    if (const auto delta_e = parseDoubleToken(tokens[3])) {
      step.delta_energy_ev = *delta_e;
    }
  }
  state.current_scf.push_back(step);
}

void parseLatticeLine(std::string_view clean, ParseState &state) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() >= 3 && state.lattice_rows.size() < 3) {
    const auto x = parseDoubleToken(tokens[0]);
    const auto y = parseDoubleToken(tokens[1]);
    const auto z = parseDoubleToken(tokens[2]);
    if (x && y && z) {
      state.lattice_rows.push_back({*x, *y, *z});
      if (state.lattice_rows.size() == 3) {
        state.section = Section::None;
      }
      return;
    }
  }
  if (!clean.empty()) {
    state.section = Section::None;
  }
}

void parsePositionLine(std::string_view clean, ParseState &state) {
  if (clean.contains("x---") || clean.contains("Element")) {
    return;
  }
  if (clean.contains("xxxxxxxx") || clean.contains("No user defined")) {
    state.section = Section::None;
    return;
  }
  std::string stripped(clean);
  std::ranges::replace(stripped, 'x', ' ');
  const auto tokens = splitWhitespace(stripped);
  if (tokens.size() >= 5) {
    const auto frac_u = parseDoubleToken(tokens[2]);
    const auto frac_v = parseDoubleToken(tokens[3]);
    const auto frac_w = parseDoubleToken(tokens[4]);
    if (frac_u && frac_v && frac_w) {
      state.species.push_back(tokens[0]);
      state.frac_coords.push_back({*frac_u, *frac_v, *frac_w});
    }
  }
}

void parseForceLine(std::string_view clean, ParseState &state) {
  if (clean.contains("---") || clean.contains("x  y  z")) {
    return;
  }
  if (!clean.contains('*')) {
    state.section = Section::None;
    return;
  }
  std::string stripped(clean);
  std::ranges::replace(stripped, '*', ' ');
  const auto tokens = splitWhitespace(stripped);
  if (tokens.size() >= 5) {
    const size_t tok_count = tokens.size();
    const auto force_x = parseDoubleToken(tokens[tok_count - 3]);
    const auto force_y = parseDoubleToken(tokens[tok_count - 2]);
    const auto force_z = parseDoubleToken(tokens[tok_count - 1]);
    if (force_x && force_y && force_z) {
      state.forces.emplace_back(*force_x, *force_y, *force_z);
    }
  }
}

void parseStressLine(std::string_view clean, ParseState &state) {
  if (clean.contains("Pressure:") || state.stress_rows.size() == 3) {
    state.section = Section::None;
    return;
  }
  if (clean.contains("---")) {
    return;
  }
  if (!clean.contains('*')) {
    state.section = Section::None;
    return;
  }
  std::string stripped(clean);
  std::ranges::replace(stripped, '*', ' ');
  const auto tokens = splitWhitespace(stripped);
  if (tokens.size() == 4 && (tokens[0] == "x" || tokens[0] == "y" || tokens[0] == "z")) {
    const auto stress_0 = parseDoubleToken(tokens[1]);
    const auto stress_1 = parseDoubleToken(tokens[2]);
    const auto stress_2 = parseDoubleToken(tokens[3]);
    if (stress_0 && stress_1 && stress_2) {
      state.stress_rows.push_back({*stress_0, *stress_1, *stress_2});
    }
  }
}

void parseMullikenLine(std::string_view clean, ParseState &state) {
  if (clean.empty() || clean.contains("======")) {
    if (!state.mulliken_charges.empty()) {
      state.section = Section::None;
    }
    return;
  }
  if (clean.contains("Species") || clean.contains("------")) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 5) {
    if (!state.mulliken_charges.empty()) {
      state.section = Section::None;
    }
    return;
  }
  // Check second token is integer ion index.
  if (tokens[1].empty() || std::isdigit(static_cast<unsigned char>(tokens[1][0])) == 0) {
    return;
  }
  // Non-spin-polarized: Species Ion s p d f Total Charge(e) [7 cols]
  // Spin-polarized:     Species Ion s p d f Total Charge(e) Spin(hbar/2) [8+ cols]
  if (tokens.size() >= 8) {
    if (const auto chg = parseDoubleToken(tokens[tokens.size() - 2])) {
      state.mulliken_charges.push_back(*chg);
    }
    if (const auto spn = parseDoubleToken(tokens.back())) {
      state.mulliken_spins.push_back(*spn);
    }
  } else if (const auto chg = parseDoubleToken(tokens.back())) {
    state.mulliken_charges.push_back(*chg);
  }
}

void parseHirshfeldLine(std::string_view clean, ParseState &state) {
  if (clean.empty() || clean.contains("======")) {
    if (!state.hirshfeld_charges.empty()) {
      state.section = Section::None;
    }
    return;
  }
  if (clean.contains("Species") || clean.contains("------")) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 3U) {
    if (!state.hirshfeld_charges.empty()) {
      state.section = Section::None;
    }
    return;
  }
  if (tokens[1].empty() || std::isdigit(static_cast<unsigned char>(tokens[1][0])) == 0) {
    return;
  }
  if (const auto chg = parseDoubleToken(tokens[2])) {
    state.hirshfeld_charges.push_back(*chg);
  }
}

void parseMetadataScalars(std::string_view clean, CalculationResult &result) {
  if (clean.contains("CASTEP version")) {
    std::string ver(clean);
    std::ranges::replace(ver, '|', ' ');
    result.code_version = trimCopy(ver);
    return;
  }
  const size_t colon = clean.find(':');
  if (colon == std::string_view::npos) {
    return;
  }
  if (clean.contains("spin-orbit coupling")) {
    result.metadata["spin_orbit_coupling"] = trimCopy(clean.substr(colon + 1));
  } else if (clean.contains("using functional")) {
    result.metadata["xc_functional"] = trimCopy(clean.substr(colon + 1));
  }
}

void parseEnergyScalars(std::string_view clean, ParseState &state) {
  if (clean.contains("Total energy corrected for finite basis set")) {
    if (const auto val = extractNumberAfterEquals(clean)) {
      state.corrected_energy = val;
    }
  } else if (clean.contains("Final free energy (E-TS)")) {
    if (const auto val = extractNumberAfterEquals(clean)) {
      state.free_energy = val;
    }
  } else if (clean.contains("Final energy, E")) {
    if (const auto val = extractNumberAfterEquals(clean)) {
      state.final_energy = val;
    }
  } else if (clean.contains("SCF failed to converge")) {
    state.scf_failed = true;
  }
}

void parseFermiScalar(std::string_view clean, ParseState &state) {
  if (!clean.contains("Fermi energy") || !clean.contains("eV") || clean.contains("tolerance")) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  for (size_t i = 0; i + 1 < tokens.size(); ++i) {
    if (tokens[i + 1] == "eV") {
      if (const auto val = parseDoubleToken(tokens[i])) {
        state.fermi_ev = val;
      }
    }
  }
}

void parseHeaderAndScalars(std::string_view clean, ParseState &state, CalculationResult &result) {
  parseMetadataScalars(clean, result);
  parseEnergyScalars(clean, state);
  parseFermiScalar(clean, state);
}

void detectSectionStart(std::string_view clean, ParseState &state) {
  if (clean.contains("Real Lattice(A)")) {
    state.section = Section::Lattice;
    state.lattice_rows.clear();
  } else if (clean.contains("Fractional coordinates of atoms")) {
    state.section = Section::Positions;
    state.species.clear();
    state.frac_coords.clear();
  } else if (clean.contains("Cartesian components (eV/A)")) {
    state.section = Section::Forces;
    state.forces.clear();
  } else if (clean.contains("Cartesian components (GPa)")) {
    state.section = Section::Stress;
    state.stress_rows.clear();
  } else if (clean.contains("Atomic Populations (Mulliken)")) {
    state.section = Section::Mulliken;
    state.mulliken_charges.clear();
    state.mulliken_spins.clear();
  } else if (clean.contains("Hirshfeld Analysis")) {
    state.section = Section::Hirshfeld;
    state.hirshfeld_charges.clear();
  }
}

void dispatchActiveSection(std::string_view clean, ParseState &state) {
  switch (state.section) {
  case Section::None:
    return;
  case Section::Lattice:
    parseLatticeLine(clean, state);
    return;
  case Section::Positions:
    parsePositionLine(clean, state);
    return;
  case Section::Forces:
    parseForceLine(clean, state);
    return;
  case Section::Stress:
    parseStressLine(clean, state);
    return;
  case Section::Mulliken:
    parseMullikenLine(clean, state);
    return;
  case Section::Hirshfeld:
    parseHirshfeldLine(clean, state);
    return;
  }
}

void finalizeResult(const ParseState &state, CalculationResult &result) {
  result.origin = CodeOrigin::CASTEP;
  if (state.corrected_energy.has_value()) {
    result.total_energy_ev = state.corrected_energy;
  } else if (state.final_energy.has_value()) {
    result.total_energy_ev = state.final_energy;
  }
  if (state.free_energy.has_value()) {
    result.free_energy_ev = state.free_energy;
  }
  if (state.fermi_ev.has_value()) {
    result.fermi_energy_ev = state.fermi_ev;
  }
  result.converged = result.total_energy_ev.has_value() && !state.scf_failed;

  if (!state.forces.empty()) {
    result.forces_ev_a = state.forces;
  }
  if (state.stress_rows.size() == 3) {
    StressTensor tensor;
    for (size_t row = 0; row < 3; ++row) {
      tensor.gpa.at(row) = state.stress_rows[row];
    }
    result.stress = tensor;
  }
  if (!state.mulliken_charges.empty()) {
    result.mulliken_charges = state.mulliken_charges;
  }
  if (!state.mulliken_spins.empty()) {
    result.magnetic_moments = state.mulliken_spins;
  }
  if (!state.hirshfeld_charges.empty()) {
    result.hirshfeld_charges = state.hirshfeld_charges;
  }

  if (!state.current_scf.empty() || result.total_energy_ev.has_value()) {
    IonicStep step;
    step.step = static_cast<int>(result.ionic_history.size()) + 1;
    step.total_energy_ev = result.total_energy_ev.value_or(0.0);
    step.free_energy_ev = result.free_energy_ev.value_or(step.total_energy_ev);
    step.max_force_ev_a = result.maxForceMagnitude();
    if (result.stress.has_value()) {
      step.pressure_gpa = result.stress->pressureGPa();
    }
    step.scf_steps = state.current_scf;
    result.ionic_history.push_back(std::move(step));
  }

  if (state.lattice_rows.size() == 3 && !state.species.empty()) {
    const math::Vector3<real_t> vec_a{static_cast<real_t>(state.lattice_rows[0][0]),
                                      static_cast<real_t>(state.lattice_rows[0][1]),
                                      static_cast<real_t>(state.lattice_rows[0][2])};
    const math::Vector3<real_t> vec_b{static_cast<real_t>(state.lattice_rows[1][0]),
                                      static_cast<real_t>(state.lattice_rows[1][1]),
                                      static_cast<real_t>(state.lattice_rows[1][2])};
    const math::Vector3<real_t> vec_c{static_cast<real_t>(state.lattice_rows[2][0]),
                                      static_cast<real_t>(state.lattice_rows[2][1]),
                                      static_cast<real_t>(state.lattice_rows[2][2])};
    core::Cell cell(vec_a, vec_b, vec_c);
    for (size_t i = 0; i < state.species.size(); ++i) {
      const math::Vector3<real_t> frac{static_cast<real_t>(state.frac_coords[i][0]),
                                       static_cast<real_t>(state.frac_coords[i][1]),
                                       static_cast<real_t>(state.frac_coords[i][2])};
      cell.addAtom(state.species[i], cell.latticeVectors() * frac);
    }
    if (result.total_energy_ev.has_value()) {
      cell.setEnergy(static_cast<real_t>(*result.total_energy_ev));
    }
    if (!result.trajectory.has_value()) {
      result.trajectory = core::Trajectory();
    }
    result.trajectory->addFrame(cell);
  }
}

} // namespace

bool CastepOutputParser::canParse(const std::filesystem::path &path) const {
  return correlation::utils::lowerExtension(path) == ".castep";
}

std::expected<void, std::string> CastepOutputParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &result) const {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepOutputParser: cannot open file: " + path.string());
  }

  ParseState state;
  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.contains("<-- SCF")) {
      parseScfLine(clean, state);
      continue;
    }

    if (state.section != Section::None) {
      dispatchActiveSection(clean, state);
    }
    detectSectionStart(clean, state);
    parseHeaderAndScalars(clean, state, result);
  }

  if (!state.final_energy.has_value() && !state.corrected_energy.has_value() &&
      state.species.empty()) {
    return std::unexpected("CastepOutputParser: no recognizable CASTEP data in " + path.string());
  }

  finalizeResult(state, result);
  return {};
}

} // namespace correlation::results::parsers
