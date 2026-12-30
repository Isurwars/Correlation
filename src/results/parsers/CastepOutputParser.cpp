/**
 * @file CastepOutputParser.cpp
 * @brief Implementation of CASTEP `.castep` output file parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepOutputParser.hpp"
#include "utils/NumberParse.hpp"

#include <algorithm>
#include <array>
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

[[nodiscard]] std::optional<double> parseDoubleToken(const std::string &tok) {
  return correlation::utils::parseDouble(tok);
}

[[nodiscard]] std::optional<int> parseIntToken(const std::string &tok) {
  int val = 0;
  const char *begin = tok.data();
  const char *end = begin + tok.size();
  const auto [ptr, ec] = std::from_chars(begin, end, val);
  if (ec == std::errc{} && ptr == end) {
    return val;
  }
  return std::nullopt;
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

void parseScfLine(std::string_view clean, ParseState &st) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 4 || tokens[0] == "Initial" || tokens[0] == "SCF" ||
      tokens[0].find("---") != std::string::npos) {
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
    if (const auto ef = parseDoubleToken(tokens[2])) {
      step.fermi_energy_ev = *ef;
    }
    if (const auto de = parseDoubleToken(tokens[3])) {
      step.delta_energy_ev = *de;
    }
  }
  st.current_scf.push_back(step);
}

void parseLatticeLine(std::string_view clean, ParseState &st) {
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() >= 3 && st.lattice_rows.size() < 3) {
    const auto x = parseDoubleToken(tokens[0]);
    const auto y = parseDoubleToken(tokens[1]);
    const auto z = parseDoubleToken(tokens[2]);
    if (x && y && z) {
      st.lattice_rows.push_back({*x, *y, *z});
      if (st.lattice_rows.size() == 3) {
        st.section = Section::None;
      }
      return;
    }
  }
  if (!clean.empty()) {
    st.section = Section::None;
  }
}

void parsePositionLine(std::string_view clean, ParseState &st) {
  if (clean.find("x---") != std::string_view::npos ||
      clean.find("Element") != std::string_view::npos) {
    return;
  }
  if (clean.find("xxxxxxxx") != std::string_view::npos ||
      clean.find("No user defined") != std::string_view::npos) {
    st.section = Section::None;
    return;
  }
  std::string stripped(clean);
  std::ranges::replace(stripped, 'x', ' ');
  const auto tokens = splitWhitespace(stripped);
  if (tokens.size() >= 5) {
    const auto u = parseDoubleToken(tokens[2]);
    const auto v = parseDoubleToken(tokens[3]);
    const auto w = parseDoubleToken(tokens[4]);
    if (u && v && w) {
      st.species.push_back(tokens[0]);
      st.frac_coords.push_back({*u, *v, *w});
    }
  }
}

void parseForceLine(std::string_view clean, ParseState &st) {
  if (clean.find("---") != std::string_view::npos ||
      clean.find("x  y  z") != std::string_view::npos) {
    return;
  }
  if (clean.find('*') == std::string_view::npos) {
    st.section = Section::None;
    return;
  }
  std::string stripped(clean);
  std::ranges::replace(stripped, '*', ' ');
  const auto tokens = splitWhitespace(stripped);
  if (tokens.size() >= 5) {
    const size_t n = tokens.size();
    const auto fx = parseDoubleToken(tokens[n - 3]);
    const auto fy = parseDoubleToken(tokens[n - 2]);
    const auto fz = parseDoubleToken(tokens[n - 1]);
    if (fx && fy && fz) {
      st.forces.emplace_back(*fx, *fy, *fz);
    }
  }
}

void parseStressLine(std::string_view clean, ParseState &st) {
  if (clean.find("Pressure:") != std::string_view::npos || st.stress_rows.size() == 3) {
    st.section = Section::None;
    return;
  }
  if (clean.find("---") != std::string_view::npos) {
    return;
  }
  if (clean.find('*') == std::string_view::npos) {
    st.section = Section::None;
    return;
  }
  std::string stripped(clean);
  std::ranges::replace(stripped, '*', ' ');
  const auto tokens = splitWhitespace(stripped);
  if (tokens.size() == 4 && (tokens[0] == "x" || tokens[0] == "y" || tokens[0] == "z")) {
    const auto s0 = parseDoubleToken(tokens[1]);
    const auto s1 = parseDoubleToken(tokens[2]);
    const auto s2 = parseDoubleToken(tokens[3]);
    if (s0 && s1 && s2) {
      st.stress_rows.push_back({*s0, *s1, *s2});
    }
  }
}

void parseMullikenLine(std::string_view clean, ParseState &st) {
  if (clean.empty() || clean.find("======") != std::string_view::npos) {
    if (!st.mulliken_charges.empty()) {
      st.section = Section::None;
    }
    return;
  }
  if (clean.find("Species") != std::string_view::npos ||
      clean.find("------") != std::string_view::npos) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  if (tokens.size() < 5) {
    if (!st.mulliken_charges.empty()) {
      st.section = Section::None;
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
      st.mulliken_charges.push_back(*chg);
    }
    if (const auto spn = parseDoubleToken(tokens.back())) {
      st.mulliken_spins.push_back(*spn);
    }
  } else if (const auto chg = parseDoubleToken(tokens.back())) {
    st.mulliken_charges.push_back(*chg);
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
  if (clean.find("CASTEP version") != std::string_view::npos) {
    std::string ver(clean);
    std::ranges::replace(ver, '|', ' ');
    result.code_version = trimCopy(ver);
    return;
  }
  const size_t colon = clean.find(':');
  if (colon == std::string_view::npos) {
    return;
  }
  if (clean.find("spin-orbit coupling") != std::string_view::npos) {
    result.metadata["spin_orbit_coupling"] = trimCopy(clean.substr(colon + 1));
  } else if (clean.find("using functional") != std::string_view::npos) {
    result.metadata["xc_functional"] = trimCopy(clean.substr(colon + 1));
  }
}

void parseEnergyScalars(std::string_view clean, ParseState &st) {
  if (clean.find("Total energy corrected for finite basis set") != std::string_view::npos) {
    if (const auto val = extractNumberAfterEquals(clean)) {
      st.corrected_energy = val;
    }
  } else if (clean.find("Final free energy (E-TS)") != std::string_view::npos) {
    if (const auto val = extractNumberAfterEquals(clean)) {
      st.free_energy = val;
    }
  } else if (clean.find("Final energy, E") != std::string_view::npos) {
    if (const auto val = extractNumberAfterEquals(clean)) {
      st.final_energy = val;
    }
  } else if (clean.find("SCF failed to converge") != std::string_view::npos) {
    st.scf_failed = true;
  }
}

void parseFermiScalar(std::string_view clean, ParseState &st) {
  if (clean.find("Fermi energy") == std::string_view::npos ||
      clean.find("eV") == std::string_view::npos ||
      clean.find("tolerance") != std::string_view::npos) {
    return;
  }
  const auto tokens = splitWhitespace(clean);
  for (size_t i = 0; i + 1 < tokens.size(); ++i) {
    if (tokens[i + 1] == "eV") {
      if (const auto val = parseDoubleToken(tokens[i])) {
        st.fermi_ev = val;
      }
    }
  }
}

void parseHeaderAndScalars(std::string_view clean, ParseState &st, CalculationResult &result) {
  parseMetadataScalars(clean, result);
  parseEnergyScalars(clean, st);
  parseFermiScalar(clean, st);
}

void detectSectionStart(std::string_view clean, ParseState &st) {
  if (clean.find("Real Lattice(A)") != std::string_view::npos) {
    st.section = Section::Lattice;
    st.lattice_rows.clear();
  } else if (clean.find("Fractional coordinates of atoms") != std::string_view::npos) {
    st.section = Section::Positions;
    st.species.clear();
    st.frac_coords.clear();
  } else if (clean.find("Cartesian components (eV/A)") != std::string_view::npos) {
    st.section = Section::Forces;
    st.forces.clear();
  } else if (clean.find("Cartesian components (GPa)") != std::string_view::npos) {
    st.section = Section::Stress;
    st.stress_rows.clear();
  } else if (clean.find("Atomic Populations (Mulliken)") != std::string_view::npos) {
    st.section = Section::Mulliken;
    st.mulliken_charges.clear();
    st.mulliken_spins.clear();
  } else if (clean.find("Hirshfeld Analysis") != std::string_view::npos) {
    st.section = Section::Hirshfeld;
    st.hirshfeld_charges.clear();
  }
}

void dispatchActiveSection(std::string_view clean, ParseState &st) {
  switch (st.section) {
  case Section::None:
    return;
  case Section::Lattice:
    parseLatticeLine(clean, st);
    return;
  case Section::Positions:
    parsePositionLine(clean, st);
    return;
  case Section::Forces:
    parseForceLine(clean, st);
    return;
  case Section::Stress:
    parseStressLine(clean, st);
    return;
  case Section::Mulliken:
    parseMullikenLine(clean, st);
    return;
  case Section::Hirshfeld:
    parseHirshfeldLine(clean, st);
    return;
  }
}

void finalizeResult(const ParseState &st, CalculationResult &result) {
  result.origin = CodeOrigin::CASTEP;
  if (st.corrected_energy.has_value()) {
    result.total_energy_ev = st.corrected_energy;
  } else if (st.final_energy.has_value()) {
    result.total_energy_ev = st.final_energy;
  }
  if (st.free_energy.has_value()) {
    result.free_energy_ev = st.free_energy;
  }
  if (st.fermi_ev.has_value()) {
    result.fermi_energy_ev = st.fermi_ev;
  }
  result.converged = result.total_energy_ev.has_value() && !st.scf_failed;

  if (!st.forces.empty()) {
    result.forces_ev_a = st.forces;
  }
  if (st.stress_rows.size() == 3) {
    StressTensor tensor;
    for (size_t r = 0; r < 3; ++r) {
      tensor.gpa[r] = st.stress_rows[r];
    }
    result.stress = tensor;
  }
  if (!st.mulliken_charges.empty()) {
    result.mulliken_charges = st.mulliken_charges;
  }
  if (!st.mulliken_spins.empty()) {
    result.magnetic_moments = st.mulliken_spins;
  }
  if (!st.hirshfeld_charges.empty()) {
    result.hirshfeld_charges = st.hirshfeld_charges;
  }

  if (!st.current_scf.empty() || result.total_energy_ev.has_value()) {
    IonicStep step;
    step.step = static_cast<int>(result.ionic_history.size()) + 1;
    step.total_energy_ev = result.total_energy_ev.value_or(0.0);
    step.free_energy_ev = result.free_energy_ev.value_or(step.total_energy_ev);
    step.max_force_ev_a = result.maxForceMagnitude();
    if (result.stress.has_value()) {
      step.pressure_gpa = result.stress->pressureGPa();
    }
    step.scf_steps = st.current_scf;
    result.ionic_history.push_back(std::move(step));
  }

  if (st.lattice_rows.size() == 3 && !st.species.empty()) {
    const math::Vector3<real_t> vec_a{static_cast<real_t>(st.lattice_rows[0][0]),
                                      static_cast<real_t>(st.lattice_rows[0][1]),
                                      static_cast<real_t>(st.lattice_rows[0][2])};
    const math::Vector3<real_t> vec_b{static_cast<real_t>(st.lattice_rows[1][0]),
                                      static_cast<real_t>(st.lattice_rows[1][1]),
                                      static_cast<real_t>(st.lattice_rows[1][2])};
    const math::Vector3<real_t> vec_c{static_cast<real_t>(st.lattice_rows[2][0]),
                                      static_cast<real_t>(st.lattice_rows[2][1]),
                                      static_cast<real_t>(st.lattice_rows[2][2])};
    core::Cell cell(vec_a, vec_b, vec_c);
    for (size_t i = 0; i < st.species.size(); ++i) {
      const math::Vector3<real_t> frac{static_cast<real_t>(st.frac_coords[i][0]),
                                       static_cast<real_t>(st.frac_coords[i][1]),
                                       static_cast<real_t>(st.frac_coords[i][2])};
      cell.addAtom(st.species[i], cell.latticeVectors() * frac);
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
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char ch) { return static_cast<char>(std::tolower(ch)); });
  return ext == ".castep";
}

std::expected<void, std::string> CastepOutputParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &result) const {
  std::ifstream file(path);
  if (!file.is_open()) {
    return std::unexpected("CastepOutputParser: cannot open file: " + path.string());
  }

  ParseState st;
  std::string line;
  while (std::getline(file, line)) {
    const std::string clean = trimCopy(line);
    if (clean.find("<-- SCF") != std::string::npos) {
      parseScfLine(clean, st);
      continue;
    }

    if (st.section != Section::None) {
      dispatchActiveSection(clean, st);
    }
    detectSectionStart(clean, st);
    parseHeaderAndScalars(clean, st, result);
  }

  if (!st.final_energy.has_value() && !st.corrected_energy.has_value() && st.species.empty()) {
    return std::unexpected("CastepOutputParser: no recognizable CASTEP data in " + path.string());
  }

  finalizeResult(st, result);
  return {};
}

} // namespace correlation::results::parsers
