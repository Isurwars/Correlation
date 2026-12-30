/**
 * @file VaspOutcarParser.cpp
 * @brief Implementation of VASP OUTCAR result parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspOutcarParser.hpp"

#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <complex>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double K_KBAR_TO_GPA = 0.1;

[[nodiscard]] std::string toUpperCopy(std::string text) {
  std::ranges::transform(text, text.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return text;
}

[[nodiscard]] bool parseStressLine(std::string_view line, StressTensor &stress) {
  std::vector<std::string_view> toks;
  detail::splitTokens(line, toks);
  if (toks.size() < 8U) {
    return false;
  }
  std::array<double, 6> vals{};
  for (size_t idx = 0U; idx < 6U; ++idx) {
    const auto parsed = detail::parseDouble(toks[2U + idx]);
    if (!parsed.has_value()) {
      return false;
    }
    vals.at(idx) = *parsed * K_KBAR_TO_GPA;
  }
  stress.gpa[0] = {vals[0], vals[3], vals[5]};
  stress.gpa[1] = {vals[3], vals[1], vals[4]};
  stress.gpa[2] = {vals[5], vals[4], vals[2]};
  return true;
}

[[nodiscard]] bool parsePositionsForcesBlock(detail::LineScanner &scanner,
                                             std::vector<math::Vector3<double>> &forces) {
  std::string_view line;
  if (!scanner.nextLine(line)) {
    return false;
  }
  forces.clear();
  std::vector<std::string_view> toks;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.empty() || trimmed.starts_with("---")) {
      break;
    }
    detail::splitTokens(trimmed, toks);
    if (toks.size() < 6U) {
      break;
    }
    const auto frc_x = detail::parseDouble(toks[3]);
    const auto frc_y = detail::parseDouble(toks[4]);
    const auto frc_z = detail::parseDouble(toks[5]);
    if (!frc_x.has_value() || !frc_y.has_value() || !frc_z.has_value()) {
      break;
    }
    forces.emplace_back(*frc_x, *frc_y, *frc_z);
  }
  return !forces.empty();
}

void parseMagnetizationBlock(detail::LineScanner &scanner, std::vector<double> &magmoms) {
  std::string_view line;
  std::vector<std::string_view> toks;
  bool in_table = false;
  std::vector<double> parsed;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.starts_with("---")) {
      if (in_table) {
        break;
      }
      in_table = true;
      continue;
    }
    if (!in_table) {
      if (trimmed.empty() || trimmed.starts_with("# of ion")) {
        continue;
      }
      break;
    }
    if (trimmed.empty() || trimmed.starts_with("tot")) {
      break;
    }
    detail::splitTokens(trimmed, toks);
    if (toks.size() < 2U || !detail::parseInt(toks[0]).has_value()) {
      break;
    }
    if (const auto tot_m = detail::parseDouble(toks.back())) {
      parsed.push_back(*tot_m);
    }
  }
  if (!parsed.empty()) {
    magmoms = std::move(parsed);
  }
}

[[nodiscard]] bool parseRow3(std::string_view line, std::array<double, 3> &row) {
  std::vector<std::string_view> toks;
  detail::splitTokens(detail::trimView(line), toks);
  if (toks.size() < 3U) {
    return false;
  }
  for (size_t col = 0U; col < 3U; ++col) {
    const auto val = detail::parseDouble(toks[col]);
    if (!val.has_value()) {
      return false;
    }
    row.at(col) = *val;
  }
  return true;
}

[[nodiscard]] std::optional<std::array<std::array<double, 3>, 3>>
parseTensor3x3Block(detail::LineScanner &scanner) {
  std::string_view line;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.empty() || trimmed.starts_with("---")) {
      continue;
    }
    std::array<std::array<double, 3>, 3> mat{};
    if (!parseRow3(trimmed, mat[0])) {
      return std::nullopt;
    }
    for (size_t row = 1U; row < 3U; ++row) {
      if (!scanner.nextLine(line) || !parseRow3(line, mat.at(row))) {
        return std::nullopt;
      }
    }
    return mat;
  }
  return std::nullopt;
}

void parseBornChargesBlock(detail::LineScanner &scanner,
                           std::vector<std::array<std::array<double, 3>, 3>> &born) {
  std::string_view line;
  std::vector<std::string_view> toks;
  born.clear();
  bool seen_dash = false;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.starts_with("---")) {
      if (seen_dash) {
        break;
      }
      seen_dash = true;
      continue;
    }
    if (!trimmed.starts_with("ion")) {
      continue;
    }
    std::array<std::array<double, 3>, 3> tensor{};
    bool valid = true;
    for (size_t row = 0U; row < 3U; ++row) {
      if (!scanner.nextLine(line)) {
        valid = false;
        break;
      }
      detail::splitTokens(detail::trimView(line), toks);
      if (toks.size() < 4U) {
        valid = false;
        break;
      }
      for (size_t col = 0U; col < 3U; ++col) {
        const auto val = detail::parseDouble(toks[1U + col]);
        if (!val.has_value()) {
          valid = false;
          break;
        }
        tensor.at(row).at(col) = *val;
      }
    }
    if (valid) {
      born.push_back(tensor);
    }
  }
}

[[nodiscard]] bool parseModeHeaderLine(std::string_view trimmed, PhononMode &mode) {
  const bool is_imag = trimmed.contains("f/i=");
  const size_t eq_pos = trimmed.find('=');
  if (eq_pos == std::string_view::npos) {
    return false;
  }
  std::vector<std::string_view> toks;
  detail::splitTokens(trimmed.substr(eq_pos + 1U), toks);
  if (toks.size() < 6U) {
    return false;
  }
  const auto thz = detail::parseDouble(toks[0]);
  const auto cm1 = detail::parseDouble(toks[4]);
  if (!thz.has_value() || !cm1.has_value()) {
    return false;
  }
  const double sign = is_imag ? -1.0 : 1.0;
  mode.frequency_thz = sign * (*thz);
  mode.frequency_cm1 = sign * (*cm1);
  return true;
}

void parseModeEigenvectors(detail::LineScanner &scanner, PhononMode &mode) {
  std::string_view line;
  std::vector<std::string_view> toks;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.empty()) {
      return;
    }
    if (trimmed.starts_with('X') && trimmed.contains("dx")) {
      continue;
    }
    detail::splitTokens(trimmed, toks);
    if (toks.size() < 6U) {
      return;
    }
    const auto disp_x = detail::parseDouble(toks[3]);
    const auto disp_y = detail::parseDouble(toks[4]);
    const auto disp_z = detail::parseDouble(toks[5]);
    if (!disp_x.has_value() || !disp_y.has_value() || !disp_z.has_value()) {
      return;
    }
    mode.eigenvectors.push_back({std::complex<double>(*disp_x, 0.0),
                                 std::complex<double>(*disp_y, 0.0),
                                 std::complex<double>(*disp_z, 0.0)});
  }
}

void parseGammaPhononsBlock(detail::LineScanner &scanner, PhononData &phonons) {
  std::string_view line;
  std::vector<PhononMode> modes;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.contains("Eigenvectors after division") || trimmed.contains("General timing")) {
      break;
    }
    if (trimmed.contains("THz") && trimmed.contains("cm-1")) {
      PhononMode mode{};
      if (parseModeHeaderLine(trimmed, mode)) {
        parseModeEigenvectors(scanner, mode);
        modes.push_back(std::move(mode));
      }
    }
  }
  if (!modes.empty()) {
    phonons.num_atoms = static_cast<int>(modes.front().eigenvectors.size());
    phonons.qpoints = {{0.0, 0.0, 0.0}};
    phonons.qpoint_weights = {1.0};
    phonons.modes_by_qpoint = {std::move(modes)};
  }
}

struct OutcarParseState {
  std::string version;
  bool converged{false};
  std::optional<double> efermi;
  std::optional<double> last_free_e;
  std::optional<double> last_sigma0_e;
  std::optional<StressTensor> last_stress;
  std::vector<math::Vector3<double>> last_forces;
  std::vector<double> last_magmoms;
  std::vector<IonicStep> steps;
  std::optional<DielectricData> dielectric;
  std::optional<PhononData> phonons;
};

void parseEnergyBlock(detail::LineScanner &scanner, OutcarParseState &state) {
  std::string_view line;
  double free_e = 0.0;
  double sigma0_e = 0.0;
  bool has_free = false;
  bool has_sigma0 = false;

  for (int idx = 0; idx < 6 && scanner.nextLine(line); ++idx) {
    const std::string_view trimmed = detail::trimView(line);
    if (trimmed.contains("free  energy   TOTEN")) {
      const size_t eq_pos = trimmed.find('=');
      if (eq_pos != std::string_view::npos) {
        std::string_view rest = trimmed.substr(eq_pos + 1U);
        if (auto val = detail::parseDouble(detail::nextToken(rest))) {
          free_e = *val;
          has_free = true;
        }
      }
    } else if (trimmed.contains("energy(sigma->0)")) {
      const size_t pos = trimmed.find("energy(sigma->0)");
      const size_t eq_pos = trimmed.find('=', pos);
      if (eq_pos != std::string_view::npos) {
        std::string_view rest = trimmed.substr(eq_pos + 1U);
        if (auto val = detail::parseDouble(detail::nextToken(rest))) {
          sigma0_e = *val;
          has_sigma0 = true;
          break;
        }
      }
    }
  }

  if (!has_free && !has_sigma0) {
    return;
  }
  state.last_free_e = has_free ? free_e : sigma0_e;
  state.last_sigma0_e = has_sigma0 ? sigma0_e : free_e;

  IonicStep step{};
  step.step = static_cast<int>(state.steps.size() + 1U);
  step.free_energy_ev = *state.last_free_e;
  step.total_energy_ev = *state.last_sigma0_e;
  if (state.last_stress.has_value()) {
    step.pressure_gpa = state.last_stress->pressureGPa();
  }
  double max_f = 0.0;
  for (const auto &frc : state.last_forces) {
    max_f = std::max(max_f, std::sqrt(frc.x() * frc.x() + frc.y() * frc.y() + frc.z() * frc.z()));
  }
  step.max_force_ev_a = max_f;
  state.steps.push_back(std::move(step));
}

bool processOutcarResponseLine(std::string_view trimmed, detail::LineScanner &scanner,
                               OutcarParseState &state) {
  if (trimmed.contains("MACROSCOPIC STATIC DIELECTRIC TENSOR IONIC")) {
    if (auto mat = parseTensor3x3Block(scanner)) {
      state.dielectric.emplace(state.dielectric.value_or(DielectricData{})).epsilon_ionic = *mat;
    }
    return true;
  }
  if (trimmed.contains("MACROSCOPIC STATIC DIELECTRIC TENSOR (")) {
    if (auto mat = parseTensor3x3Block(scanner)) {
      state.dielectric.emplace(state.dielectric.value_or(DielectricData{})).epsilon_electronic =
          *mat;
    }
    return true;
  }
  if (trimmed.contains("BORN EFFECTIVE CHARGES")) {
    if (!state.dielectric.has_value()) {
      state.dielectric = DielectricData{};
    }
    parseBornChargesBlock(scanner, state.dielectric->born_charges);
    return true;
  }
  if (trimmed.contains("Eigenvectors and eigenvalues of the dynamical matrix")) {
    PhononData phonons{};
    parseGammaPhononsBlock(scanner, phonons);
    if (!phonons.modes_by_qpoint.empty()) {
      state.phonons = std::move(phonons);
    }
    return true;
  }
  return false;
}

void processOutcarLine(std::string_view trimmed, detail::LineScanner &scanner,
                       OutcarParseState &state) {
  if (state.version.empty() && trimmed.starts_with("vasp.")) {
    std::string_view cursor = trimmed;
    state.version = std::string(detail::nextToken(cursor));
    return;
  }
  if (trimmed.starts_with("E-fermi :")) {
    std::string_view rest = trimmed.substr(9U);
    if (const auto efermi = detail::parseDouble(detail::nextToken(rest))) {
      state.efermi = efermi;
    }
    return;
  }
  if (trimmed.starts_with("in kB ")) {
    StressTensor stress{};
    if (parseStressLine(trimmed, stress)) {
      state.last_stress = stress;
    }
    return;
  }
  if (trimmed.starts_with("POSITION") && trimmed.contains("TOTAL-FORCE")) {
    (void)parsePositionsForcesBlock(scanner, state.last_forces);
    return;
  }
  if (trimmed == "magnetization (x)") {
    parseMagnetizationBlock(scanner, state.last_magmoms);
    return;
  }
  if (trimmed.contains("FREE ENERGIE OF THE ION-ELECTRON SYSTEM")) {
    parseEnergyBlock(scanner, state);
    return;
  }
  if (processOutcarResponseLine(trimmed, scanner, state)) {
    return;
  }
  if (trimmed.contains("General timing and accounting")) {
    state.converged = true;
  }
}

void mergeDielectric(DielectricData &diel, CalculationResult &target) {
  if (target.dielectric.has_value()) {
    return;
  }
  if (diel.epsilon_electronic.has_value() && diel.epsilon_ionic.has_value()) {
    std::array<std::array<double, 3>, 3> total{};
    for (size_t row = 0U; row < 3U; ++row) {
      for (size_t col = 0U; col < 3U; ++col) {
        total.at(row).at(col) =
            diel.epsilon_electronic->at(row).at(col) + diel.epsilon_ionic->at(row).at(col);
      }
    }
    diel.epsilon_static = total;
  } else if (diel.epsilon_electronic.has_value()) {
    diel.epsilon_static = diel.epsilon_electronic;
  }
  target.dielectric = std::move(diel);
}

void mergeIntoTarget(OutcarParseState &state, CalculationResult &target) {
  if (target.origin == CodeOrigin::Unknown) {
    target.origin = CodeOrigin::VASP;
  }
  if (target.code_version.empty() && !state.version.empty()) {
    target.code_version = std::move(state.version);
  }
  target.converged = target.converged || state.converged;
  if (!target.total_energy_ev.has_value()) {
    target.total_energy_ev = state.last_sigma0_e;
  }
  if (!target.free_energy_ev.has_value()) {
    target.free_energy_ev = state.last_free_e;
  }
  if (!target.fermi_energy_ev.has_value()) {
    target.fermi_energy_ev = state.efermi;
  }
  if (!target.stress.has_value()) {
    target.stress = state.last_stress;
  }
  if (target.forces_ev_a.empty()) {
    target.forces_ev_a = std::move(state.last_forces);
  }
  if (target.magnetic_moments.empty()) {
    target.magnetic_moments = std::move(state.last_magmoms);
  }
  if (target.ionic_history.empty()) {
    target.ionic_history = std::move(state.steps);
  }
  if (state.dielectric.has_value()) {
    mergeDielectric(*state.dielectric, target);
  }
  if (!target.phonons.has_value()) {
    target.phonons = std::move(state.phonons);
  }
}

} // namespace

bool VaspOutcarParser::canParse(const std::filesystem::path &path) const {
  const std::string upper = toUpperCopy(path.filename().string());
  return upper == "OUTCAR" || upper.ends_with(".OUTCAR") || upper.starts_with("OUTCAR.");
}

std::expected<void, std::string> VaspOutcarParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &target) const {
  try {
    detail::LineScanner scanner(path);
    OutcarParseState state{};
    std::string_view raw_line;
    while (scanner.nextLine(raw_line)) {
      const std::string_view trimmed = detail::trimView(raw_line);
      if (!trimmed.empty()) {
        processOutcarLine(trimmed, scanner, state);
      }
    }
    if (state.steps.empty() && !state.dielectric.has_value() && !state.phonons.has_value()) {
      return std::unexpected("VaspOutcarParser: no VASP OUTCAR data found in " + path.string());
    }
    mergeIntoTarget(state, target);
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("VaspOutcarParser: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
