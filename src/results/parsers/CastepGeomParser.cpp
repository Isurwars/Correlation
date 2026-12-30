/**
 * @file CastepGeomParser.cpp
 * @brief Implementation of CASTEP `.geom` result parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepGeomParser.hpp"

#include "readers/CastepGeomReader.hpp"
#include "results/parsers/detail/LineScanner.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double K_BOHR_TO_ANGSTROM = 0.529177210903;
constexpr double K_HARTREE_TO_EV = 27.211386245988;
constexpr double K_EV_A3_TO_GPA = 160.21766208;
constexpr double K_STRESS_AU_TO_GPA =
    (K_HARTREE_TO_EV / (K_BOHR_TO_ANGSTROM * K_BOHR_TO_ANGSTROM * K_BOHR_TO_ANGSTROM)) *
    K_EV_A3_TO_GPA;
constexpr double K_FORCE_AU_TO_EV_A = K_HARTREE_TO_EV / K_BOHR_TO_ANGSTROM;

struct StepAcc {
  bool active{false};
  double energy_ev{0.0};
  std::vector<std::array<double, 3>> stress_rows;
  std::vector<math::Vector3<double>> forces;
};

void commitStep(StepAcc &acc, std::vector<IonicStep> &history,
                std::optional<StressTensor> &last_stress,
                std::vector<math::Vector3<double>> &last_forces) {
  if (!acc.active) {
    return;
  }
  IonicStep step{};
  step.step = static_cast<int>(history.size() + 1U);
  step.total_energy_ev = acc.energy_ev;
  step.free_energy_ev = acc.energy_ev;
  double max_f = 0.0;
  for (const auto &frc : acc.forces) {
    max_f = std::max(max_f, std::sqrt(frc.x() * frc.x() + frc.y() * frc.y() + frc.z() * frc.z()));
  }
  step.max_force_ev_a = max_f;
  if (acc.stress_rows.size() == 3U) {
    StressTensor tensor{};
    for (size_t row = 0U; row < 3U; ++row) {
      tensor.gpa.at(row) = acc.stress_rows[row];
    }
    step.pressure_gpa = tensor.pressureGPa();
    last_stress = tensor;
  }
  if (!acc.forces.empty()) {
    last_forces = acc.forces;
  }
  history.push_back(std::move(step));
  acc = StepAcc{};
}

void parseGeomResultLine(std::string_view trimmed, StepAcc &acc, std::vector<IonicStep> &history,
                         std::optional<StressTensor> &last_stress,
                         std::vector<math::Vector3<double>> &last_forces) {
  std::vector<std::string_view> toks;
  if (trimmed.contains("<-- c")) {
    commitStep(acc, history, last_stress, last_forces);
    acc.active = true;
    return;
  }
  if (trimmed.contains("<-- E")) {
    std::string_view rest = trimmed;
    if (const auto e_ha = detail::parseDouble(detail::nextToken(rest))) {
      acc.energy_ev = *e_ha * K_HARTREE_TO_EV;
      acc.active = true;
    }
    return;
  }
  if (trimmed.contains("<-- S")) {
    detail::splitTokens(trimmed, toks);
    if (toks.size() < 3U) {
      return;
    }
    const auto str0 = detail::parseDouble(toks[0]);
    const auto str1 = detail::parseDouble(toks[1]);
    const auto str2 = detail::parseDouble(toks[2]);
    if (str0 && str1 && str2) {
      acc.stress_rows.push_back(
          {*str0 * K_STRESS_AU_TO_GPA, *str1 * K_STRESS_AU_TO_GPA, *str2 * K_STRESS_AU_TO_GPA});
    }
    return;
  }
  if (trimmed.contains("<-- F")) {
    detail::splitTokens(trimmed, toks);
    if (toks.size() < 5U) {
      return;
    }
    const auto frc_x = detail::parseDouble(toks[2]);
    const auto frc_y = detail::parseDouble(toks[3]);
    const auto frc_z = detail::parseDouble(toks[4]);
    if (frc_x && frc_y && frc_z) {
      acc.forces.emplace_back(*frc_x * K_FORCE_AU_TO_EV_A, *frc_y * K_FORCE_AU_TO_EV_A,
                              *frc_z * K_FORCE_AU_TO_EV_A);
    }
  }
}

void mergeGeomIntoTarget(const std::filesystem::path &path, std::vector<IonicStep> &history,
                         const std::optional<StressTensor> &last_stress,
                         std::vector<math::Vector3<double>> &last_forces,
                         CalculationResult &target) {
  if (target.origin == CodeOrigin::Unknown) {
    target.origin = CodeOrigin::CASTEP;
  }
  if (target.ionic_history.empty()) {
    target.ionic_history = std::move(history);
  }
  if (!target.total_energy_ev.has_value()) {
    target.total_energy_ev = target.ionic_history.back().total_energy_ev;
  }
  if (!target.free_energy_ev.has_value()) {
    target.free_energy_ev = target.ionic_history.back().free_energy_ev;
  }
  if (!target.stress.has_value() && last_stress.has_value()) {
    target.stress = last_stress;
  }
  if (target.forces_ev_a.empty() && !last_forces.empty()) {
    target.forces_ev_a = std::move(last_forces);
  }
  if (!target.trajectory.has_value()) {
    readers::CastepGeomReader reader;
    target.trajectory = reader.readTrajectory(path.string());
  }
}

} // namespace

bool CastepGeomParser::canParse(const std::filesystem::path &path) const {
  std::string ext = path.extension().string();
  std::ranges::transform(ext, ext.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return ext == ".geom";
}

std::expected<void, std::string> CastepGeomParser::parseInto(const std::filesystem::path &path,
                                                             CalculationResult &target) const {
  try {
    detail::LineScanner scanner(path);
    std::vector<IonicStep> history;
    std::optional<StressTensor> last_stress;
    std::vector<math::Vector3<double>> last_forces;
    StepAcc acc{};

    std::string_view raw_line;
    while (scanner.nextLine(raw_line)) {
      parseGeomResultLine(detail::trimView(raw_line), acc, history, last_stress, last_forces);
    }
    commitStep(acc, history, last_stress, last_forces);

    if (history.empty()) {
      return std::unexpected("CastepGeomParser: no optimization steps found in " + path.string());
    }
    mergeGeomIntoTarget(path, history, last_stress, last_forces, target);
    return {};
  } catch (const std::exception &ex) {
    return std::unexpected(std::string("CastepGeomParser: ") + ex.what());
  }
}

} // namespace correlation::results::parsers
