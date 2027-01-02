/**
 * @file VasprunParser.cpp
 * @brief Streaming line-oriented XML parser for VASP `vasprun.xml` files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VasprunParser.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::results::parsers {

namespace {

constexpr double KBAR_TO_GPA = 0.1;

[[nodiscard]] std::string toLowerCopy(std::string text) {
  std::ranges::transform(text, text.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::tolower(chr)); });
  return text;
}

[[nodiscard]] std::string extractTagContent(std::string_view line, std::string_view open_prefix,
                                            std::string_view close_tag) {
  const size_t start_pos = line.find(open_prefix);
  if (start_pos == std::string_view::npos) {
    return {};
  }
  const size_t gt_pos = line.find('>', start_pos);
  if (gt_pos == std::string_view::npos) {
    return {};
  }
  const size_t end_pos = line.find(close_tag, gt_pos + 1U);
  if (end_pos == std::string_view::npos) {
    return {};
  }
  return std::string(line.substr(gt_pos + 1U, end_pos - gt_pos - 1U));
}

[[nodiscard]] std::vector<double> parseDoubles(const std::string &text) {
  std::istringstream iss(text);
  std::vector<double> vals;
  double num = 0.0;
  while (iss >> num) {
    vals.push_back(num);
  }
  return vals;
}

struct VasprunParseState {
  bool in_kpoints{false};
  bool in_kpointlist{false};
  bool in_weights{false};
  bool in_calculation{false};
  bool in_forces{false};
  bool in_stress{false};
  bool in_eigenvalues{false};
  int current_spin{-1};
  int current_kpoint{-1};

  std::vector<std::array<double, 3>> kpoints;
  std::vector<double> weights;

  // Current ionic step accumulators
  double step_energy_ev{0.0};
  bool has_step_energy{false};
  std::vector<math::Vector3<double>> step_forces;
  std::vector<std::array<double, 3>> step_stress_rows;

  // Eigenvalues: [spin][kpoint] -> list of (energy, occ)
  std::vector<std::vector<std::vector<std::pair<double, double>>>> eig_tree;
};

void finalizeIonicStep(VasprunParseState &state, CalculationResult &target) {
  if (!state.has_step_energy) {
    return;
  }
  IonicStep step;
  step.step = static_cast<int>(target.ionic_history.size()) + 1;
  step.total_energy_ev = state.step_energy_ev;

  double max_force = 0.0;
  for (const auto &frc : state.step_forces) {
    const double mag = std::sqrt(frc.x() * frc.x() + frc.y() * frc.y() + frc.z() * frc.z());
    max_force = std::max(max_force, mag);
  }
  if (!state.step_forces.empty()) {
    step.max_force_ev_a = max_force;
    target.forces_ev_a = state.step_forces;
  }

  if (state.step_stress_rows.size() == 3U) {
    StressTensor tensor;
    for (size_t row = 0U; row < 3U; ++row) {
      for (size_t col = 0U; col < 3U; ++col) {
        tensor.gpa.at(row).at(col) = state.step_stress_rows.at(row).at(col) * KBAR_TO_GPA;
      }
    }
    target.stress = tensor;
  }

  target.total_energy_ev = state.step_energy_ev;
  target.ionic_history.push_back(step);
  target.converged = true;

  state.has_step_energy = false;
  state.step_forces.clear();
  state.step_stress_rows.clear();
}

void processKpointsLine(std::string_view line, VasprunParseState &state) {
  if (line.contains("name=\"kpointlist\"")) {
    state.in_kpointlist = true;
    return;
  }
  if (line.contains("name=\"weights\"")) {
    state.in_weights = true;
    return;
  }
  if (line.contains("</varray>")) {
    state.in_kpointlist = false;
    state.in_weights = false;
    return;
  }
  if (line.contains("<v>")) {
    const auto vals = parseDoubles(extractTagContent(line, "<v", "</v>"));
    if (state.in_kpointlist && vals.size() >= 3U) {
      state.kpoints.push_back({vals[0], vals[1], vals[2]});
    } else if (state.in_weights && !vals.empty()) {
      state.weights.push_back(vals[0]);
    }
  }
}

void processEigenvaluesLine(std::string_view line, VasprunParseState &state) {
  if (line.contains("comment=\"spin ")) {
    state.current_spin += 1;
    state.current_kpoint = -1;
    state.eig_tree.emplace_back();
    return;
  }
  if (line.contains("comment=\"kpoint ")) {
    if (state.current_spin >= 0) {
      state.current_kpoint += 1;
      state.eig_tree[static_cast<size_t>(state.current_spin)].emplace_back();
    }
    return;
  }
  if (line.contains("<r>") && state.current_spin >= 0 && state.current_kpoint >= 0) {
    const auto vals = parseDoubles(extractTagContent(line, "<r", "</r>"));
    if (vals.size() >= 2U) {
      state.eig_tree[static_cast<size_t>(state.current_spin)]
                    [static_cast<size_t>(state.current_kpoint)]
                        .emplace_back(vals[0], vals[1]);
    }
  }
}

void processCalculationLine(std::string_view line, VasprunParseState &state,
                            CalculationResult &target) {
  if (line.contains("name=\"efermi\"")) {
    const auto vals = parseDoubles(extractTagContent(line, "<i", "</i>"));
    if (!vals.empty()) {
      target.fermi_energy_ev = vals[0];
    }
    return;
  }
  if (line.contains("name=\"e_0_energy\"") || line.contains("name=\"e_fr_energy\"")) {
    const auto vals = parseDoubles(extractTagContent(line, "<i", "</i>"));
    if (!vals.empty()) {
      state.step_energy_ev = vals[0];
      state.has_step_energy = true;
    }
    return;
  }
  if (line.contains("name=\"forces\"")) {
    state.in_forces = true;
    state.step_forces.clear();
    return;
  }
  if (line.contains("name=\"stress\"")) {
    state.in_stress = true;
    state.step_stress_rows.clear();
    return;
  }
  if (line.contains("</varray>")) {
    state.in_forces = false;
    state.in_stress = false;
    return;
  }
  if (line.contains("<v>")) {
    const auto vals = parseDoubles(extractTagContent(line, "<v", "</v>"));
    if (state.in_forces && vals.size() >= 3U) {
      state.step_forces.emplace_back(vals[0], vals[1], vals[2]);
    } else if (state.in_stress && vals.size() >= 3U) {
      state.step_stress_rows.push_back({vals[0], vals[1], vals[2]});
    }
  }
}

void populateBands(const VasprunParseState &state, CalculationResult &target) {
  if (state.eig_tree.empty() || state.eig_tree.front().empty()) {
    return;
  }
  constexpr size_t MAX_SPINS = 4U;
  constexpr size_t MAX_BAND_ENTRIES = 16ULL * 1024ULL * 1024ULL;
  if (state.eig_tree.size() > MAX_SPINS) {
    return;
  }
  const size_t nspins_u = state.eig_tree.size();
  const size_t nkpts_u = state.eig_tree.front().size();
  const size_t nbands_u = state.eig_tree.front().front().size();
  if (nkpts_u == 0U || nbands_u == 0U || nkpts_u > MAX_BAND_ENTRIES ||
      nbands_u > MAX_BAND_ENTRIES / nkpts_u ||
      nspins_u > MAX_BAND_ENTRIES / (nkpts_u * nbands_u)) {
    return;
  }
  const int nspins = static_cast<int>(nspins_u);
  const int nkpts = static_cast<int>(nkpts_u);
  const int nbands = static_cast<int>(nbands_u);

  ElectronicBands bands;
  bands.num_spins = nspins;
  bands.num_kpoints = nkpts;
  bands.num_bands = nbands;
  bands.fermi_energy_ev = target.fermi_energy_ev.value_or(0.0);
  bands.kpoints = state.kpoints;
  bands.kpoint_weights = state.weights;
  if (bands.kpoints.size() != static_cast<size_t>(nkpts)) {
    bands.kpoints.resize(static_cast<size_t>(nkpts), {0.0, 0.0, 0.0});
  }
  if (bands.kpoint_weights.size() != static_cast<size_t>(nkpts)) {
    bands.kpoint_weights.assign(static_cast<size_t>(nkpts), 1.0 / static_cast<double>(nkpts));
  }

  const size_t total = static_cast<size_t>(nspins) * static_cast<size_t>(nkpts) *
                       static_cast<size_t>(nbands);
  bands.eigenvalues_ev.assign(total, 0.0);
  bands.occupations.assign(total, 0.0);

  for (int spin = 0; spin < nspins; ++spin) {
    const auto &spin_vec = state.eig_tree[static_cast<size_t>(spin)];
    for (int kpt = 0; kpt < nkpts && static_cast<size_t>(kpt) < spin_vec.size(); ++kpt) {
      const auto &kpt_vec = spin_vec[static_cast<size_t>(kpt)];
      for (int band = 0; band < nbands && static_cast<size_t>(band) < kpt_vec.size(); ++band) {
        const size_t flat =
            (static_cast<size_t>(spin) * static_cast<size_t>(nkpts) + static_cast<size_t>(kpt)) *
                static_cast<size_t>(nbands) +
            static_cast<size_t>(band);
        bands.eigenvalues_ev[flat] = kpt_vec[static_cast<size_t>(band)].first;
        bands.occupations[flat] = kpt_vec[static_cast<size_t>(band)].second;
      }
    }
  }
  target.bands = std::move(bands);
}

} // namespace

bool VasprunParser::canParse(const std::filesystem::path &path) const {
  const std::string fname = toLowerCopy(path.filename().string());
  return fname == "vasprun.xml" || fname.ends_with(".vasprun.xml");
}

std::expected<void, std::string> VasprunParser::parseInto(const std::filesystem::path &path,
                                                          CalculationResult &target) const {
  std::ifstream ifs(path);
  if (!ifs.is_open()) {
    return std::unexpected("VasprunParser: cannot open file: " + path.string());
  }

  target.origin = CodeOrigin::VASP;
  if (target.source_path.empty()) {
    target.source_path = path.string();
  }

  VasprunParseState state;
  std::string line;
  while (std::getline(ifs, line)) {
    if (line.contains("<kpoints>")) {
      state.in_kpoints = true;
    } else if (line.contains("</kpoints>")) {
      state.in_kpoints = false;
    } else if (line.contains("<calculation>")) {
      state.in_calculation = true;
    } else if (line.contains("</calculation>")) {
      finalizeIonicStep(state, target);
      state.in_calculation = false;
    } else if (line.contains("<eigenvalues>")) {
      state.in_eigenvalues = true;
      state.eig_tree.clear();
      state.current_spin = -1;
      state.current_kpoint = -1;
    } else if (line.contains("</eigenvalues>")) {
      state.in_eigenvalues = false;
    } else if (state.in_kpoints) {
      processKpointsLine(line, state);
    } else if (state.in_eigenvalues) {
      processEigenvaluesLine(line, state);
    } else if (state.in_calculation) {
      processCalculationLine(line, state, target);
    }
  }

  populateBands(state, target);
  if (!target.total_energy_ev.has_value() && !target.bands.has_value()) {
    return std::unexpected("VasprunParser: no VASP calculation or eigenvalue data found.");
  }
  return {};
}

} // namespace correlation::results::parsers
