/**
 * @file VaspOutcarReader.cpp
 * @brief Implementation of VASP OUTCAR trajectory reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "readers/VaspOutcarReader.hpp"

#include "readers/ReaderFactory.hpp"
#include "results/parsers/detail/LineScanner.hpp"

#include <array>
#include <cctype>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::readers {

namespace {

namespace pdetail = correlation::results::parsers::detail;

const bool REGISTERED = ReaderFactory::registerTypeSafe<VaspOutcarReader>("VaspOutcarReader");

[[nodiscard]] std::string extractPotcarSpecies(std::string_view line) {
  std::vector<std::string_view> toks;
  pdetail::splitTokens(line, toks);
  const size_t idx = line.contains("1/r potential") ? 1U : 2U;
  if (toks.size() <= idx) {
    return {};
  }
  std::string_view raw = toks[idx];
  const size_t underscore = raw.find('_');
  if (underscore != std::string_view::npos) {
    raw = raw.substr(0U, underscore);
  }
  std::string sym;
  for (const char chr : raw) {
    if (std::isalpha(static_cast<unsigned char>(chr)) != 0) {
      sym.push_back(chr);
    }
  }
  return sym;
}

[[nodiscard]] std::vector<std::string> buildAtomSymbols(const std::vector<std::string> &potcar_syms,
                                                        const std::vector<int> &counts) {
  const size_t n_species = counts.size();
  std::vector<std::string> unique_syms;
  if (potcar_syms.size() >= n_species * 2U) {
    unique_syms.assign(potcar_syms.begin(),
                       potcar_syms.begin() + static_cast<std::ptrdiff_t>(n_species));
  } else {
    unique_syms = potcar_syms;
  }

  std::vector<std::string> symbols;
  for (size_t sp_idx = 0U; sp_idx < n_species; ++sp_idx) {
    const std::string sym =
        sp_idx < unique_syms.size() ? unique_syms[sp_idx] : ("X" + std::to_string(sp_idx));
    for (int atom_i = 0; atom_i < counts[sp_idx]; ++atom_i) {
      symbols.push_back(sym);
    }
  }
  return symbols;
}

[[nodiscard]] bool parseLatticeBlock(pdetail::LineScanner &scanner,
                                     std::array<math::Vector3<real_t>, 3> &lat) {
  std::string_view line;
  std::vector<std::string_view> toks;
  for (size_t row = 0U; row < 3U; ++row) {
    if (!scanner.nextLine(line)) {
      return false;
    }
    pdetail::splitTokens(pdetail::trimView(line), toks);
    if (toks.size() < 3U) {
      return false;
    }
    const auto vec_x = pdetail::parseDouble(toks[0]);
    const auto vec_y = pdetail::parseDouble(toks[1]);
    const auto vec_z = pdetail::parseDouble(toks[2]);
    if (!vec_x.has_value() || !vec_y.has_value() || !vec_z.has_value()) {
      return false;
    }
    lat.at(row) = {static_cast<real_t>(*vec_x), static_cast<real_t>(*vec_y),
                   static_cast<real_t>(*vec_z)};
  }
  return true;
}

void parsePositionsAndForces(pdetail::LineScanner &scanner,
                             std::vector<math::Vector3<real_t>> &positions,
                             std::vector<math::Vector3<float>> &forces) {
  std::string_view line;
  if (!scanner.nextLine(line)) {
    return;
  }
  positions.clear();
  forces.clear();
  std::vector<std::string_view> toks;
  while (scanner.nextLine(line)) {
    const std::string_view trimmed = pdetail::trimView(line);
    if (trimmed.empty() || trimmed.starts_with("---")) {
      break;
    }
    pdetail::splitTokens(trimmed, toks);
    if (toks.size() < 6U) {
      break;
    }
    const auto pos_x = pdetail::parseDouble(toks[0]);
    const auto pos_y = pdetail::parseDouble(toks[1]);
    const auto pos_z = pdetail::parseDouble(toks[2]);
    const auto frc_x = pdetail::parseDouble(toks[3]);
    const auto frc_y = pdetail::parseDouble(toks[4]);
    const auto frc_z = pdetail::parseDouble(toks[5]);
    if (!pos_x || !pos_y || !pos_z || !frc_x || !frc_y || !frc_z) {
      break;
    }
    positions.emplace_back(static_cast<real_t>(*pos_x), static_cast<real_t>(*pos_y),
                           static_cast<real_t>(*pos_z));
    forces.emplace_back(static_cast<float>(*frc_x), static_cast<float>(*frc_y),
                        static_cast<float>(*frc_z));
  }
}

[[nodiscard]] core::Cell buildFrameCell(const std::array<math::Vector3<real_t>, 3> &lat,
                                        const std::vector<std::string> &symbols,
                                        const std::vector<math::Vector3<real_t>> &positions,
                                        const std::vector<math::Vector3<float>> &forces,
                                        double energy_ev) {
  core::Cell cell(lat[0], lat[1], lat[2]);
  const size_t natoms = positions.size();
  for (size_t idx = 0U; idx < natoms; ++idx) {
    const std::string sym = idx < symbols.size() ? symbols[idx] : "X";
    cell.addAtom(sym, positions[idx]);
  }
  cell.setEnergy(static_cast<real_t>(energy_ev));
  if (forces.size() == natoms && natoms > 0U) {
    auto &col = cell.properties().addColumn("forces", core::PropertyType::Vec3f, natoms,
                                            {"fx", "fy", "fz"}, "eV/A");
    const auto span = col.asFloat32();
    for (size_t idx = 0U; idx < natoms; ++idx) {
      span[idx * 3U + 0U] = forces[idx].x();
      span[idx * 3U + 1U] = forces[idx].y();
      span[idx * 3U + 2U] = forces[idx].z();
    }
  }
  return cell;
}

struct OutcarTrajState {
  std::vector<std::string> potcar_syms;
  std::vector<std::string> symbols;
  std::array<math::Vector3<real_t>, 3> current_lat{};
  bool has_lat{false};
  std::vector<math::Vector3<real_t>> current_pos;
  std::vector<math::Vector3<float>> current_forces;
  std::vector<core::Cell> frames;
};

void parseIonsPerTypeLine(std::string_view trimmed, OutcarTrajState &state) {
  const size_t eq_pos = trimmed.find('=');
  if (eq_pos == std::string_view::npos) {
    return;
  }
  std::vector<std::string_view> toks;
  pdetail::splitTokens(trimmed.substr(eq_pos + 1U), toks);
  std::vector<int> counts;
  for (const auto tok : toks) {
    if (auto cnt = pdetail::parseInt(tok)) {
      counts.push_back(*cnt);
    }
  }
  state.symbols = buildAtomSymbols(state.potcar_syms, counts);
}

void processOutcarTrajLine(std::string_view trimmed, pdetail::LineScanner &scanner,
                           OutcarTrajState &state, const ProgressCallback &progress_callback) {
  if (trimmed.starts_with("POTCAR:")) {
    if (std::string sym = extractPotcarSpecies(trimmed); !sym.empty()) {
      state.potcar_syms.push_back(std::move(sym));
    }
  } else if (trimmed.starts_with("ions per type")) {
    parseIonsPerTypeLine(trimmed, state);
  } else if (trimmed.contains("direct lattice vectors")) {
    state.has_lat = parseLatticeBlock(scanner, state.current_lat);
  } else if (trimmed.starts_with("POSITION") && trimmed.contains("TOTAL-FORCE")) {
    parsePositionsAndForces(scanner, state.current_pos, state.current_forces);
  } else if (trimmed.contains("energy(sigma->0)")) {
    const size_t eq_pos = trimmed.find('=', trimmed.find("energy(sigma->0)"));
    double energy_ev = 0.0;
    if (eq_pos != std::string_view::npos) {
      std::string_view rest = trimmed.substr(eq_pos + 1U);
      energy_ev = pdetail::parseDouble(pdetail::nextToken(rest)).value_or(0.0);
    }
    if (state.has_lat && !state.current_pos.empty()) {
      state.frames.push_back(buildFrameCell(state.current_lat, state.symbols, state.current_pos,
                                            state.current_forces, energy_ev));
      state.current_pos.clear();
      state.current_forces.clear();
      if (progress_callback && scanner.size() > 0U) {
        progress_callback(static_cast<float>(scanner.offset()) / static_cast<float>(scanner.size()),
                          "Reading VASP OUTCAR");
      }
    }
  }
}

} // namespace

core::Cell VaspOutcarReader::readStructure(const std::string &filename,
                                           ProgressCallback progress_callback) {
  const auto traj = readTrajectory(filename, std::move(progress_callback));
  if (traj.getFrameCount() == 0U) {
    throw std::runtime_error("VaspOutcarReader: no frames found in " + filename);
  }
  return traj.getFrame(traj.getFrameCount() - 1U);
}

core::Trajectory VaspOutcarReader::readTrajectory(const std::string &filename,
                                                  ProgressCallback progress_callback) {
  pdetail::LineScanner scanner{std::filesystem::path(filename)};
  OutcarTrajState state{};
  std::string_view raw_line;
  while (scanner.nextLine(raw_line)) {
    processOutcarTrajLine(pdetail::trimView(raw_line), scanner, state, progress_callback);
  }
  if (state.frames.empty()) {
    throw std::runtime_error("VaspOutcarReader: no ionic steps parsed from " + filename);
  }
  return {std::move(state.frames), 1.0};
}

} // namespace correlation::readers
