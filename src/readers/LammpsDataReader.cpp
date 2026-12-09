/**
 * @file LammpsDataReader.cpp
 * @brief Implementation of LAMMPS `data` / `.lmp` file reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "readers/LammpsDataReader.hpp"
#include "core/PropertyTable.hpp"
#include "readers/ReaderFactory.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace correlation::readers {

namespace {

const bool LAMMPS_DATA_REGISTERED =
    ReaderFactory::registerTypeSafe<LammpsDataReader>("LammpsDataReader");

struct ElementMassEntry {
  const char *symbol;
  double mass;
};

[[nodiscard]] std::string inferElementFromMass(double mass) {
  constexpr std::array<ElementMassEntry, 26> K_MASSES{{
      {.symbol = "H", .mass = 1.008},    {.symbol = "He", .mass = 4.0026},
      {.symbol = "Li", .mass = 6.94},    {.symbol = "B", .mass = 10.81},
      {.symbol = "C", .mass = 12.011},   {.symbol = "N", .mass = 14.007},
      {.symbol = "O", .mass = 15.999},   {.symbol = "F", .mass = 18.998},
      {.symbol = "Na", .mass = 22.990},  {.symbol = "Mg", .mass = 24.305},
      {.symbol = "Al", .mass = 26.982},  {.symbol = "Si", .mass = 28.085},
      {.symbol = "P", .mass = 30.974},   {.symbol = "S", .mass = 32.06},
      {.symbol = "Cl", .mass = 35.45},   {.symbol = "Ar", .mass = 39.948},
      {.symbol = "K", .mass = 39.098},   {.symbol = "Ca", .mass = 40.078},
      {.symbol = "Ti", .mass = 47.867},  {.symbol = "Fe", .mass = 55.845},
      {.symbol = "Ni", .mass = 58.693},  {.symbol = "Cu", .mass = 63.546},
      {.symbol = "Zn", .mass = 65.38},   {.symbol = "Ag", .mass = 107.868},
      {.symbol = "Pt", .mass = 195.084}, {.symbol = "Au", .mass = 196.967},
  }};
  double best_diff = 1.5;
  std::string best_sym = "X";
  for (const auto &entry : K_MASSES) {
    const double diff = std::abs(entry.mass - mass);
    if (diff < best_diff) {
      best_diff = diff;
      best_sym = entry.symbol;
    }
  }
  return best_sym;
}

[[nodiscard]] std::string trimString(const std::string &str) {
  const auto first = str.find_first_not_of(" \t\r\n");
  if (first == std::string::npos) {
    return {};
  }
  const auto last = str.find_last_not_of(" \t\r\n");
  return str.substr(first, last - first + 1U);
}

struct ParsedLammpsAtom {
  std::int64_t atom_id{0};
  int type_id{1};
  std::int32_t mol_id{0};
  double charge{0.0};
  double pos_x{0.0};
  double pos_y{0.0};
  double pos_z{0.0};
  bool has_charge{false};
  bool has_mol{false};
};

struct LammpsDataState {
  double xlo{0.0};
  double xhi{10.0};
  double ylo{0.0};
  double yhi{10.0};
  double zlo{0.0};
  double zhi{10.0};
  double tilt_xy{0.0};
  double tilt_xz{0.0};
  double tilt_yz{0.0};
  std::string atom_style{"atomic"};
  std::map<int, std::string> type_to_symbol;
  std::vector<ParsedLammpsAtom> atoms;
  std::map<std::int64_t, std::array<double, 3>> velocities;
};

void parseHeaderLine(const std::string &line, LammpsDataState &state) {
  std::istringstream iss(line);
  double val1 = 0.0;
  double val2 = 0.0;
  double val3 = 0.0;
  std::string tok1;
  std::string tok2;
  if (line.contains("xlo") && line.contains("xhi")) {
    if (iss >> val1 >> val2) {
      state.xlo = val1;
      state.xhi = val2;
    }
  } else if (line.contains("ylo") && line.contains("yhi")) {
    if (iss >> val1 >> val2) {
      state.ylo = val1;
      state.yhi = val2;
    }
  } else if (line.contains("zlo") && line.contains("zhi")) {
    if (iss >> val1 >> val2) {
      state.zlo = val1;
      state.zhi = val2;
    }
  } else if (line.contains("xy") && line.contains("xz") && line.contains("yz")) {
    if (iss >> val1 >> val2 >> val3 >> tok1 >> tok2) {
      state.tilt_xy = val1;
      state.tilt_xz = val2;
      state.tilt_yz = val3;
    }
  }
}

void parseMassLine(const std::string &line, LammpsDataState &state) {
  std::string body = line;
  std::string comment;
  if (const auto hash_pos = line.find('#'); hash_pos != std::string::npos) {
    body = line.substr(0U, hash_pos);
    comment = trimString(line.substr(hash_pos + 1U));
  }
  std::istringstream iss(body);
  int type_id = 0;
  double mass = 0.0;
  if (!(iss >> type_id >> mass)) {
    return;
  }
  std::string sym;
  if (!comment.empty()) {
    std::istringstream c_iss(comment);
    c_iss >> sym;
  }
  if (sym.empty() || sym.size() > 2U) {
    sym = inferElementFromMass(mass);
  }
  state.type_to_symbol[type_id] = sym;
}

void parseAtomLine(const std::string &line, LammpsDataState &state) {
  const auto hash_pos = line.find('#');
  std::istringstream iss(line.substr(0U, hash_pos));
  std::vector<double> cols;
  double num = 0.0;
  while (iss >> num) {
    cols.push_back(num);
  }
  if (cols.size() < 5U) {
    return;
  }
  ParsedLammpsAtom atom;
  atom.atom_id = static_cast<std::int64_t>(cols[0]);
  if (state.atom_style == "full" && cols.size() >= 7U) {
    atom.mol_id = static_cast<std::int32_t>(cols[1]);
    atom.type_id = static_cast<int>(cols[2]);
    atom.charge = cols[3];
    atom.pos_x = cols[4];
    atom.pos_y = cols[5];
    atom.pos_z = cols[6];
    atom.has_charge = true;
    atom.has_mol = true;
  } else if (state.atom_style == "charge" && cols.size() >= 6U) {
    atom.type_id = static_cast<int>(cols[1]);
    atom.charge = cols[2];
    atom.pos_x = cols[3];
    atom.pos_y = cols[4];
    atom.pos_z = cols[5];
    atom.has_charge = true;
  } else if (state.atom_style == "molecular" && cols.size() >= 6U) {
    atom.mol_id = static_cast<std::int32_t>(cols[1]);
    atom.type_id = static_cast<int>(cols[2]);
    atom.pos_x = cols[3];
    atom.pos_y = cols[4];
    atom.pos_z = cols[5];
    atom.has_mol = true;
  } else {
    atom.type_id = static_cast<int>(cols[1]);
    atom.pos_x = cols[2];
    atom.pos_y = cols[3];
    atom.pos_z = cols[4];
  }
  state.atoms.push_back(atom);
}

void parseVelocityLine(const std::string &line, LammpsDataState &state) {
  std::istringstream iss(line);
  std::int64_t atom_id = 0;
  double vx_v = 0.0;
  double vy_v = 0.0;
  double vz_v = 0.0;
  if (iss >> atom_id >> vx_v >> vy_v >> vz_v) {
    state.velocities[atom_id] = {vx_v, vy_v, vz_v};
  }
}

enum class DataSection : std::uint8_t { Header = 0, Masses, Atoms, Velocities, Other };

[[nodiscard]] bool trySwitchSection(const std::string &trimmed, DataSection &section,
                                    LammpsDataState &state) {
  const auto hash_pos = trimmed.find('#');
  const std::string head = trimString(trimmed.substr(0U, hash_pos));
  if (head == "Masses") {
    section = DataSection::Masses;
    return true;
  }
  if (head == "Atoms") {
    section = DataSection::Atoms;
    if (hash_pos != std::string::npos) {
      const std::string style = trimString(trimmed.substr(hash_pos + 1U));
      if (!style.empty()) {
        state.atom_style = style;
      }
    }
    return true;
  }
  if (head == "Velocities") {
    section = DataSection::Velocities;
    return true;
  }
  if (head == "Bonds" || head == "Angles" || head == "Dihedrals" || head == "Impropers" ||
      head == "Pair Coeffs" || head == "Bond Coeffs") {
    section = DataSection::Other;
    return true;
  }
  return false;
}

[[nodiscard]] core::Cell buildCellFromLammpsState(const LammpsDataState &state) {
  const math::Vector3<real_t> vec_a{static_cast<real_t>(state.xhi - state.xlo),
                                    static_cast<real_t>(0.0), static_cast<real_t>(0.0)};
  const math::Vector3<real_t> vec_b{static_cast<real_t>(state.tilt_xy),
                                    static_cast<real_t>(state.yhi - state.ylo),
                                    static_cast<real_t>(0.0)};
  const math::Vector3<real_t> vec_c{static_cast<real_t>(state.tilt_xz),
                                    static_cast<real_t>(state.tilt_yz),
                                    static_cast<real_t>(state.zhi - state.zlo)};

  core::Cell cell(vec_a, vec_b, vec_c);
  bool any_charge = false;
  bool any_mol = false;
  for (std::size_t idx = 0U; idx < state.atoms.size(); ++idx) {
    const auto &atom = state.atoms[idx];
    const auto sym_it = state.type_to_symbol.find(atom.type_id);
    const std::string sym = (sym_it != state.type_to_symbol.end())
                                ? sym_it->second
                                : ("T" + std::to_string(atom.type_id));
    cell.addAtom(sym, {static_cast<real_t>(atom.pos_x - state.xlo),
                       static_cast<real_t>(atom.pos_y - state.ylo),
                       static_cast<real_t>(atom.pos_z - state.zlo)});
    if (const auto vel_it = state.velocities.find(atom.atom_id); vel_it != state.velocities.end()) {
      cell.setAtomVelocity(idx, {static_cast<real_t>(vel_it->second[0]),
                                 static_cast<real_t>(vel_it->second[1]),
                                 static_cast<real_t>(vel_it->second[2])});
    }
    any_charge = any_charge || atom.has_charge;
    any_mol = any_mol || atom.has_mol;
  }

  if (any_charge) {
    auto &q_col =
        cell.properties().addColumn("charge", core::PropertyType::Float32, cell.atomCount());
    const auto span = q_col.asFloat32();
    for (std::size_t idx = 0U; idx < state.atoms.size(); ++idx) {
      span[idx] = static_cast<float>(state.atoms[idx].charge);
    }
  }
  if (any_mol) {
    auto &m_col =
        cell.properties().addColumn("mol_id", core::PropertyType::Int32, cell.atomCount());
    const auto span = m_col.asInt32();
    for (std::size_t idx = 0U; idx < state.atoms.size(); ++idx) {
      span[idx] = state.atoms[idx].mol_id;
    }
  }
  return cell;
}

} // namespace

core::Cell LammpsDataReader::readStructure(const std::string &filename,
                                           ProgressCallback progress_callback) {
  std::ifstream input(filename);
  if (!input) {
    throw std::runtime_error("Failed to open LAMMPS data file: " + filename);
  }

  LammpsDataState state;
  DataSection section = DataSection::Header;
  std::string raw_line;
  std::getline(input, raw_line);

  while (std::getline(input, raw_line)) {
    const std::string trimmed = trimString(raw_line);
    if (trimmed.empty() || trimmed[0] == '#' || trySwitchSection(trimmed, section, state)) {
      continue;
    }
    if (section == DataSection::Header) {
      parseHeaderLine(trimmed, state);
    } else if (section == DataSection::Masses) {
      parseMassLine(trimmed, state);
    } else if (section == DataSection::Atoms) {
      parseAtomLine(trimmed, state);
    } else if (section == DataSection::Velocities) {
      parseVelocityLine(trimmed, state);
    }
  }

  std::ranges::sort(state.atoms, [](const ParsedLammpsAtom &lhs, const ParsedLammpsAtom &rhs) {
    return lhs.atom_id < rhs.atom_id;
  });

  core::Cell cell = buildCellFromLammpsState(state);
  if (progress_callback) {
    progress_callback(1.0F, "Loaded LAMMPS data");
  }
  return cell;
}

core::Trajectory LammpsDataReader::readTrajectory(const std::string &filename,
                                                  ProgressCallback progress_callback) {
  core::Trajectory traj;
  traj.addFrame(readStructure(filename, std::move(progress_callback)));
  return traj;
}

} // namespace correlation::readers
