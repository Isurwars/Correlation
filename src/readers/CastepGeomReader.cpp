/**
 * @file CastepGeomReader.cpp
 * @brief Implementation of CASTEP `.geom` trajectory reader.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "readers/CastepGeomReader.hpp"

#include "readers/ReaderFactory.hpp"
#include "results/parsers/detail/LineScanner.hpp"

#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::readers {

namespace {

namespace pdetail = correlation::results::parsers::detail;

constexpr double K_BOHR_TO_ANGSTROM = 0.529177210903;
constexpr double K_HARTREE_TO_EV = 27.211386245988;
constexpr double K_FORCE_AU_TO_EV_A = K_HARTREE_TO_EV / K_BOHR_TO_ANGSTROM;

const bool REGISTERED = ReaderFactory::registerTypeSafe<CastepGeomReader>("CastepGeomReader");

struct GeomFrame {
  double energy_ev{0.0};
  std::vector<math::Vector3<real_t>> lattice;
  std::vector<std::string> symbols;
  std::vector<math::Vector3<real_t>> positions;
  std::vector<math::Vector3<float>> forces;
};

void flushGeomFrame(GeomFrame &frame, std::vector<core::Cell> &frames) {
  if (frame.lattice.size() != 3U || frame.positions.empty()) {
    frame = GeomFrame{};
    return;
  }
  core::Cell cell(frame.lattice[0], frame.lattice[1], frame.lattice[2]);
  const size_t natoms = frame.positions.size();
  for (size_t idx = 0U; idx < natoms; ++idx) {
    cell.addAtom(frame.symbols[idx], frame.positions[idx]);
  }
  cell.setEnergy(static_cast<real_t>(frame.energy_ev));
  if (frame.forces.size() == natoms) {
    auto &col = cell.properties().addColumn("forces", core::PropertyType::Vec3f, natoms,
                                            {"fx", "fy", "fz"}, "eV/A");
    const auto span = col.asFloat32();
    for (size_t idx = 0U; idx < natoms; ++idx) {
      span[idx * 3U + 0U] = frame.forces[idx].x();
      span[idx * 3U + 1U] = frame.forces[idx].y();
      span[idx * 3U + 2U] = frame.forces[idx].z();
    }
  }
  frames.push_back(std::move(cell));
  frame = GeomFrame{};
}

void parseGeomVector3(std::string_view trimmed, size_t offset, double scale,
                      std::vector<math::Vector3<real_t>> &out,
                      std::vector<std::string> *symbols_out) {
  std::vector<std::string_view> toks;
  pdetail::splitTokens(trimmed, toks);
  if (toks.size() < offset + 3U) {
    return;
  }
  const auto val_x = pdetail::parseDouble(toks[offset]);
  const auto val_y = pdetail::parseDouble(toks[offset + 1U]);
  const auto val_z = pdetail::parseDouble(toks[offset + 2U]);
  if (!val_x || !val_y || !val_z) {
    return;
  }
  if (symbols_out != nullptr) {
    symbols_out->emplace_back(toks[0]);
  }
  out.emplace_back(static_cast<real_t>(*val_x * scale), static_cast<real_t>(*val_y * scale),
                   static_cast<real_t>(*val_z * scale));
}

void parseGeomLine(std::string_view trimmed, GeomFrame &frame, std::vector<core::Cell> &frames) {
  if (trimmed.contains("<-- c")) {
    flushGeomFrame(frame, frames);
  } else if (trimmed.contains("<-- E")) {
    std::string_view rest = trimmed;
    if (const auto e_ha = pdetail::parseDouble(pdetail::nextToken(rest))) {
      frame.energy_ev = *e_ha * K_HARTREE_TO_EV;
    }
  } else if (trimmed.contains("<-- h")) {
    parseGeomVector3(trimmed, 0U, K_BOHR_TO_ANGSTROM, frame.lattice, nullptr);
  } else if (trimmed.contains("<-- R")) {
    parseGeomVector3(trimmed, 2U, K_BOHR_TO_ANGSTROM, frame.positions, &frame.symbols);
  } else if (trimmed.contains("<-- F")) {
    std::vector<math::Vector3<real_t>> tmp;
    parseGeomVector3(trimmed, 2U, K_FORCE_AU_TO_EV_A, tmp, nullptr);
    if (!tmp.empty()) {
      frame.forces.emplace_back(static_cast<float>(tmp[0].x()), static_cast<float>(tmp[0].y()),
                                static_cast<float>(tmp[0].z()));
    }
  }
}

} // namespace

core::Cell CastepGeomReader::readStructure(const std::string &filename,
                                           ProgressCallback progress_callback) {
  const auto traj = readTrajectory(filename, std::move(progress_callback));
  if (traj.getFrameCount() == 0U) {
    throw std::runtime_error("CastepGeomReader: no frames in " + filename);
  }
  return traj.getFrame(traj.getFrameCount() - 1U);
}

core::Trajectory CastepGeomReader::readTrajectory(const std::string &filename,
                                                  ProgressCallback progress_callback) {
  pdetail::LineScanner scanner{std::filesystem::path(filename)};
  std::vector<core::Cell> frames;
  GeomFrame current{};
  bool in_header = false;

  std::string_view raw_line;
  while (scanner.nextLine(raw_line)) {
    const std::string_view trimmed = pdetail::trimView(raw_line);
    if (trimmed.contains("BEGIN header")) {
      in_header = true;
      continue;
    }
    if (trimmed.contains("END header")) {
      in_header = false;
      continue;
    }
    if (in_header || trimmed.empty()) {
      continue;
    }
    parseGeomLine(trimmed, current, frames);
  }
  flushGeomFrame(current, frames);

  if (progress_callback) {
    progress_callback(1.0F, "Loaded CASTEP .geom");
  }
  if (frames.empty()) {
    throw std::runtime_error("CastepGeomReader: no valid geometry frames in " + filename);
  }
  return {std::move(frames), 1.0};
}

} // namespace correlation::readers
