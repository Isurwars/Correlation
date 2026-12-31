/**
 * @file VaspEigenvalParser.cpp
 * @brief Implementation of VASP `EIGENVAL` electronic eigenvalue parser.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/VaspEigenvalParser.hpp"

#include <algorithm>
#include <array>
#include <cctype>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace correlation::results::parsers {

namespace {

[[nodiscard]] std::string upperFilename(const std::filesystem::path &path) {
  std::string fname = path.filename().string();
  std::ranges::transform(fname, fname.begin(),
                         [](unsigned char chr) { return static_cast<char>(std::toupper(chr)); });
  return fname;
}

[[nodiscard]] bool nextNonEmptyLine(std::ifstream &input, std::string &line) {
  while (std::getline(input, line)) {
    const auto first = line.find_first_not_of(" \t\r\n");
    if (first != std::string::npos) {
      return true;
    }
  }
  return false;
}

[[nodiscard]] bool parseKpointBlock(std::ifstream &input, ElectronicBands &bands, int kpt_idx) {
  std::string line;
  if (!nextNonEmptyLine(input, line)) {
    return false;
  }
  std::istringstream kss(line);
  double kpx = 0.0;
  double kpy = 0.0;
  double kpz = 0.0;
  double weight = 0.0;
  if (!(kss >> kpx >> kpy >> kpz >> weight)) {
    return false;
  }
  bands.kpoints[static_cast<size_t>(kpt_idx)] = {kpx, kpy, kpz};
  bands.kpoint_weights[static_cast<size_t>(kpt_idx)] = weight;

  const auto n_kpts = static_cast<size_t>(bands.num_kpoints);
  const auto n_bands = static_cast<size_t>(bands.num_bands);
  for (int band = 0; band < bands.num_bands; ++band) {
    if (!nextNonEmptyLine(input, line)) {
      return false;
    }
    std::istringstream bss(line);
    int band_id = 0;
    if (!(bss >> band_id)) {
      return false;
    }
    if (bands.num_spins == 1) {
      double eig = 0.0;
      double occ = 0.0;
      if (!(bss >> eig)) {
        return false;
      }
      bss >> occ;
      const size_t flat = static_cast<size_t>(kpt_idx) * n_bands + static_cast<size_t>(band);
      bands.eigenvalues_ev[flat] = eig;
      bands.occupations[flat] = occ;
    } else {
      double eig_up = 0.0;
      double eig_dn = 0.0;
      double occ_up = 0.0;
      double occ_dn = 0.0;
      if (!(bss >> eig_up >> eig_dn)) {
        return false;
      }
      bss >> occ_up >> occ_dn;
      const size_t flat_up = static_cast<size_t>(kpt_idx) * n_bands + static_cast<size_t>(band);
      const size_t flat_dn = n_kpts * n_bands + flat_up;
      bands.eigenvalues_ev[flat_up] = eig_up;
      bands.eigenvalues_ev[flat_dn] = eig_dn;
      bands.occupations[flat_up] = occ_up;
      bands.occupations[flat_dn] = occ_dn;
    }
  }
  return true;
}

} // namespace

bool VaspEigenvalParser::canParse(const std::filesystem::path &path) const {
  const std::string fname = upperFilename(path);
  return fname == "EIGENVAL" || fname.ends_with(".EIGENVAL") || fname.ends_with("_EIGENVAL");
}

std::expected<void, std::string> VaspEigenvalParser::parseInto(const std::filesystem::path &path,
                                                               CalculationResult &target) const {
  std::ifstream input(path);
  if (!input.is_open()) {
    return std::unexpected("VaspEigenvalParser: cannot open " + path.string());
  }

  std::string line;
  // Line 1: natoms natoms nblock ispin
  if (!std::getline(input, line)) {
    return std::unexpected("VaspEigenvalParser: truncated header in " + path.string());
  }
  int natoms1 = 0;
  int natoms2 = 0;
  int nblock = 0;
  int ispin = 1;
  {
    std::istringstream iss(line);
    if (!(iss >> natoms1 >> natoms2 >> nblock >> ispin)) {
      return std::unexpected("VaspEigenvalParser: invalid line 1 header in " + path.string());
    }
  }

  // Lines 2-5: cell volume/lattice, temperature, CAR, system title
  for (int skip = 0; skip < 4; ++skip) {
    if (!std::getline(input, line)) {
      return std::unexpected("VaspEigenvalParser: incomplete 5-line header in " + path.string());
    }
  }

  // Line 6: nelect nkpts nbands
  if (!nextNonEmptyLine(input, line)) {
    return std::unexpected("VaspEigenvalParser: missing k-point/band counts in " + path.string());
  }
  double nelect = 0.0;
  int num_kpts = 0;
  int num_bands = 0;
  {
    std::istringstream iss(line);
    if (!(iss >> nelect >> num_kpts >> num_bands) || num_kpts <= 0 || num_bands <= 0) {
      return std::unexpected("VaspEigenvalParser: invalid nelect/nkpts/nbands in " + path.string());
    }
  }

  ElectronicBands bands{};
  bands.num_spins = (ispin == 2) ? 2 : 1;
  bands.num_kpoints = num_kpts;
  bands.num_bands = num_bands;
  bands.num_electrons = nelect;
  bands.fermi_energy_ev = target.fermi_energy_ev.value_or(0.0);
  bands.kpoints.resize(static_cast<size_t>(num_kpts));
  bands.kpoint_weights.resize(static_cast<size_t>(num_kpts), 0.0);
  const size_t total =
      static_cast<size_t>(bands.num_spins) * static_cast<size_t>(num_kpts) * static_cast<size_t>(num_bands);
  bands.eigenvalues_ev.assign(total, 0.0);
  bands.occupations.assign(total, 0.0);

  for (int kpt = 0; kpt < num_kpts; ++kpt) {
    if (!parseKpointBlock(input, bands, kpt)) {
      return std::unexpected("VaspEigenvalParser: failed parsing k-point block " +
                             std::to_string(kpt) + " in " + path.string());
    }
  }

  if (target.origin == CodeOrigin::Unknown) {
    target.origin = CodeOrigin::VASP;
  }
  target.bands = std::move(bands);
  return {};
}

} // namespace correlation::results::parsers
