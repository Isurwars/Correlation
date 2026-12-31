/**
 * @file PhonopyExporter.cpp
 * @brief Implementation of Phonopy FORCE_CONSTANTS and band.yaml exporters.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "writers/PhonopyExporter.hpp"

#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>

namespace correlation::writers {

namespace {

// 1 THz = 33.3564095198152 cm^-1
constexpr double K_CM1_TO_THZ = 1.0 / 33.3564095198152;

void writeLatticeYaml(std::ofstream &out, const core::Cell &cell) {
  const auto &lat = cell.latticeVectors();
  out << "lattice:\n";
  for (std::size_t col = 0U; col < 3U; ++col) {
    out << "- [ " << static_cast<double>(lat[col].x()) << ", " << static_cast<double>(lat[col].y())
        << ", " << static_cast<double>(lat[col].z()) << " ]\n";
  }
}

void writeModeYaml(std::ofstream &out, std::size_t band_idx, const results::PhononMode &mode) {
  out << "  - # " << (band_idx + 1U) << "\n";
  out << "    frequency: " << (mode.frequency_cm1 * K_CM1_TO_THZ) << "\n";
  if (mode.eigenvectors.empty()) {
    return;
  }
  out << "    eigenvector:\n";
  for (std::size_t atom = 0U; atom < mode.eigenvectors.size(); ++atom) {
    out << "    - # atom " << (atom + 1U) << "\n";
    for (std::size_t comp = 0U; comp < 3U; ++comp) {
      const auto val = mode.eigenvectors[atom].at(comp);
      out << "      - [ " << val.real() << ", " << val.imag() << " ]\n";
    }
  }
}

[[nodiscard]] double computeReciprocalStep(const std::array<double, 3> &prev_q,
                                           const std::array<double, 3> &curr_q,
                                           const core::Cell *cell) noexcept {
  const double dq0 = curr_q[0] - prev_q[0];
  const double dq1 = curr_q[1] - prev_q[1];
  const double dq2 = curr_q[2] - prev_q[2];
  if (cell == nullptr || cell->volume() <= 0.0) {
    return std::sqrt(dq0 * dq0 + dq1 * dq1 + dq2 * dq2);
  }
  // Phonopy reciprocal lattice B = (A^-1)^T in 1/A (without 2*pi).
  const auto &inv_lat = cell->inverseLatticeVectors();
  const double cart_x = static_cast<double>(inv_lat[0][0]) * dq0 +
                        static_cast<double>(inv_lat[0][1]) * dq1 +
                        static_cast<double>(inv_lat[0][2]) * dq2;
  const double cart_y = static_cast<double>(inv_lat[1][0]) * dq0 +
                        static_cast<double>(inv_lat[1][1]) * dq1 +
                        static_cast<double>(inv_lat[1][2]) * dq2;
  const double cart_z = static_cast<double>(inv_lat[2][0]) * dq0 +
                        static_cast<double>(inv_lat[2][1]) * dq1 +
                        static_cast<double>(inv_lat[2][2]) * dq2;
  return std::sqrt(cart_x * cart_x + cart_y * cart_y + cart_z * cart_z);
}

} // namespace

std::expected<void, std::string>
PhonopyExporter::writeForceConstants(const std::filesystem::path &path,
                                     std::span<const double> force_constants,
                                     std::size_t num_atoms) {
  if (num_atoms == 0U) {
    return std::unexpected("PhonopyExporter: num_atoms must be > 0.");
  }
  const std::size_t dim = 3U * num_atoms;
  if (force_constants.size() != dim * dim) {
    return std::unexpected("PhonopyExporter: force_constants length must equal (3*N)^2.");
  }

  std::ofstream out(path);
  if (!out.is_open()) {
    return std::unexpected("PhonopyExporter: failed to open " + path.string());
  }
  out.imbue(std::locale::classic());
  out << num_atoms << " " << num_atoms << "\n";
  out << std::fixed << std::setprecision(10);
  for (std::size_t atom_i = 0U; atom_i < num_atoms; ++atom_i) {
    for (std::size_t atom_j = 0U; atom_j < num_atoms; ++atom_j) {
      out << (atom_i + 1U) << " " << (atom_j + 1U) << "\n";
      for (std::size_t alpha = 0U; alpha < 3U; ++alpha) {
        const std::size_t row = atom_i * 3U + alpha;
        const std::size_t col0 = atom_j * 3U;
        out << "  " << std::setw(18) << force_constants[row * dim + col0 + 0U] << " "
            << std::setw(18) << force_constants[row * dim + col0 + 1U] << " " << std::setw(18)
            << force_constants[row * dim + col0 + 2U] << "\n";
      }
    }
  }
  if (!out.good()) {
    return std::unexpected("PhonopyExporter: write error for " + path.string());
  }
  return {};
}

std::expected<void, std::string> PhonopyExporter::writeBandYaml(const std::filesystem::path &path,
                                                                const results::PhononData &phonons,
                                                                const core::Cell *cell) {
  if (phonons.modes_by_qpoint.empty()) {
    return std::unexpected("PhonopyExporter: PhononData has no q-points.");
  }
  std::ofstream out(path);
  if (!out.is_open()) {
    return std::unexpected("PhonopyExporter: failed to open " + path.string());
  }
  out.imbue(std::locale::classic());

  const std::size_t num_qpoints = phonons.modes_by_qpoint.size();
  const std::size_t natoms =
      (cell != nullptr) ? cell->atomCount() : (phonons.modes_by_qpoint.front().size() / 3U);

  out << std::fixed << std::setprecision(8);
  out << "nqpoint: " << num_qpoints << "\n";
  out << "npath: 1\n";
  out << "segment_nqpoint:\n- " << num_qpoints << "\n";
  out << "natom: " << natoms << "\n";
  if (cell != nullptr && !cell->isEmpty()) {
    writeLatticeYaml(out, *cell);
  }
  out << "phonon:\n";

  double cum_dist = 0.0;
  for (std::size_t q_idx = 0U; q_idx < num_qpoints; ++q_idx) {
    const std::array<double, 3> qpt =
        (q_idx < phonons.qpoints.size()) ? phonons.qpoints[q_idx] : std::array<double, 3>{0, 0, 0};
    if (q_idx > 0U && q_idx < phonons.qpoints.size()) {
      cum_dist += computeReciprocalStep(phonons.qpoints[q_idx - 1U], qpt, cell);
    }
    out << "- q-position: [ " << qpt[0] << ", " << qpt[1] << ", " << qpt[2] << " ]\n";
    out << "  distance: " << cum_dist << "\n";
    out << "  band:\n";
    const auto &modes = phonons.modes_by_qpoint[q_idx];
    for (std::size_t b_idx = 0U; b_idx < modes.size(); ++b_idx) {
      writeModeYaml(out, b_idx, modes[b_idx]);
    }
  }
  if (!out.good()) {
    return std::unexpected("PhonopyExporter: write error for " + path.string());
  }
  return {};
}

} // namespace correlation::writers
