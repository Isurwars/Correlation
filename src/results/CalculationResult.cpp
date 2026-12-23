/**
 * @file CalculationResult.cpp
 * @brief Implementation of CalculationResult helper methods and bounds-checked accessors.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/CalculationResult.hpp"

#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace correlation::results {

double StressTensor::pressureGPa() const noexcept {
  return -(gpa[0][0] + gpa[1][1] + gpa[2][2]) / 3.0;
}

double ElectronicBands::eigenvalue(int spin, int kpt, int band) const {
  if (spin < 0 || spin >= num_spins || kpt < 0 || kpt >= num_kpoints || band < 0 ||
      band >= num_bands) {
    throw std::out_of_range("ElectronicBands::eigenvalue: index out of range.");
  }
  const size_t idx =
      (static_cast<size_t>(spin) * static_cast<size_t>(num_kpoints) + static_cast<size_t>(kpt)) *
          static_cast<size_t>(num_bands) +
      static_cast<size_t>(band);
  return eigenvalues_ev.at(idx);
}

double ElectronicBands::occupation(int spin, int kpt, int band) const {
  if (occupations.empty()) {
    return 0.0;
  }
  if (spin < 0 || spin >= num_spins || kpt < 0 || kpt >= num_kpoints || band < 0 ||
      band >= num_bands) {
    throw std::out_of_range("ElectronicBands::occupation: index out of range.");
  }
  const size_t idx =
      (static_cast<size_t>(spin) * static_cast<size_t>(num_kpoints) + static_cast<size_t>(kpt)) *
          static_cast<size_t>(num_bands) +
      static_cast<size_t>(band);
  return occupations.at(idx);
}

double PdosWeights::weight(int spin, int kpt, int band, int orbital) const {
  if (spin < 0 || spin >= num_spins || kpt < 0 || kpt >= num_kpoints || band < 0 ||
      band >= num_bands || orbital < 0 || orbital >= num_orbitals) {
    throw std::out_of_range("PdosWeights::weight: index out of range.");
  }
  const size_t idx =
      (((static_cast<size_t>(spin) * static_cast<size_t>(num_kpoints) + static_cast<size_t>(kpt)) *
            static_cast<size_t>(num_bands) +
        static_cast<size_t>(band)) *
       static_cast<size_t>(num_orbitals)) +
      static_cast<size_t>(orbital);
  return weights.at(idx);
}

size_t ThermoSeries::rowCount() const noexcept {
  if (columns.empty()) {
    return 0;
  }
  return columns.begin()->second.size();
}

bool ThermoSeries::hasColumn(std::string_view col) const {
  return columns.contains(std::string(col));
}

const core::VolumetricGrid *CalculationResult::findGrid(std::string_view grid_name) const noexcept {
  for (const auto &grid : grids) {
    if (grid.name() == grid_name) {
      return &grid;
    }
  }
  return nullptr;
}

double CalculationResult::maxForceMagnitude() const noexcept {
  double max_f = 0.0;
  for (const auto &f : forces_ev_a) {
    const double mag = std::sqrt(f.x() * f.x() + f.y() * f.y() + f.z() * f.z());
    max_f = std::max(max_f, mag);
  }
  return max_f;
}

std::string_view toString(CodeOrigin origin) noexcept {
  switch (origin) {
  case CodeOrigin::Unknown:
    return "Unknown";
  case CodeOrigin::CASTEP:
    return "CASTEP";
  case CodeOrigin::VASP:
    return "VASP";
  case CodeOrigin::LAMMPS:
    return "LAMMPS";
  case CodeOrigin::QuantumEspresso:
    return "Quantum ESPRESSO";
  case CodeOrigin::CP2K:
    return "CP2K";
  case CodeOrigin::MLIP:
    return "MLIP";
  }
  return "Unknown";
}

} // namespace correlation::results
