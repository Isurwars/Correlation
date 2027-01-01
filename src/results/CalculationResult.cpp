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

double DielectricData::bornAcousticSumRuleResidual() const noexcept {
  if (born_charges.empty()) {
    return 0.0;
  }
  std::array<std::array<double, 3>, 3> sum{};
  for (const auto &z_tensor : born_charges) {
    for (size_t row = 0U; row < 3U; ++row) {
      for (size_t col = 0U; col < 3U; ++col) {
        sum.at(row).at(col) += z_tensor.at(row).at(col);
      }
    }
  }
  double max_abs = 0.0;
  for (const auto &row : sum) {
    for (const double val : row) {
      max_abs = std::max(max_abs, std::abs(val));
    }
  }
  return max_abs;
}

float DosData::partial(int ion, int spin, int orbital, size_t energy_idx) const {
  const auto num_orbitals = static_cast<int>(orbital_labels.size());
  const size_t nedos = energies_ev.size();
  if (ion < 0 || ion >= num_ions || spin < 0 || spin >= num_spins || orbital < 0 ||
      orbital >= num_orbitals || energy_idx >= nedos) {
    throw std::out_of_range("DosData::partial: index out of range.");
  }
  const size_t idx =
      ((static_cast<size_t>(ion) * static_cast<size_t>(num_spins) + static_cast<size_t>(spin)) *
           static_cast<size_t>(num_orbitals) +
       static_cast<size_t>(orbital)) *
          nedos +
      energy_idx;
  return partial_dos.at(idx);
}

float ProjectionStore::at(int spin, int kpt, int band, int ion, int orbital) const {
  if (spin < 0 || spin >= num_spins || kpt < 0 || kpt >= num_kpoints || band < 0 ||
      band >= num_bands || ion < 0 || ion >= num_ions || orbital < 0 || orbital >= num_orbitals) {
    throw std::out_of_range("ProjectionStore::at: index out of range.");
  }
  const size_t idx =
      ((((static_cast<size_t>(spin) * static_cast<size_t>(num_kpoints) + static_cast<size_t>(kpt)) *
             static_cast<size_t>(num_bands) +
         static_cast<size_t>(band)) *
            static_cast<size_t>(num_ions) +
        static_cast<size_t>(ion)) *
       static_cast<size_t>(num_orbitals)) +
      static_cast<size_t>(orbital);
  return data.at(idx);
}

double ProjectionStore::stateSum(int spin, int kpt, int band) const {
  if (spin < 0 || spin >= num_spins || kpt < 0 || kpt >= num_kpoints || band < 0 ||
      band >= num_bands) {
    throw std::out_of_range("ProjectionStore::stateSum: index out of range.");
  }
  const size_t stride = static_cast<size_t>(num_ions) * static_cast<size_t>(num_orbitals);
  const size_t base =
      ((static_cast<size_t>(spin) * static_cast<size_t>(num_kpoints) + static_cast<size_t>(kpt)) *
           static_cast<size_t>(num_bands) +
       static_cast<size_t>(band)) *
      stride;
  double sum = 0.0;
  for (size_t offset = 0U; offset < stride; ++offset) {
    sum += static_cast<double>(data.at(base + offset));
  }
  return sum;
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
  for (const auto &frc : forces_ev_a) {
    const double mag = std::sqrt(frc.x() * frc.x() + frc.y() * frc.y() + frc.z() * frc.z());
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
  case CodeOrigin::DMol3:
    return "DMol3";
  case CodeOrigin::CP2K:
    return "CP2K";
  case CodeOrigin::MLIP:
    return "MLIP";
  }
  return "Unknown";
}

} // namespace correlation::results
