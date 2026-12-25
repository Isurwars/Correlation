/**
 * @file BandStructureAnalyzer.hpp
 * @brief Electronic band structure dispersion, fat-band orbital weights, and effective masses.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/electronic/BandGapCalculator.hpp"
#include "core/Cell.hpp"
#include "core/kspace/KPathGenerator.hpp"
#include "results/CalculationResult.hpp"

#include <expected>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace correlation::calculators::electronic {

/**
 * @brief Processed electronic band structure ready for plotting and effective-mass analysis.
 */
struct BandStructureData {
  /// Cumulative reciprocal-space distance in inverse Angstroms (2*pi convention).
  std::vector<double> k_distances;
  /// High-symmetry k-point tick indices and labels.
  std::vector<std::pair<size_t, std::string>> tick_positions;
  int num_spins{1};
  int num_kpoints{0};
  int num_bands{0};
  double fermi_energy_ev{0.0};
  /// Flat energies in eV: layout [spin * num_kpoints * num_bands + k * num_bands + band].
  std::vector<double> energies_ev;
  /// Optional orbital fat-band weights keyed by "s", "p", "d", "f" (same flat layout).
  std::map<std::string, std::vector<double>> fat_band_weights;
  BandGapResult gap;

  [[nodiscard]] double energy(int spin, int kpt, int band) const;
};

/**
 * @brief Parabolic carrier effective mass evaluated at a band extremum.
 */
struct EffectiveMassResult {
  /// Effective mass in units of free electron mass m_e (positive for electrons, negative for holes).
  double effective_mass_me{0.0};
  /// Band curvature d^2E / dk^2 in eV * A^2.
  double curvature_ev_a2{0.0};
  int spin{0};
  int band_index{0};
  int kpoint_index{0};
};

/**
 * @brief Builds reciprocal-space band dispersions, fat-band weights, and parabolic effective masses.
 */
class BandStructureAnalyzer {
public:
  /**
   * @brief Processes ElectronicBands along a k-path with optional KPath labels and PDOS fat bands.
   * @param[in] bands Parsed electronic eigenvalues.
   * @param[in] cell Simulation cell defining the reciprocal lattice metric.
   * @param[in] align_fermi If true, shifts energies by -fermi_energy_ev.
   * @param[in] kpath Optional KPath used to label matching high-symmetry k-points.
   * @param[in] pdos Optional PdosWeights used to compute per-orbital fat-band weights.
   * @return BandStructureData on success, or an error string on invalid input.
   */
  [[nodiscard]] static std::expected<BandStructureData, std::string>
  analyze(const results::ElectronicBands &bands, const core::Cell &cell, bool align_fermi = true,
          const core::kspace::KPath *kpath = nullptr, const results::PdosWeights *pdos = nullptr);

  /**
   * @brief Computes the parabolic effective mass m* = hbar^2 / (d^2E / dk^2) at a band extremum.
   * @param[in] band_structure Processed BandStructureData.
   * @param[in] spin Spin channel index.
   * @param[in] band_index Band index.
   * @param[in] kpoint_index K-point index along the path.
   * @return EffectiveMassResult in units of m_e, or an error string if curvature is degenerate.
   */
  [[nodiscard]] static std::expected<EffectiveMassResult, std::string>
  effectiveMass(const BandStructureData &band_structure, int spin, int band_index,
                int kpoint_index);
};

} // namespace correlation::calculators::electronic
