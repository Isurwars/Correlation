/**
 * @file FatBandAnalyzer.hpp
 * @brief Orbital- and site-projected band structure (fat bands) and PROCAR-based PDOS analyzer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::calculators::electronic {

/**
 * @brief Specification of a single fat-band or PDOS projection group (e.g. "Si p").
 */
struct FatBandGroup {
  std::string name;
  /// Zero-based original ion indices to include (empty = all ions in ProjectionStore).
  std::vector<int> ions;
  /// Orbital labels or l-shells ("s", "p", "d", "f", or exact labels like "px"); empty = all.
  std::vector<std::string> orbitals;
};

/**
 * @brief Projected band weights on a k-point path for one or more user-defined groups.
 */
struct FatBandResult {
  int num_spins{1};
  int num_kpoints{0};
  int num_bands{0};
  double fermi_energy_ev{0.0};
  std::vector<double> k_distances;      ///< Cumulative k-path distance (length = num_kpoints).
  std::vector<double> energies_ev;      ///< Energies relative to Fermi level [spin][k][band].
  std::vector<std::string> group_names; ///< Group labels (length = num_groups).
  /// Flat weights: layout [((group * num_spins + spin) * num_kpoints + k) * num_bands + band].
  std::vector<double> weights;

  /**
   * @brief Bounds-checked projected weight lookup.
   */
  [[nodiscard]] double weight(size_t group, int spin, int kpt, int band) const;
};

/**
 * @brief Projected density of states computed from `ElectronicBands` + `ProjectionStore`.
 */
struct ProjectedDosResult {
  std::vector<double> energies_ev;
  std::vector<std::string> group_names;
  /// Shape [group][spin][energy_idx].
  std::vector<std::vector<std::vector<double>>> dos;
};

/**
 * @brief Stateless analyzer projecting `ProjectionStore` onto fat-band groups and Gaussian PDOS.
 */
class FatBandAnalyzer {
public:
  /**
   * @brief Projects wave-function weights onto `groups` for fat-band plotting.
   */
  [[nodiscard]] static std::expected<FatBandResult, std::string>
  computeFatBands(const results::ElectronicBands &bands,
                  const results::ProjectionStore &projections,
                  std::span<const FatBandGroup> groups);

  /**
   * @brief Computes Gaussian-broadened projected DOS from `bands` and `projections`.
   */
  [[nodiscard]] static std::expected<ProjectedDosResult, std::string>
  computeProjectedDos(const results::ElectronicBands &bands,
                      const results::ProjectionStore &projections,
                      std::span<const FatBandGroup> groups, double sigma_ev = 0.1,
                      double emin_ev = -10.0, double emax_ev = 10.0, size_t num_points = 501U);
};

} // namespace correlation::calculators::electronic
