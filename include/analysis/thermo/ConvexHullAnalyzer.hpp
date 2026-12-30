/**
 * @file ConvexHullAnalyzer.hpp
 * @brief Exact thermodynamic lower convex hull solver for 1-4 component chemical systems
 *        (formation energy, energy above hull E_hull, and equilibrium phase decomposition).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <expected>
#include <map>
#include <string>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief Input thermodynamic phase entry (composition counts + total DFT/MLIP energy).
 */
struct PhaseEntry {
  std::string name;
  std::map<std::string, double> composition; ///< Element symbol -> stoichiometry count (> 0).
  double total_energy_ev{0.0};               ///< Total energy for the given formula unit (eV).
};

/**
 * @brief Evaluated thermodynamic stability metrics for a single phase entry.
 */
struct HullPhaseResult {
  std::string name;
  std::map<std::string, double> composition;
  double energy_per_atom_ev{0.0};
  double formation_energy_ev_per_atom{0.0};
  double energy_above_hull_ev_per_atom{0.0};
  bool is_stable{false};
  std::map<std::string, double> decomposition; ///< Stable phase name -> atomic fraction (sum = 1).
};

/**
 * @brief Full convex hull analysis output for a chemical system.
 */
struct ConvexHullResult {
  std::vector<std::string> elements;
  std::map<std::string, double> reference_energies_ev_per_atom;
  std::vector<HullPhaseResult> entries;
  std::vector<std::size_t> stable_indices;
};

/**
 * @class ConvexHullAnalyzer
 * @brief Computes exact formation energies, lower convex hull stability, and phase decomposition
 *        for unary, binary, ternary, and quaternary chemical systems.
 */
class ConvexHullAnalyzer {
public:
  /**
   * @brief Computes the lower convex hull across `entries`.
   * @param[in] entries Phase entries (must include at least one pure elemental reference per
   *                    element present in the system; 1 to 4 unique elements supported).
   * @param[in] stability_tol_ev Tolerance below which E_hull is classified as stable (eV/atom).
   */
  [[nodiscard]] static std::expected<ConvexHullResult, std::string>
  analyze(const std::vector<PhaseEntry> &entries, double stability_tol_ev = 1e-6);
};

} // namespace correlation::analysis::thermo
