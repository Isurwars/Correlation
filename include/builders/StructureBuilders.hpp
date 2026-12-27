/**
 * @file StructureBuilders.hpp
 * @brief Atomistic structure builders: arbitrary-matrix supercells, Miller-index slabs,
 *        point defects, density-targeted amorphous boxes, and EOS/elastic strain series.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace correlation::builders {

/**
 * @brief Builds general periodic supercells using an integer 3x3 transformation matrix P
 *        with det(P) > 0: A_super = P * A_unit.
 */
class SupercellBuilder {
public:
  /**
   * @brief Transforms `cell` by integer matrix `matrix` (rows are linear combinations of a, b, c).
   * @param[in] cell Input periodic cell.
   * @param[in] matrix 3x3 integer matrix with det(matrix) > 0.
   * @return Supercell with det(matrix) * atomCount() atoms, or an error string.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  build(const core::Cell &cell, const std::array<std::array<int, 3>, 3> &matrix);
};

/**
 * @brief Parameters for cleaving a periodic crystal along Miller indices (h, k, l).
 */
struct SlabSpec {
  std::array<int, 3> miller{0, 0, 1};
  int layers{4};
  double vacuum_a{12.0};
  bool center_slab{true};
};

/**
 * @brief Cleaves a bulk periodic Cell into a surface slab with vacuum along c.
 */
class SlabBuilder {
public:
  [[nodiscard]] static std::expected<core::Cell, std::string> build(const core::Cell &bulk_cell,
                                                                    const SlabSpec &spec);
};

/**
 * @brief Introduces point defects (vacancies, substitutions, interstitials) into a Cell.
 */
class DefectBuilder {
public:
  /**
   * @brief Removes the atom at `atom_index`.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string> createVacancy(const core::Cell &cell,
                                                                            size_t atom_index);

  /**
   * @brief Replaces the chemical species of the atom at `atom_index` with `new_symbol`.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  substituteAtom(const core::Cell &cell, size_t atom_index, std::string_view new_symbol);

  /**
   * @brief Inserts an interstitial atom at fractional coordinates `frac_coords`.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  insertInterstitial(const core::Cell &cell, std::string_view symbol,
                     const std::array<double, 3> &frac_coords);

  /**
   * @brief Finds the largest void (interstitial) site in the cell on a uniform fractional grid
   *        and inserts `symbol` there.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  insertOptimalInterstitial(const core::Cell &cell, std::string_view symbol, int grid_div = 16);
};

/**
 * @brief Parameters for density-targeted collision-free amorphous/liquid box packing.
 */
struct AmorphousSpec {
  /// Map from element symbol (e.g. "Si", "O") to atom count.
  std::map<std::string, int> composition;
  /// Target mass density in g/cm^3 (must be > 0).
  double target_density_g_cm3{2.2};
  /// Minimum allowed interatomic distance in Angstroms.
  double min_distance_a{1.5};
  /// Deterministic RNG seed.
  uint64_t seed{42};
  int max_attempts_per_atom{2000};
};

/**
 * @brief Packs an amorphous/liquid periodic cubic box at a specified mass density.
 */
class AmorphousBuilder {
public:
  [[nodiscard]] static std::expected<core::Cell, std::string> build(const AmorphousSpec &spec);
};

/**
 * @brief Generates volume-scaled equation-of-state (EOS) and Voigt strain series.
 */
class StrainSeriesBuilder {
public:
  /**
   * @brief Generates uniformly spaced isotropic linear strain cells around equilibrium.
   * @param[in] cell Equilibrium reference cell.
   * @param[in] max_strain Maximum linear strain magnitude (e.g. 0.04 for +/- 4%).
   * @param[in] num_points Number of points (>= 2).
   * @return Vector of (linear_strain, strained_cell) pairs.
   */
  [[nodiscard]] static std::expected<std::vector<std::pair<double, core::Cell>>, std::string>
  buildEosSeries(const core::Cell &cell, double max_strain = 0.04, int num_points = 7);

  /**
   * @brief Applies a symmetric 3x3 Lagrangian/engineering strain tensor (I + eps) to a cell.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  applyStrainTensor(const core::Cell &cell, const std::array<std::array<double, 3>, 3> &strain);
};

} // namespace correlation::builders
