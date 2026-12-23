/**
 * @file KPathGenerator.hpp
 * @brief High-symmetry Brillouin-zone k-path generator following Setyawan & Curtarolo (2010)
 *        for all 14 3D Bravais lattices.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/symmetry/SymmetryService.hpp"

#include <array>
#include <expected>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace correlation::core::kspace {

/**
 * @brief Named high-symmetry point in fractional reciprocal-lattice coordinates.
 */
struct HighSymmetryPoint {
  std::string label;
  std::array<double, 3> coords{};
};

/**
 * @brief Single continuous linear segment between two high-symmetry k-points.
 */
struct KPathSegment {
  HighSymmetryPoint start;
  HighSymmetryPoint end;
};

/**
 * @brief Complete high-symmetry k-path with special points, segments, and sampled mesh.
 */
struct KPath {
  symmetry::BravaisLattice bravais_lattice{symmetry::BravaisLattice::TriclinicP};
  /// Setyawan-Curtarolo extended Bravais symbol (e.g. "FCC", "BCC", "BCT1", "HEX", "RHL1").
  std::string extended_label;
  /// Dictionary of all high-symmetry points for the lattice.
  std::map<std::string, std::array<double, 3>> special_points;
  /// Ordered list of continuous segments forming the canonical path.
  std::vector<KPathSegment> segments;
  /// Discretized fractional k-points along all segments.
  std::vector<std::array<double, 3>> sampled_kpoints;
  /// Cumulative Cartesian arc length in inverse Angstroms (2*pi convention) for each sampled point.
  std::vector<double> cumulative_distances;
  /// Pairs of (sample index, display label) for plotting tick marks (discontinuities joined as "A|B").
  std::vector<std::pair<size_t, std::string>> tick_positions;
};

/**
 * @brief Generates Setyawan-Curtarolo (2010) high-symmetry k-paths for periodic cells.
 */
class KPathGenerator {
public:
  /**
   * @brief Standardizes the input cell via SymmetryService and generates its canonical k-path.
   * @param[in] cell Periodic simulation cell.
   * @param[in] points_per_segment Number of discretization intervals per segment (>= 1).
   * @param[in] symprec Symmetry tolerance in Angstroms passed to SymmetryService.
   * @return Generated KPath on success, or an error string on failure.
   */
  [[nodiscard]] static std::expected<KPath, std::string>
  generate(const Cell &cell, int points_per_segment = 20, double symprec = 1e-5);

  /**
   * @brief Generates the canonical k-path for a known Bravais lattice and lattice parameters.
   * @param[in] lattice Bravais lattice classification.
   * @param[in] lattice_params Standardized lattice parameters {a, b, c, alpha, beta, gamma}.
   * @param[in] reciprocal_lattice 3x3 reciprocal lattice matrix (rows are b1, b2, b3 in A^-1).
   * @param[in] points_per_segment Number of discretization intervals per segment (>= 1).
   * @return Populated KPath with sampled k-points and cumulative reciprocal distances.
   */
  [[nodiscard]] static KPath
  generateForBravais(symmetry::BravaisLattice lattice, const std::array<double, 6> &lattice_params,
                     const math::Matrix3<real_t> &reciprocal_lattice, int points_per_segment = 20);

  /**
   * @brief Computes the reciprocal lattice matrix B = 2*pi * (A^-1)^T (rows b1, b2, b3 in A^-1).
   * @param[in] cell Periodic simulation cell.
   * @return 3x3 reciprocal lattice matrix.
   */
  [[nodiscard]] static math::Matrix3<real_t> reciprocalLattice(const Cell &cell);
};

} // namespace correlation::core::kspace
