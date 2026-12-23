/**
 * @file SymmetryService.hpp
 * @brief Space-group symmetry analysis, cell standardization, Niggli reduction,
 *        and irreducible k-point mesh generation backed by vendored spglib.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <array>
#include <cstdint>
#include <expected>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::core::symmetry {

/**
 * @brief The seven crystallographic crystal systems.
 */
enum class CrystalSystem : uint8_t {
  Triclinic,
  Monoclinic,
  Orthorhombic,
  Tetragonal,
  Trigonal,
  Hexagonal,
  Cubic,
};

/**
 * @brief The fourteen 3D Bravais lattice types.
 */
enum class BravaisLattice : uint8_t {
  TriclinicP,
  MonoclinicP,
  MonoclinicC,
  OrthorhombicP,
  OrthorhombicC,
  OrthorhombicI,
  OrthorhombicF,
  TetragonalP,
  TetragonalI,
  RhombohedralR,
  HexagonalP,
  CubicP,
  CubicI,
  CubicF,
};

/**
 * @brief Single crystallographic space-group operation (R, t) in fractional coordinates.
 */
struct SymmetryOperation {
  /// 3x3 integer rotation matrix acting on fractional coordinates.
  std::array<std::array<int, 3>, 3> rotation{};
  /// Fractional translation vector in [0, 1).
  std::array<double, 3> translation{};
};

/**
 * @brief Complete symmetry analysis result for a periodic Cell.
 */
struct SymmetryDataset {
  int spacegroup_number{0};
  std::string international_symbol;
  std::string hall_symbol;
  std::string pointgroup_symbol;
  int hall_number{0};
  CrystalSystem crystal_system{CrystalSystem::Triclinic};
  BravaisLattice bravais_lattice{BravaisLattice::TriclinicP};
  std::vector<SymmetryOperation> operations;
  /// Wyckoff letter for each atom in the input cell.
  std::vector<std::string> wyckoffs;
  /// Index of the representative symmetrically equivalent atom for each input atom.
  std::vector<int> equivalent_atoms;
  /// Transformation matrix from input lattice to standardized lattice.
  std::array<std::array<double, 3>, 3> transformation_matrix{};
  /// Origin shift from input cell to standardized cell.
  std::array<double, 3> origin_shift{};
};

/**
 * @brief Symmetry-reduced Monkhorst-Pack irreducible Brillouin-zone k-point mesh.
 */
struct IrreducibleKMesh {
  std::array<int, 3> mesh{};
  std::array<int, 3> is_shift{};
  /// Fractional k-point coordinates in reciprocal lattice units.
  std::vector<std::array<double, 3>> kpoints;
  /// Normalized integration weights summing to 1.0.
  std::vector<double> weights;
  /// Unnormalized integer multiplicity of each irreducible k-point.
  std::vector<int> multiplicities;
  int total_grid_points{0};
};

/**
 * @brief Stateless crystallographic symmetry service backed by vendored spglib.
 */
class SymmetryService {
public:
  /**
   * @brief Analyzes the space-group symmetry of a periodic cell.
   * @param[in] cell Periodic simulation cell containing at least one atom.
   * @param[in] symprec Cartesian distance tolerance in Angstroms (default 1e-5).
   * @param[in] angle_tolerance Angle tolerance in degrees (negative = spglib default).
   * @return SymmetryDataset on success, or an error message on failure.
   */
  [[nodiscard]] static std::expected<SymmetryDataset, std::string>
  analyze(const Cell &cell, double symprec = 1e-5, double angle_tolerance = -1.0);

  /**
   * @brief Finds the standardized primitive cell of a periodic structure.
   * @param[in] cell Input simulation cell.
   * @param[in] symprec Cartesian distance tolerance in Angstroms.
   * @param[in] angle_tolerance Angle tolerance in degrees (negative = spglib default).
   * @return Primitive Cell on success, or an error message on failure.
   */
  [[nodiscard]] static std::expected<Cell, std::string>
  findPrimitive(const Cell &cell, double symprec = 1e-5, double angle_tolerance = -1.0);

  /**
   * @brief Standardizes a cell to either conventional or primitive setting.
   * @param[in] cell Input simulation cell.
   * @param[in] to_primitive True for primitive cell, false for conventional cell.
   * @param[in] no_idealize True to preserve input distortions, false to idealize.
   * @param[in] symprec Cartesian distance tolerance in Angstroms.
   * @param[in] angle_tolerance Angle tolerance in degrees (negative = spglib default).
   * @return Standardized Cell on success, or an error message on failure.
   */
  [[nodiscard]] static std::expected<Cell, std::string>
  standardizeCell(const Cell &cell, bool to_primitive = false, bool no_idealize = false,
                  double symprec = 1e-5, double angle_tolerance = -1.0);

  /**
   * @brief Applies Niggli lattice reduction to the cell while preserving atomic coordinates.
   * @param[in] cell Input simulation cell.
   * @param[in] eps Numerical tolerance for Niggli reduction.
   * @return Niggli-reduced Cell on success, or an error message on failure.
   */
  [[nodiscard]] static std::expected<Cell, std::string> niggliReduce(const Cell &cell,
                                                                     double eps = 1e-5);

  /**
   * @brief Computes the symmetry-reduced irreducible k-point mesh.
   * @param[in] cell Input simulation cell.
   * @param[in] mesh Monkhorst-Pack grid divisions {nx, ny, nz} (all > 0).
   * @param[in] is_shift Grid shift flags (0 = Gamma-centered, 1 = half-shifted).
   * @param[in] is_time_reversal Include time-reversal symmetry (k -> -k).
   * @param[in] symprec Cartesian distance tolerance in Angstroms.
   * @return IrreducibleKMesh on success, or an error message on failure.
   */
  [[nodiscard]] static std::expected<IrreducibleKMesh, std::string>
  getIrreducibleKMesh(const Cell &cell, const std::array<int, 3> &mesh,
                      const std::array<int, 3> &is_shift = {0, 0, 0}, bool is_time_reversal = true,
                      double symprec = 1e-5);

  /**
   * @brief Classifies the crystal system from an international space-group number (1..230).
   * @param[in] spacegroup_number Space-group number in [1, 230].
   * @return Corresponding CrystalSystem.
   */
  [[nodiscard]] static CrystalSystem classifyCrystalSystem(int spacegroup_number) noexcept;

  /**
   * @brief Classifies the 3D Bravais lattice from space-group number and Hermann-Mauguin symbol.
   * @param[in] spacegroup_number Space-group number in [1, 230].
   * @param[in] international_symbol Hermann-Mauguin symbol (e.g. "Fd-3m", "R-3m").
   * @return Corresponding BravaisLattice.
   */
  [[nodiscard]] static BravaisLattice
  classifyBravaisLattice(int spacegroup_number, std::string_view international_symbol) noexcept;

  /**
   * @brief Converts a CrystalSystem enum to a human-readable string.
   */
  [[nodiscard]] static std::string_view toString(CrystalSystem system) noexcept;

  /**
   * @brief Converts a BravaisLattice enum to a human-readable string (e.g. "cF", "hR").
   */
  [[nodiscard]] static std::string_view toString(BravaisLattice lattice) noexcept;
};

} // namespace correlation::core::symmetry
