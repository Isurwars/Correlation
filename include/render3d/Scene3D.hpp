/**
 * @file Scene3D.hpp
 * @brief Scene graph and geometric instances (atoms, bonds, lattice lines) for 3D visualization.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/AnalysisTypes.hpp"
#include "core/Cell.hpp"
#include "render3d/ElementColors.hpp"
#include <array>
#include <memory>
#include <span>
#include <vector>

namespace correlation::render3d {

/**
 * @struct AtomInstance
 * @brief Visual instance of an atom for 3D rendering.
 */
struct AtomInstance {
  math::Vector3<float> position; ///< World coordinates (Angstroms).
  float radius{0.5F};            ///< Visualization radius (Angstroms).
  float covalent_radius{0.75F};  ///< Physical covalent radius for bonding (Angstroms).
  RgbaColor color;               ///< CPK element color.
  uint32_t id{0};                ///< Atom index or identifier.
  uint32_t element_id{0};        ///< Element pool ID for BondCutoffMatrix lookup.
  int atomic_number{0};          ///< Atomic number (Z).

  // Phase Search Halo and styling attributes
  RgbaColor halo_color{.r = 0, .g = 0, .b = 0, .a = 0}; ///< a == 0 denotes no halo
  float halo_radius_ratio{2.70F};                       ///< Expansion over visual radius
  float dim_factor{1.0F};                               ///< 1.0 = normal, 0.3 = ghosted
};

/**
 * @struct BondInstance
 * @brief Visual instance of a covalent or ionic bond connecting two atoms.
 */
struct BondInstance {
  math::Vector3<float> start; ///< Starting atom position.
  math::Vector3<float> end;   ///< Ending atom position.
  float radius{0.12F};        ///< Cylinder visual radius.
  RgbaColor color;            ///< Starting half-bond color (start atom CPK color).
  RgbaColor color_end{};   ///< Ending half-bond color (end atom CPK color; alpha 0 = match color).
  float split_ratio{0.5F}; ///< Normalized [0, 1] transition point from color to color_end.
};

/**
 * @enum RepresentationPreset
 * @brief High-level visual representation presets for atomic structures.
 */
enum class RepresentationPreset : std::uint8_t {
  BallAndStick = 0, ///< Standard covalent-scaled balls (0.35x) + bond cylinders.
  SpaceFilling = 1, ///< Van der Waals / covalent space-filling spheres (1.0x), bonds hidden.
  Licorice = 2,     ///< Uniform-radius sticks and nodes highlighting network topology.
  Polyhedra = 3,    ///< Ball-and-stick augmented with shaded coordination polyhedra.
};

/**
 * @struct PolyhedronFace
 * @brief Single triangular face of a coordination polyhedron for 3D visualization.
 */
struct PolyhedronFace {
  std::array<math::Vector3<float>, 3> vertices; ///< Triangle corner positions (Angstroms).
  math::Vector3<float> normal;                  ///< Outward unit surface normal.
  RgbaColor color;                              ///< Translucent face RGBA tint.
};

/**
 * @struct LineSegment
 * @brief 3D line segment for wireframe rendering (e.g. simulation box boundaries).
 */
struct LineSegment {
  math::Vector3<float> start; ///< Starting vertex.
  math::Vector3<float> end;   ///< Ending vertex.
  RgbaColor color;            ///< Line color.
};

/**
 * @struct PropertyColoringOptions
 * @brief Parameter bundle configuring colormap mapping from a PropertyColumn onto Scene3D atoms.
 */
struct PropertyColoringOptions {
  float min_val{0.0F};        ///< Lower bound mapped to LUT index 0 (auto-range if min >= max).
  float max_val{0.0F};        ///< Upper bound mapped to LUT index 255.
  int component{-1};          ///< Component index for multi-component columns, or -1 for norm.
  bool apply_to_halos{false}; ///< True to color AtomInstance::halo_color instead of base color.
  float halo_intensity{0.85F}; ///< Alpha multiplier in [0.0, 1.0] when apply_to_halos is true.
};

/**
 * @class Scene3D
 * @brief Aggregates atomic coordinates, bonds, and unit cell wireframes for rendering.
 */
class Scene3D {
public:
  Scene3D() = default;

  /**
   * @brief Constructs a Scene3D from a simulation Cell.
   * @param[in] cell Atomic cell containing lattice and atoms.
   * @param[in] bond_cutoff_scale Scaling multiplier for covalent radius cutoff.
   * @param[in] generate_bonds Flag enabling covalent bond detection.
   * @param[in] in_cell Flag enabling in-cell coordinate folding and periodic boundary clipped
   * bonds.
   * @return Shared pointer to initialized Scene3D.
   */
  [[nodiscard]] static std::shared_ptr<Scene3D>
  fromCell(const core::Cell &cell, double bond_cutoff_scale = 1.05, bool generate_bonds = true,
           bool in_cell = false, const analysis::BondCutoffMatrix *bond_cutoffs = nullptr);

  /**
   * @brief Clears all geometry in the scene.
   */
  void clear() noexcept;

  /**
   * @brief Gets mutable collection of atom visualization instances in the scene.
   * @return Mutable reference to atom instances.
   */
  [[nodiscard]] std::vector<AtomInstance> &atoms() noexcept { return atoms_; }

  /**
   * @brief Gets the collection of atom visualization instances in the scene.
   * @return Immutable reference to atom instances.
   */
  [[nodiscard]] const std::vector<AtomInstance> &atoms() const noexcept { return atoms_; }

  /**
   * @brief Gets the collection of bond cylinders in the scene.
   * @return Immutable reference to bond instances.
   */
  [[nodiscard]] const std::vector<BondInstance> &bonds() const noexcept { return bonds_; }

  /**
   * @brief Gets the unit cell boundary line segments for wireframe rendering.
   * @return Immutable reference to unit cell lines.
   */
  [[nodiscard]] const std::vector<LineSegment> &unitCellLines() const noexcept {
    return unit_cell_lines_;
  }

  /**
   * @brief Gets 3D overlay guide line segments (e.g. distance/angle measurement ruler).
   * @return Immutable reference to overlay guide lines.
   */
  [[nodiscard]] const std::vector<LineSegment> &guideLines() const noexcept { return guide_lines_; }

  /**
   * @brief Replaces the 3D overlay guide line segments.
   * @param[in] lines New guide lines.
   */
  void setGuideLines(std::vector<LineSegment> lines) noexcept { guide_lines_ = std::move(lines); }

  /**
   * @brief Gets translucent coordination polyhedron triangular faces.
   * @return Immutable reference to polyhedron faces.
   */
  [[nodiscard]] const std::vector<PolyhedronFace> &polyhedra() const noexcept { return polyhedra_; }

  /**
   * @brief Replaces coordination polyhedron faces in the scene.
   * @param[in] faces New triangular polyhedron faces.
   */
  void setPolyhedra(std::vector<PolyhedronFace> faces) noexcept { polyhedra_ = std::move(faces); }

  /**
   * @brief Applies a visual representation preset to atom and bond radii in-place.
   * @param[in] preset Target representation style.
   */
  void applyRepresentationPreset(RepresentationPreset preset) noexcept;

  /**
   * @brief Gets the minimum 3D coordinate bounding box limits.
   * @return Vector of minimum x, y, z coordinates.
   */
  [[nodiscard]] const math::Vector3<float> &boundsMin() const noexcept { return bounds_min_; }

  /**
   * @brief Gets the maximum 3D coordinate bounding box limits.
   * @return Vector of maximum x, y, z coordinates.
   */
  [[nodiscard]] const math::Vector3<float> &boundsMax() const noexcept { return bounds_max_; }

  /**
   * @brief Checks whether in-cell PBC coordinate wrapping is currently active.
   * @return True if in-cell mode is enabled.
   */
  [[nodiscard]] bool inCell() const noexcept { return in_cell_; }

  /**
   * @brief Sets whether in-cell PBC coordinate wrapping is active.
   * @param[in] in_cell True to enable in-cell folding and boundary clipping.
   */
  void setInCell(bool in_cell) noexcept { in_cell_ = in_cell; }

  /**
   * @brief Checks if the scene has valid unit cell lattice vectors.
   * @return True if lattice vectors define a positive simulation volume.
   */
  [[nodiscard]] bool hasLattice() const noexcept { return has_lattice_; }

  /**
   * @brief Gets the 3x3 direct lattice vectors matrix.
   * @return Constant reference to lattice matrix.
   */
  [[nodiscard]] const math::Matrix3<real_t> &latticeVectors() const noexcept {
    return lattice_vectors_;
  }

  /**
   * @brief Gets the 3x3 inverse lattice vectors matrix.
   * @return Constant reference to inverse lattice matrix.
   */
  [[nodiscard]] const math::Matrix3<real_t> &inverseLatticeVectors() const noexcept {
    return inv_lattice_vectors_;
  }

  /**
   * @brief Appends an atom visualization instance to the scene.
   * @param[in] atom Visual atom definition.
   */
  void addAtom(const AtomInstance &atom);

  /**
   * @brief Appends a bond cylinder to the scene.
   * @param[in] bond Visual bond definition.
   */
  void addBond(const BondInstance &bond);

  /**
   * @brief Appends a wireframe line segment to the scene.
   * @param[in] line Line segment definition.
   */
  void addUnitCellLine(const LineSegment &line);

  /**
   * @brief Updates atomic positions and unit cell in-place from a new Cell snapshot.
   * @param[in] cell New simulation snapshot.
   * @param[in] recompute_bonds If true, recalculates bond pairs.
   * @param[in] bond_cutoff_scale Scaling multiplier for cutoff.
   * @param[in] in_cell Flag enabling in-cell coordinate folding and periodic boundary clipped
   * bonds.
   * @return True if update succeeded without rebuilding the scene graph.
   */
  bool updateFromCell(const core::Cell &cell, bool recompute_bonds = false,
                      double bond_cutoff_scale = 1.05, bool in_cell = false,
                      const analysis::BondCutoffMatrix *bond_cutoffs = nullptr);

  /**
   * @brief Recomputes covalent bonds for current atomic coordinates.
   * @param[in] bond_cutoff_scale Scaling multiplier for covalent radius fallback cutoff.
   * @param[in] in_cell Flag enabling periodic minimum image convention and boundary clipping.
   * @param[in] bond_cutoffs Optional pairwise BondCutoffMatrix overriding covalent fallback.
   */
  void recomputeBonds(double bond_cutoff_scale = 1.05, bool in_cell = false,
                      const analysis::BondCutoffMatrix *bond_cutoffs = nullptr);

  /**
   * @brief Fast in-place update of atom coordinates from Cell atoms vector.
   * @param[in] cell_atoms Source atom list.
   * @param[in] in_cell Whether to wrap coordinates into [0, 1) fractional box.
   */
  void updateAtomPositions(const std::vector<core::Atom> &cell_atoms, bool in_cell = false);

  /**
   * @brief Sets the uniform scaling factor applied to covalent radii for ball visualization.
   * @param[in] atom_scale Multiplier in [0.05, 2.0] (default 0.35).
   */
  void setAtomScale(float atom_scale) noexcept;

  /**
   * @brief Gets the current uniform scaling factor for atom visualization radii.
   * @return Active atom radius scale multiplier.
   */
  [[nodiscard]] float atomScale() const noexcept { return atom_scale_; }

  /**
   * @brief Sets the uniform cylinder radius for bond visualization in Angstroms.
   * @param[in] bond_radius Cylinder radius in [0.02, 0.40] (default 0.12).
   */
  void setBondRadius(float bond_radius) noexcept;

  /**
   * @brief Gets the current bond cylinder radius in Angstroms.
   * @return Active bond radius.
   */
  [[nodiscard]] float bondRadius() const noexcept { return bond_radius_; }

  /**
   * @brief Recomputes axis-aligned bounding box from atoms and unit cell vertices.
   */
  void updateBounds() noexcept;

  /**
   * @brief Builds a visual-only periodic supercell tiled rep_a x rep_b x rep_c along lattice
   * vectors.
   * @param[in] rep_a Repetitions along lattice vector a (clamped to >= 1).
   * @param[in] rep_b Repetitions along lattice vector b (clamped to >= 1).
   * @param[in] rep_c Repetitions along lattice vector c (clamped to >= 1).
   * @param[in] max_atoms Soft safety cap on total replicated atom instances.
   * @return Shared pointer to replicated Scene3D preserving halos, colors, and visibility.
   */
  [[nodiscard]] std::shared_ptr<Scene3D> buildVisualSupercell(int rep_a, int rep_b, int rep_c,
                                                              std::size_t max_atoms = 250000) const;

  /**
   * @brief Maps a per-atom PropertyColumn onto atom sphere colors or phase halos via a 256-entry
   * colormap LUT.
   * @param[in] column Per-atom PropertyColumn (must have rowCount() >= atoms().size()).
   * @param[in] lut 256-entry precomputed RGBA colormap LUT (e.g., ColormapService::getLut).
   * @param[in] opts Mapping bounds, component index, and halo mode options.
   */
  void applyPropertyColoring(const core::PropertyColumn &column,
                             std::span<const RgbaColor, 256> lut,
                             const PropertyColoringOptions &opts = {});

private:
  std::vector<AtomInstance> atoms_;
  std::vector<BondInstance> bonds_;
  std::vector<LineSegment> unit_cell_lines_;
  std::vector<LineSegment> guide_lines_;
  std::vector<PolyhedronFace> polyhedra_;
  math::Vector3<float> bounds_min_{0.0F, 0.0F, 0.0F};
  math::Vector3<float> bounds_max_{0.0F, 0.0F, 0.0F};

  math::Matrix3<real_t> lattice_vectors_;
  math::Matrix3<real_t> inv_lattice_vectors_;
  float atom_scale_{0.35F};
  float bond_radius_{0.12F};
  bool has_lattice_{false};
  bool in_cell_{false};
};

} // namespace correlation::render3d
