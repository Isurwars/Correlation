/**
 * @file Scene3D.cpp
 * @brief Core Scene3D geometry container, cell conversion, bounds, presets, and visual supercell.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "render3d/Scene3D.hpp"
#include "render3d/detail/Scene3DBondBuilders.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <memory>
#include <utility>
#include <vector>

namespace correlation::render3d {

using scene_detail::extractAtoms;
using scene_detail::extractBonds;
using scene_detail::extractInCellBonds;
using scene_detail::extractUnitCellLines;

void Scene3D::clear() noexcept {
  atoms_.clear();
  bonds_.clear();
  unit_cell_lines_.clear();
  guide_lines_.clear();
  polyhedra_.clear();
  meshes_.clear();
  arrows_.clear();
  annotations_.clear();
  color_legend_ = ColorLegendOverlay{};
  slice_plane_ = SlicePlaneConfig{};
  bounds_min_ = math::Vector3<float>(0.0F, 0.0F, 0.0F);
  bounds_max_ = math::Vector3<float>(0.0F, 0.0F, 0.0F);
  has_lattice_ = false;
  in_cell_ = false;
}

void Scene3D::addAtom(const AtomInstance &atom) { atoms_.push_back(atom); }

void Scene3D::addBond(const BondInstance &bond) { bonds_.push_back(bond); }

void Scene3D::addUnitCellLine(const LineSegment &line) { unit_cell_lines_.push_back(line); }

void Scene3D::setAtomScale(float atom_scale) noexcept {
  atom_scale_ = std::clamp(atom_scale, 0.05F, 2.0F);
  for (auto &atom : atoms_) {
    atom.radius = atom.covalent_radius * atom_scale_;
  }
}

void Scene3D::setBondRadius(float bond_radius) noexcept {
  bond_radius_ = std::clamp(bond_radius, 0.02F, 0.40F);
  for (auto &bond : bonds_) {
    bond.radius = bond_radius_;
  }
}

void Scene3D::updateBounds() noexcept {
  if (atoms_.empty() && unit_cell_lines_.empty()) {
    bounds_min_ = math::Vector3<float>(-5.0F, -5.0F, -5.0F);
    bounds_max_ = math::Vector3<float>(5.0F, 5.0F, 5.0F);
    return;
  }

  float min_x = 1e9F;
  float min_y = 1e9F;
  float min_z = 1e9F;
  float max_x = -1e9F;
  float max_y = -1e9F;
  float max_z = -1e9F;

  for (const auto &atom : atoms_) {
    min_x = std::min(min_x, atom.position.x() - atom.radius);
    min_y = std::min(min_y, atom.position.y() - atom.radius);
    min_z = std::min(min_z, atom.position.z() - atom.radius);
    max_x = std::max(max_x, atom.position.x() + atom.radius);
    max_y = std::max(max_y, atom.position.y() + atom.radius);
    max_z = std::max(max_z, atom.position.z() + atom.radius);
  }

  for (const auto &line : unit_cell_lines_) {
    min_x = std::min({min_x, line.start.x(), line.end.x()});
    min_y = std::min({min_y, line.start.y(), line.end.y()});
    min_z = std::min({min_z, line.start.z(), line.end.z()});
    max_x = std::max({max_x, line.start.x(), line.end.x()});
    max_y = std::max({max_y, line.start.y(), line.end.y()});
    max_z = std::max({max_z, line.start.z(), line.end.z()});
  }

  bounds_min_ = math::Vector3<float>(min_x, min_y, min_z);
  bounds_max_ = math::Vector3<float>(max_x, max_y, max_z);
}

void Scene3D::updateAtomPositions(const std::vector<core::Atom> &cell_atoms, bool in_cell) {
  in_cell_ = in_cell;
  const auto update_count = std::min(atoms_.size(), cell_atoms.size());
  for (std::size_t i = 0; i < update_count; ++i) {
    auto pos = cell_atoms[i].position();
    if (in_cell_ && has_lattice_) {
      math::Vector3<real_t> frac_pos = inv_lattice_vectors_ * pos;
      frac_pos.x() -= std::floor(frac_pos.x());
      frac_pos.y() -= std::floor(frac_pos.y());
      frac_pos.z() -= std::floor(frac_pos.z());
      pos = lattice_vectors_ * frac_pos;
    }
    atoms_[i].position = math::Vector3<float>(pos);
  }
}

void Scene3D::recomputeBonds(double bond_cutoff_scale, bool in_cell,
                             const analysis::BondCutoffMatrix *bond_cutoffs) {
  in_cell_ = in_cell;
  bonds_.clear();
  if (in_cell_ && has_lattice_) {
    extractInCellBonds(atoms_, lattice_vectors_, inv_lattice_vectors_, bond_cutoff_scale,
                       bond_radius_, bond_cutoffs, bonds_);
  } else {
    extractBonds(atoms_, bond_cutoff_scale, bond_radius_, bond_cutoffs, bonds_);
  }
}

bool Scene3D::updateFromCell(const core::Cell &cell, bool recompute_bonds, double bond_cutoff_scale,
                             bool in_cell, const analysis::BondCutoffMatrix *bond_cutoffs) {
  lattice_vectors_ = cell.latticeVectors();
  inv_lattice_vectors_ = cell.inverseLatticeVectors();
  has_lattice_ = (cell.volume() > 1e-4);
  in_cell_ = in_cell;

  const auto &cell_atoms = cell.atoms();
  if (atoms_.size() != cell_atoms.size()) {
    unit_cell_lines_.clear();
    atoms_.clear();
    bonds_.clear();
    extractUnitCellLines(lattice_vectors_, unit_cell_lines_);
    extractAtoms(cell_atoms, lattice_vectors_, inv_lattice_vectors_, has_lattice_, in_cell_,
                 atom_scale_, atoms_);
    if (recompute_bonds) {
      recomputeBonds(bond_cutoff_scale, in_cell_, bond_cutoffs);
    }
    updateBounds();
    return false;
  }

  updateAtomPositions(cell_atoms, in_cell_);

  unit_cell_lines_.clear();
  extractUnitCellLines(lattice_vectors_, unit_cell_lines_);

  if (recompute_bonds) {
    recomputeBonds(bond_cutoff_scale, in_cell_, bond_cutoffs);
  }

  updateBounds();
  return true;
}

std::shared_ptr<Scene3D> Scene3D::fromCell(const core::Cell &cell, double bond_cutoff_scale,
                                           bool generate_bonds, bool in_cell,
                                           const analysis::BondCutoffMatrix *bond_cutoffs) {
  auto scene = std::make_shared<Scene3D>();
  scene->lattice_vectors_ = cell.latticeVectors();
  scene->inv_lattice_vectors_ = cell.inverseLatticeVectors();
  scene->has_lattice_ = (cell.volume() > 1e-4);
  scene->in_cell_ = in_cell;

  extractUnitCellLines(scene->lattice_vectors_, scene->unit_cell_lines_);
  extractAtoms(cell.atoms(), scene->lattice_vectors_, scene->inv_lattice_vectors_,
               scene->has_lattice_, scene->in_cell_, scene->atom_scale_, scene->atoms_);

  if (generate_bonds) {
    scene->recomputeBonds(bond_cutoff_scale, scene->in_cell_, bond_cutoffs);
  }

  scene->updateBounds();
  return scene;
}

void Scene3D::applyRepresentationPreset(RepresentationPreset preset) noexcept {
  switch (preset) {
  case RepresentationPreset::SpaceFilling:
    atom_scale_ = 1.0F;
    for (auto &atom : atoms_) {
      atom.radius = std::max(0.25F, atom.covalent_radius * atom_scale_);
    }
    break;
  case RepresentationPreset::Licorice:
    atom_scale_ = 0.22F;
    bond_radius_ = 0.16F;
    for (auto &atom : atoms_) {
      atom.radius = 0.16F;
    }
    for (auto &bond : bonds_) {
      bond.radius = bond_radius_;
    }
    break;
  case RepresentationPreset::Polyhedra:
    atom_scale_ = 0.30F;
    bond_radius_ = 0.10F;
    for (auto &atom : atoms_) {
      atom.radius = std::max(0.15F, atom.covalent_radius * atom_scale_);
    }
    for (auto &bond : bonds_) {
      bond.radius = bond_radius_;
    }
    break;
  case RepresentationPreset::BallAndStick:
  default:
    atom_scale_ = 0.35F;
    bond_radius_ = 0.12F;
    for (auto &atom : atoms_) {
      atom.radius = std::max(0.15F, atom.covalent_radius * atom_scale_);
    }
    for (auto &bond : bonds_) {
      bond.radius = bond_radius_;
    }
    break;
  }
}

namespace {

void appendShiftedGeometry(const std::vector<AtomInstance> &src_atoms,
                           const std::vector<BondInstance> &src_bonds,
                           const std::vector<PolyhedronFace> &src_polyhedra,
                           const math::Vector3<float> &shift, std::vector<AtomInstance> &dst_atoms,
                           std::vector<BondInstance> &dst_bonds,
                           std::vector<PolyhedronFace> &dst_polyhedra) {
  for (const auto &atom : src_atoms) {
    AtomInstance copy = atom;
    copy.position = atom.position + shift;
    dst_atoms.push_back(copy);
  }
  for (const auto &bond : src_bonds) {
    BondInstance copy = bond;
    copy.start = bond.start + shift;
    copy.end = bond.end + shift;
    dst_bonds.push_back(copy);
  }
  for (const auto &face : src_polyhedra) {
    PolyhedronFace copy = face;
    for (auto &vert : copy.vertices) {
      vert = vert + shift;
    }
    dst_polyhedra.push_back(copy);
  }
}

} // namespace

std::shared_ptr<Scene3D> Scene3D::buildVisualSupercell(int rep_a, int rep_b, int rep_c,
                                                       std::size_t max_atoms) const {
  const int rep_x = std::clamp(rep_a, 1, 3);
  const int rep_y = std::clamp(rep_b, 1, 3);
  const int rep_z = std::clamp(rep_c, 1, 3);
  if ((rep_x == 1 && rep_y == 1 && rep_z == 1) || !has_lattice_ || atoms_.empty()) {
    return std::make_shared<Scene3D>(*this);
  }

  auto result = std::make_shared<Scene3D>();
  result->lattice_vectors_ = lattice_vectors_;
  result->inv_lattice_vectors_ = inv_lattice_vectors_;
  result->has_lattice_ = has_lattice_;
  result->in_cell_ = in_cell_;
  result->atom_scale_ = atom_scale_;
  result->bond_radius_ = bond_radius_;
  result->guide_lines_ = guide_lines_;

  const math::Vector3<float> vec_a(lattice_vectors_[0]);
  const math::Vector3<float> vec_b(lattice_vectors_[1]);
  const math::Vector3<float> vec_c(lattice_vectors_[2]);

  const std::size_t total_cells = static_cast<std::size_t>(rep_x) *
                                  static_cast<std::size_t>(rep_y) * static_cast<std::size_t>(rep_z);
  const std::size_t target_atoms = std::min(atoms_.size() * total_cells, max_atoms);
  result->atoms_.reserve(target_atoms);
  result->bonds_.reserve(bonds_.size() * total_cells);

  for (int ix = 0; ix < rep_x; ++ix) {
    for (int iy = 0; iy < rep_y; ++iy) {
      for (int iz = 0; iz < rep_z; ++iz) {
        if (result->atoms_.size() + atoms_.size() > max_atoms && !result->atoms_.empty()) {
          continue;
        }
        const math::Vector3<float> shift = vec_a * static_cast<float>(ix) +
                                           vec_b * static_cast<float>(iy) +
                                           vec_c * static_cast<float>(iz);
        appendShiftedGeometry(atoms_, bonds_, polyhedra_, shift, result->atoms_, result->bonds_,
                              result->polyhedra_);
      }
    }
  }

  // Render supercell outer bounding wireframe
  math::Matrix3<real_t> super_lattice = lattice_vectors_;
  for (std::size_t col = 0; col < 3; ++col) {
    super_lattice[0][col] *= static_cast<real_t>(rep_x);
    super_lattice[1][col] *= static_cast<real_t>(rep_y);
    super_lattice[2][col] *= static_cast<real_t>(rep_z);
  }
  extractUnitCellLines(super_lattice, result->unit_cell_lines_);
  result->updateBounds();
  return result;
}

void Scene3D::addMesh(MeshInstance mesh) { meshes_.push_back(std::move(mesh)); }

void Scene3D::addArrow(const ArrowInstance &arrow) { arrows_.push_back(arrow); }

void Scene3D::addAtomLabels(const core::Cell &cell, std::span<const std::size_t> atom_indices) {
  const auto &atoms = cell.atoms();
  for (const std::size_t idx : atom_indices) {
    if (idx >= atoms.size()) {
      continue;
    }
    const auto &atom = atoms[idx];
    const auto pos = atom.position();
    ViewportAnnotation label{};
    label.kind = ViewportAnnotation::Kind::TextLabel;
    label.world_position = {static_cast<float>(pos.x()), static_cast<float>(pos.y()),
                            static_cast<float>(pos.z())};
    label.text = atom.element().symbol + " #" + std::to_string(idx);
    annotations_.push_back(std::move(label));
  }
}

void Scene3D::addTrajectoryLines(const core::Trajectory &trajectory,
                                 std::span<const std::size_t> atom_indices, std::size_t max_frames,
                                 RgbaColor color, bool unwrap_pbc) {
  const auto &frames = trajectory.getFrames();
  const std::size_t nframes = std::min(frames.size(), max_frames);
  if (nframes < 2U) {
    return;
  }
  const std::size_t natoms = frames.front().atomCount();
  std::vector<std::size_t> targets;
  if (atom_indices.empty()) {
    targets.resize(natoms);
    for (std::size_t idx = 0U; idx < natoms; ++idx) {
      targets[idx] = idx;
    }
  } else {
    targets.assign(atom_indices.begin(), atom_indices.end());
  }

  for (const std::size_t atom_idx : targets) {
    if (atom_idx >= natoms) {
      continue;
    }
    auto cur_pos = frames[0].atoms()[atom_idx].position();
    math::Vector3<double> unwrapped{static_cast<double>(cur_pos.x()),
                                    static_cast<double>(cur_pos.y()),
                                    static_cast<double>(cur_pos.z())};
    for (std::size_t f_idx = 1U; f_idx < nframes; ++f_idx) {
      if (atom_idx >= frames[f_idx].atomCount()) {
        break;
      }
      const auto next_raw = frames[f_idx].atoms()[atom_idx].position();
      const auto prev_raw = frames[f_idx - 1U].atoms()[atom_idx].position();
      const math::Vector3<float> seg_start{static_cast<float>(unwrapped.x()),
                                           static_cast<float>(unwrapped.y()),
                                           static_cast<float>(unwrapped.z())};
      if (unwrap_pbc) {
        const auto delta = frames[f_idx].minimumImage(next_raw - prev_raw);
        unwrapped.x() += static_cast<double>(delta.x());
        unwrapped.y() += static_cast<double>(delta.y());
        unwrapped.z() += static_cast<double>(delta.z());
      } else {
        unwrapped = {static_cast<double>(next_raw.x()), static_cast<double>(next_raw.y()),
                     static_cast<double>(next_raw.z())};
      }
      const math::Vector3<float> seg_end{static_cast<float>(unwrapped.x()),
                                         static_cast<float>(unwrapped.y()),
                                         static_cast<float>(unwrapped.z())};
      guide_lines_.push_back(LineSegment{.start = seg_start, .end = seg_end, .color = color});
    }
  }
}

} // namespace correlation::render3d
