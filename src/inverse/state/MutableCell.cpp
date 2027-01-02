/**
 * @file MutableCell.cpp
 * @brief Implementation of MutableCell for drift-free double-precision SoA RMC state.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/state/MutableCell.hpp"

#include <cmath>
#include <limits>
#include <utility>

namespace correlation::inverse {

namespace {

constexpr double ORTHO_TOLERANCE = 1e-10;
constexpr double MIN_VOLUME = 1e-9;

[[nodiscard]] math::Matrix3<double> toDoubleMatrix(const math::Matrix3<real_t> &mat) noexcept {
  math::Vector3<double> const col0{static_cast<double>(mat[0].x()), static_cast<double>(mat[0].y()),
                                   static_cast<double>(mat[0].z())};
  math::Vector3<double> const col1{static_cast<double>(mat[1].x()), static_cast<double>(mat[1].y()),
                                   static_cast<double>(mat[1].z())};
  math::Vector3<double> const col2{static_cast<double>(mat[2].x()), static_cast<double>(mat[2].y()),
                                   static_cast<double>(mat[2].z())};
  return {col0, col1, col2};
}

[[nodiscard]] bool detectOrthorhombic(const math::Matrix3<double> &lat) noexcept {
  const bool off_diag_zero =
      std::abs(lat[0].y()) < ORTHO_TOLERANCE && std::abs(lat[0].z()) < ORTHO_TOLERANCE &&
      std::abs(lat[1].x()) < ORTHO_TOLERANCE && std::abs(lat[1].z()) < ORTHO_TOLERANCE &&
      std::abs(lat[2].x()) < ORTHO_TOLERANCE && std::abs(lat[2].y()) < ORTHO_TOLERANCE;
  const bool diag_pos =
      lat[0].x() > ORTHO_TOLERANCE && lat[1].y() > ORTHO_TOLERANCE && lat[2].z() > ORTHO_TOLERANCE;
  return off_diag_zero && diag_pos;
}

[[nodiscard]] std::array<double, 3> computePerpendicularWidths(const math::Matrix3<double> &lat,
                                                               double volume) noexcept {
  const double eps = std::numeric_limits<double>::epsilon();
  const double norm_bc = math::norm(math::cross(lat[1], lat[2]));
  const double norm_ac = math::norm(math::cross(lat[0], lat[2]));
  const double norm_ab = math::norm(math::cross(lat[0], lat[1]));
  return {
      (norm_bc > eps) ? (volume / norm_bc) : 0.0,
      (norm_ac > eps) ? (volume / norm_ac) : 0.0,
      (norm_ab > eps) ? (volume / norm_ab) : 0.0,
  };
}

[[nodiscard]] double wrapUnit(double val) noexcept {
  double wrapped = val - std::floor(val);
  if (wrapped >= 1.0) {
    wrapped = 0.0;
  }
  return wrapped;
}

} // namespace

std::expected<MutableCell, InverseError> MutableCell::fromCell(const core::Cell &cell) {
  if (cell.isEmpty()) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::EmptyCell,
        .message = "Cannot create MutableCell from an empty Cell.",
    });
  }

  const math::Matrix3<double> lat = toDoubleMatrix(cell.latticeVectors());
  const double vol = math::determinant(lat);
  if (!std::isfinite(vol) || vol <= MIN_VOLUME) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "Cell volume must be positive and finite.",
    });
  }

  MutableCell out;
  out.lattice_ = lat;
  out.inv_lattice_ = math::invert(lat);
  out.volume_ = vol;
  out.perp_widths_ = computePerpendicularWidths(lat, vol);
  out.is_orthorhombic_ = detectOrthorhombic(lat);

  const auto &elements = cell.elements();
  out.element_symbols_.reserve(elements.size());
  for (const auto &elem : elements) {
    out.element_symbols_.push_back(elem.symbol);
  }
  out.species_counts_.assign(elements.size(), 0);

  const std::size_t atom_count = cell.atomCount();
  out.x_.resize(atom_count);
  out.y_.resize(atom_count);
  out.z_.resize(atom_count);
  out.species_.resize(atom_count);

  const auto atoms = cell.atomSpan();
  for (std::size_t i = 0; i < atom_count; ++i) {
    const auto &pos = atoms[i].position();
    const auto wrapped = out.wrapPosition(
        {static_cast<double>(pos.x()), static_cast<double>(pos.y()), static_cast<double>(pos.z())});
    out.x_[i] = wrapped[0];
    out.y_[i] = wrapped[1];
    out.z_[i] = wrapped[2];

    const int elem_id = atoms[i].elementId();
    if (elem_id < 0 || static_cast<std::size_t>(elem_id) >= elements.size()) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "Atom has out-of-range element ID.",
      });
    }
    const auto species_id = static_cast<std::uint16_t>(elem_id);
    out.species_[i] = species_id;
    ++out.species_counts_[species_id];
  }

  return out;
}

core::Cell MutableCell::toCell() const {
  const math::Vector3<real_t> vec_a{static_cast<real_t>(lattice_[0].x()),
                                    static_cast<real_t>(lattice_[0].y()),
                                    static_cast<real_t>(lattice_[0].z())};
  const math::Vector3<real_t> vec_b{static_cast<real_t>(lattice_[1].x()),
                                    static_cast<real_t>(lattice_[1].y()),
                                    static_cast<real_t>(lattice_[1].z())};
  const math::Vector3<real_t> vec_c{static_cast<real_t>(lattice_[2].x()),
                                    static_cast<real_t>(lattice_[2].y()),
                                    static_cast<real_t>(lattice_[2].z())};
  core::Cell cell(vec_a, vec_b, vec_c);
  for (std::size_t i = 0; i < x_.size(); ++i) {
    const math::Vector3<real_t> pos{static_cast<real_t>(x_[i]), static_cast<real_t>(y_[i]),
                                    static_cast<real_t>(z_[i])};
    cell.addAtom(element_symbols_[species_[i]], pos);
  }
  return cell;
}

std::array<double, 3> MutableCell::toFractional(std::array<double, 3> pos) const noexcept {
  if (is_orthorhombic_) {
    return {
        wrapUnit(pos[0] * inv_lattice_[0].x()),
        wrapUnit(pos[1] * inv_lattice_[1].y()),
        wrapUnit(pos[2] * inv_lattice_[2].z()),
    };
  }
  const math::Vector3<double> frac = inv_lattice_ * math::Vector3<double>{pos[0], pos[1], pos[2]};
  return {wrapUnit(frac.x()), wrapUnit(frac.y()), wrapUnit(frac.z())};
}

std::array<double, 3> MutableCell::wrapPosition(std::array<double, 3> pos) const noexcept {
  const auto frac = toFractional(pos);
  if (is_orthorhombic_) {
    return {
        frac[0] * lattice_[0].x(),
        frac[1] * lattice_[1].y(),
        frac[2] * lattice_[2].z(),
    };
  }
  const math::Vector3<double> cart = lattice_ * math::Vector3<double>{frac[0], frac[1], frac[2]};
  return {cart.x(), cart.y(), cart.z()};
}

std::array<double, 3> MutableCell::minImageVector(std::array<double, 3> pos_a,
                                                  std::array<double, 3> pos_b) const noexcept {
  const double delta_x = pos_b[0] - pos_a[0];
  const double delta_y = pos_b[1] - pos_a[1];
  const double delta_z = pos_b[2] - pos_a[2];
  if (is_orthorhombic_) {
    const double len_x = lattice_[0].x();
    const double len_y = lattice_[1].y();
    const double len_z = lattice_[2].z();
    return {
        delta_x - (len_x * std::round(delta_x * inv_lattice_[0].x())),
        delta_y - (len_y * std::round(delta_y * inv_lattice_[1].y())),
        delta_z - (len_z * std::round(delta_z * inv_lattice_[2].z())),
    };
  }
  math::Vector3<double> frac = inv_lattice_ * math::Vector3<double>{delta_x, delta_y, delta_z};
  frac.x() -= std::round(frac.x());
  frac.y() -= std::round(frac.y());
  frac.z() -= std::round(frac.z());
  math::Vector3<double> best = lattice_ * frac;
  double best_sq = math::dot(best, best);
  const auto &v_a = lattice_[0];
  const auto &v_b = lattice_[1];
  const auto &v_c = lattice_[2];
  for (int sx = -1; sx <= 1; ++sx) {
    for (int sy = -1; sy <= 1; ++sy) {
      for (int sz = -1; sz <= 1; ++sz) {
        if (sx == 0 && sy == 0 && sz == 0) {
          continue;
        }
        const math::Vector3<double> cand = best + (static_cast<double>(sx) * v_a) +
                                           (static_cast<double>(sy) * v_b) +
                                           (static_cast<double>(sz) * v_c);
        const double cand_sq = math::dot(cand, cand);
        if (cand_sq < best_sq) {
          best_sq = cand_sq;
          best = cand;
        }
      }
    }
  }
  return {best.x(), best.y(), best.z()};
}

double MutableCell::minImageDistanceSq(std::array<double, 3> pos_a,
                                       std::array<double, 3> pos_b) const noexcept {
  const auto delta = minImageVector(pos_a, pos_b);
  return (delta[0] * delta[0]) + (delta[1] * delta[1]) + (delta[2] * delta[2]);
}

void MutableCell::applyMove(const MoveProposal &move) noexcept {
  if (move.is_swap) {
    std::swap(species_[move.atom_index], species_[move.swap_partner]);
    return;
  }
  x_[move.atom_index] = move.new_pos[0];
  y_[move.atom_index] = move.new_pos[1];
  z_[move.atom_index] = move.new_pos[2];
}

} // namespace correlation::inverse
