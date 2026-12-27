/**
 * @file StructureBuilders.cpp
 * @brief Implementation of supercell, slab, defect, amorphous, and strain-series builders.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders/StructureBuilders.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>
#include <random>
#include <string>
#include <vector>

namespace correlation::builders {

namespace {

constexpr double AVOGADRO_NUMBER = 6.02214076e23;
constexpr double ANG3_TO_CM3 = 1e-24;

[[nodiscard]] int det3x3(const std::array<std::array<int, 3>, 3> &mat) noexcept {
  return mat[0][0] * (mat[1][1] * mat[2][2] - mat[1][2] * mat[2][1]) -
         mat[0][1] * (mat[1][0] * mat[2][2] - mat[1][2] * mat[2][0]) +
         mat[0][2] * (mat[1][0] * mat[2][1] - mat[1][1] * mat[2][0]);
}

[[nodiscard]] std::array<int, 3> reduceMiller(const std::array<int, 3> &miller) noexcept {
  const int gcd_ab = std::gcd(std::abs(miller[0]), std::abs(miller[1]));
  const int gcd_all = std::gcd(gcd_ab, std::abs(miller[2]));
  if (gcd_all <= 1) {
    return miller;
  }
  return {miller[0] / gcd_all, miller[1] / gcd_all, miller[2] / gcd_all};
}

[[nodiscard]] std::array<std::array<int, 3>, 3>
buildSlabBasisMatrix(const std::array<int, 3> &miller) {
  const int h_idx = miller[0];
  const int k_idx = miller[1];
  const int l_idx = miller[2];

  // Two linearly independent integer vectors orthogonal to (h, k, l):
  std::array<int, 3> vec1{};
  std::array<int, 3> vec2{};
  if (h_idx != 0) {
    vec1 = {-k_idx, h_idx, 0};
    vec2 = {-l_idx, 0, h_idx};
  } else if (k_idx != 0) {
    vec1 = {1, 0, 0};
    vec2 = {0, -l_idx, k_idx};
  } else {
    vec1 = {1, 0, 0};
    vec2 = {0, 1, 0};
  }

  vec1 = reduceMiller(vec1);
  vec2 = reduceMiller(vec2);

  // Pick a third integer vector with positive determinant (preferring small norm).
  std::array<int, 3> vec3{h_idx, k_idx, l_idx};
  if (det3x3({vec1, vec2, vec3}) < 0) {
    std::swap(vec1, vec2);
  }
  if (det3x3({vec1, vec2, vec3}) == 0) {
    vec3 = {0, 0, 1};
    if (det3x3({vec1, vec2, vec3}) < 0) {
      std::swap(vec1, vec2);
    }
  }
  return {vec1, vec2, vec3};
}

[[nodiscard]] bool isDuplicateFrac(const std::vector<std::array<double, 3>> &existing,
                                   const std::array<double, 3> &candidate) noexcept {
  constexpr double FRAC_TOL = 1e-4;
  for (const auto &ref : existing) {
    double df0 = candidate[0] - ref[0];
    double df1 = candidate[1] - ref[1];
    double df2 = candidate[2] - ref[2];
    df0 -= std::round(df0);
    df1 -= std::round(df1);
    df2 -= std::round(df2);
    if (std::abs(df0) < FRAC_TOL && std::abs(df1) < FRAC_TOL && std::abs(df2) < FRAC_TOL) {
      return true;
    }
  }
  return false;
}

[[nodiscard]] math::Vector3<real_t> linearComb(const math::Matrix3<real_t> &lat,
                                               const std::array<int, 3> &row) noexcept {
  return lat[0] * static_cast<real_t>(row[0]) + lat[1] * static_cast<real_t>(row[1]) +
         lat[2] * static_cast<real_t>(row[2]);
}

[[nodiscard]] double minDistanceToAtoms(const core::Cell &cell,
                                        const math::Vector3<real_t> &pos) noexcept {
  double best_sq = 1e30;
  for (const auto &atom : cell.atoms()) {
    const auto diff = cell.minimumImage(pos - atom.position());
    const auto dsq = static_cast<double>(math::dot(diff, diff));
    best_sq = std::min(best_sq, dsq);
  }
  return std::sqrt(best_sq);
}

[[nodiscard]] std::pair<std::array<int, 3>, std::array<int, 3>>
computeSupercellBounds(const std::array<std::array<int, 3>, 3> &matrix) noexcept {
  std::array<int, 3> min_b{0, 0, 0};
  std::array<int, 3> max_b{0, 0, 0};
  for (int c0 = 0; c0 <= 1; ++c0) {
    for (int c1 = 0; c1 <= 1; ++c1) {
      for (int c2 = 0; c2 <= 1; ++c2) {
        const int coord_x = c0 * matrix[0][0] + c1 * matrix[1][0] + c2 * matrix[2][0];
        const int coord_y = c0 * matrix[0][1] + c1 * matrix[1][1] + c2 * matrix[2][1];
        const int coord_z = c0 * matrix[0][2] + c1 * matrix[1][2] + c2 * matrix[2][2];
        min_b[0] = std::min(min_b[0], coord_x);
        max_b[0] = std::max(max_b[0], coord_x);
        min_b[1] = std::min(min_b[1], coord_y);
        max_b[1] = std::max(max_b[1], coord_y);
        min_b[2] = std::min(min_b[2], coord_z);
        max_b[2] = std::max(max_b[2], coord_z);
      }
    }
  }
  return {min_b, max_b};
}

void addShiftedAtomsToSupercell(const core::Cell &cell, const math::Vector3<real_t> &shift,
                                core::Cell &supercell,
                                std::vector<std::array<double, 3>> &placed_fracs) {
  for (const auto &atom : cell.atoms()) {
    const math::Vector3<real_t> cart = atom.position() + shift;
    const auto frac = supercell.inverseLatticeVectors() * cart;
    const double frac_x = static_cast<double>(frac.x()) - std::floor(static_cast<double>(frac.x()));
    const double frac_y = static_cast<double>(frac.y()) - std::floor(static_cast<double>(frac.y()));
    const double frac_z = static_cast<double>(frac.z()) - std::floor(static_cast<double>(frac.z()));
    const std::array<double, 3> wrapped{frac_x, frac_y, frac_z};
    if (!isDuplicateFrac(placed_fracs, wrapped)) {
      placed_fracs.push_back(wrapped);
      const math::Vector3<real_t> wrapped_cart =
          supercell.latticeVectors() *
          math::Vector3<real_t>{static_cast<real_t>(frac_x), static_cast<real_t>(frac_y),
                                static_cast<real_t>(frac_z)};
      supercell.addAtom(atom.element().symbol, wrapped_cart);
    }
  }
}

} // namespace

std::expected<core::Cell, std::string>
SupercellBuilder::build(const core::Cell &cell, const std::array<std::array<int, 3>, 3> &matrix) {
  if (cell.isEmpty()) {
    return std::unexpected("SupercellBuilder: input cell is empty.");
  }
  const int det_val = det3x3(matrix);
  if (det_val <= 0) {
    return std::unexpected("SupercellBuilder: transformation matrix determinant must be > 0.");
  }

  const auto &lat = cell.latticeVectors();
  const math::Vector3<real_t> vec_a = linearComb(lat, matrix[0]);
  const math::Vector3<real_t> vec_b = linearComb(lat, matrix[1]);
  const math::Vector3<real_t> vec_c = linearComb(lat, matrix[2]);

  core::Cell supercell(vec_a, vec_b, vec_c);
  supercell.reserveAtoms(cell.atomCount() * static_cast<size_t>(det_val));

  const auto [min_b, max_b] = computeSupercellBounds(matrix);
  std::vector<std::array<double, 3>> placed_fracs;
  placed_fracs.reserve(cell.atomCount() * static_cast<size_t>(det_val));

  for (int ix = min_b[0] - 1; ix <= max_b[0] + 1; ++ix) {
    for (int iy = min_b[1] - 1; iy <= max_b[1] + 1; ++iy) {
      for (int iz = min_b[2] - 1; iz <= max_b[2] + 1; ++iz) {
        const math::Vector3<real_t> shift =
            lat[0] * static_cast<real_t>(ix) + lat[1] * static_cast<real_t>(iy) +
            lat[2] * static_cast<real_t>(iz);
        addShiftedAtomsToSupercell(cell, shift, supercell, placed_fracs);
      }
    }
  }

  return supercell;
}

std::expected<core::Cell, std::string> SlabBuilder::build(const core::Cell &bulk_cell,
                                                          const SlabSpec &spec) {
  if (bulk_cell.isEmpty()) {
    return std::unexpected("SlabBuilder: bulk cell is empty.");
  }
  if (spec.miller[0] == 0 && spec.miller[1] == 0 && spec.miller[2] == 0) {
    return std::unexpected("SlabBuilder: Miller indices cannot all be zero.");
  }
  if (spec.layers < 1 || spec.vacuum_a < 0.0) {
    return std::unexpected("SlabBuilder: layers must be >= 1 and vacuum_a >= 0.");
  }

  const auto oriented_mat = buildSlabBasisMatrix(reduceMiller(spec.miller));
  auto oriented_res = SupercellBuilder::build(bulk_cell, oriented_mat);
  if (!oriented_res) {
    return std::unexpected(oriented_res.error());
  }

  const core::Cell stacked = oriented_res->replicate(1, 1, spec.layers);
  const auto &lat = stacked.latticeVectors();
  const math::Vector3<real_t> vec_a = lat[0];
  const math::Vector3<real_t> vec_b = lat[1];
  const math::Vector3<real_t> vec_c = lat[2];
  const auto c_len = static_cast<double>(math::norm(vec_c));
  const double scale_c = (c_len + spec.vacuum_a) / c_len;
  const math::Vector3<real_t> vac_c = vec_c * static_cast<real_t>(scale_c);

  core::Cell slab(vec_a, vec_b, vac_c);
  slab.reserveAtoms(stacked.atomCount());
  const math::Vector3<real_t> center_shift =
      spec.center_slab ? (vec_c * static_cast<real_t>(0.5 * spec.vacuum_a / c_len))
                       : math::Vector3<real_t>{0.0, 0.0, 0.0};

  for (const auto &atom : stacked.atoms()) {
    slab.addAtom(atom.element().symbol, atom.position() + center_shift);
  }
  return slab;
}

std::expected<core::Cell, std::string> DefectBuilder::createVacancy(const core::Cell &cell,
                                                                    size_t atom_index) {
  if (atom_index >= cell.atomCount()) {
    return std::unexpected("DefectBuilder::createVacancy: atom_index out of range.");
  }
  const auto &lat = cell.latticeVectors();
  core::Cell out(lat[0], lat[1], lat[2]);
  out.reserveAtoms(cell.atomCount() - 1U);
  for (size_t idx = 0; idx < cell.atomCount(); ++idx) {
    if (idx != atom_index) {
      out.addAtom(cell.atoms()[idx].element().symbol, cell.atoms()[idx].position());
    }
  }
  return out;
}

std::expected<core::Cell, std::string> DefectBuilder::substituteAtom(const core::Cell &cell,
                                                                     size_t atom_index,
                                                                     std::string_view new_symbol) {
  if (atom_index >= cell.atomCount() || new_symbol.empty()) {
    return std::unexpected("DefectBuilder::substituteAtom: invalid atom_index or empty symbol.");
  }
  const auto &lat = cell.latticeVectors();
  core::Cell out(lat[0], lat[1], lat[2]);
  out.reserveAtoms(cell.atomCount());
  for (size_t idx = 0; idx < cell.atomCount(); ++idx) {
    const std::string_view sym =
        (idx == atom_index) ? new_symbol : std::string_view(cell.atoms()[idx].element().symbol);
    out.addAtom(sym, cell.atoms()[idx].position());
  }
  return out;
}

std::expected<core::Cell, std::string>
DefectBuilder::insertInterstitial(const core::Cell &cell, std::string_view symbol,
                                  const std::array<double, 3> &frac_coords) {
  if (symbol.empty()) {
    return std::unexpected("DefectBuilder::insertInterstitial: empty element symbol.");
  }
  core::Cell out = cell;
  const math::Vector3<real_t> frac{static_cast<real_t>(frac_coords[0]),
                                   static_cast<real_t>(frac_coords[1]),
                                   static_cast<real_t>(frac_coords[2])};
  out.addAtom(symbol, out.latticeVectors() * frac);
  return out;
}

std::expected<core::Cell, std::string>
DefectBuilder::insertOptimalInterstitial(const core::Cell &cell, std::string_view symbol,
                                         int grid_div) {
  if (cell.isEmpty() || symbol.empty() || grid_div < 2) {
    return std::unexpected("DefectBuilder::insertOptimalInterstitial: invalid inputs.");
  }

  double best_dist = -1.0;
  std::array<double, 3> best_frac{0.5, 0.5, 0.5};
  const double inv_div = 1.0 / static_cast<double>(grid_div);

  for (int ix = 0; ix < grid_div; ++ix) {
    for (int iy = 0; iy < grid_div; ++iy) {
      for (int iz = 0; iz < grid_div; ++iz) {
        const std::array<double, 3> frac{static_cast<double>(ix) * inv_div,
                                         static_cast<double>(iy) * inv_div,
                                         static_cast<double>(iz) * inv_div};
        const math::Vector3<real_t> cart =
            cell.latticeVectors() *
            math::Vector3<real_t>{static_cast<real_t>(frac[0]), static_cast<real_t>(frac[1]),
                                  static_cast<real_t>(frac[2])};
        const double dist = minDistanceToAtoms(cell, cart);
        if (dist > best_dist) {
          best_dist = dist;
          best_frac = frac;
        }
      }
    }
  }

  return insertInterstitial(cell, symbol, best_frac);
}

std::expected<core::Cell, std::string> AmorphousBuilder::build(const AmorphousSpec &spec) {
  if (spec.composition.empty() || spec.target_density_g_cm3 <= 0.0 || spec.min_distance_a < 0.0) {
    return std::unexpected("AmorphousBuilder: invalid composition, density, or min_distance.");
  }

  double total_mass_amu = 0.0;
  std::vector<std::string> atom_queue;
  for (const auto &[symbol, count] : spec.composition) {
    if (count <= 0) {
      return std::unexpected("AmorphousBuilder: species count must be > 0.");
    }
    const double mass = physics::getAtomicMass(symbol);
    total_mass_amu += mass * static_cast<double>(count);
    for (int idx = 0; idx < count; ++idx) {
      atom_queue.push_back(symbol);
    }
  }

  const double volume_a3 =
      total_mass_amu / (AVOGADRO_NUMBER * spec.target_density_g_cm3 * ANG3_TO_CM3);
  const double box_len = std::cbrt(volume_a3);
  core::Cell cell({static_cast<real_t>(box_len), static_cast<real_t>(box_len),
                   static_cast<real_t>(box_len), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.reserveAtoms(atom_queue.size());

  std::mt19937_64 rng(spec.seed);
  std::uniform_real_distribution<double> dist_unit(0.0, 1.0);

  for (const auto &symbol : atom_queue) {
    bool placed = false;
    for (int attempt = 0; attempt < spec.max_attempts_per_atom; ++attempt) {
      const math::Vector3<real_t> pos{static_cast<real_t>(dist_unit(rng) * box_len),
                                      static_cast<real_t>(dist_unit(rng) * box_len),
                                      static_cast<real_t>(dist_unit(rng) * box_len)};
      if (cell.isEmpty() || minDistanceToAtoms(cell, pos) >= spec.min_distance_a) {
        cell.addAtom(symbol, pos);
        placed = true;
        break;
      }
    }
    if (!placed) {
      return std::unexpected("AmorphousBuilder: failed to place atom '" + symbol +
                             "' without violating min_distance_a.");
    }
  }

  return cell;
}

std::expected<core::Cell, std::string>
StrainSeriesBuilder::applyStrainTensor(const core::Cell &cell,
                                       const std::array<std::array<double, 3>, 3> &strain) {
  if (cell.isEmpty()) {
    return std::unexpected("StrainSeriesBuilder: input cell is empty.");
  }

  const auto transform_vec = [&](const math::Vector3<real_t> &vec) {
    const auto vec_x = static_cast<double>(vec.x());
    const auto vec_y = static_cast<double>(vec.y());
    const auto vec_z = static_cast<double>(vec.z());
    return math::Vector3<real_t>{
        static_cast<real_t>((1.0 + strain[0][0]) * vec_x + strain[0][1] * vec_y +
                            strain[0][2] * vec_z),
        static_cast<real_t>(strain[1][0] * vec_x + (1.0 + strain[1][1]) * vec_y +
                            strain[1][2] * vec_z),
        static_cast<real_t>(strain[2][0] * vec_x + strain[2][1] * vec_y +
                            (1.0 + strain[2][2]) * vec_z),
    };
  };

  const auto &lat = cell.latticeVectors();
  core::Cell strained(transform_vec(lat[0]), transform_vec(lat[1]), transform_vec(lat[2]));
  strained.reserveAtoms(cell.atomCount());
  for (const auto &atom : cell.atoms()) {
    const auto frac = cell.inverseLatticeVectors() * atom.position();
    strained.addAtom(atom.element().symbol, strained.latticeVectors() * frac);
  }
  return strained;
}

std::expected<std::vector<std::pair<double, core::Cell>>, std::string>
StrainSeriesBuilder::buildEosSeries(const core::Cell &cell, double max_strain, int num_points) {
  if (cell.isEmpty() || num_points < 2 || max_strain <= 0.0 || max_strain >= 0.5) {
    return std::unexpected("StrainSeriesBuilder::buildEosSeries: invalid parameters.");
  }

  std::vector<std::pair<double, core::Cell>> series;
  series.reserve(static_cast<size_t>(num_points));

  for (int idx = 0; idx < num_points; ++idx) {
    const double frac_t = static_cast<double>(idx) / static_cast<double>(num_points - 1);
    const double eps = -max_strain + 2.0 * max_strain * frac_t;
    const std::array<std::array<double, 3>, 3> iso_strain{{
        {eps, 0.0, 0.0},
        {0.0, eps, 0.0},
        {0.0, 0.0, eps},
    }};
    auto strained = applyStrainTensor(cell, iso_strain);
    if (!strained) {
      return std::unexpected(strained.error());
    }
    series.emplace_back(eps, std::move(*strained));
  }
  return series;
}

} // namespace correlation::builders
