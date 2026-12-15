/**
 * @file RandomBoxPacker.cpp
 * @brief Implementation of periodic random-packed cubic box generator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/state/RandomBoxPacker.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <random>
#include <vector>

namespace correlation::inverse {

namespace {

struct PlacedAtom {
  std::array<double, 3> pos{0.0, 0.0, 0.0};
  std::size_t species{0};
};

[[nodiscard]] std::expected<std::size_t, InverseError> validateSpec(const PackingSpec &spec) {
  if (spec.composition.empty()) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "PackingSpec composition must not be empty.",
    });
  }
  if (!std::isfinite(spec.number_density) || spec.number_density <= 0.0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "PackingSpec number_density must be positive.",
    });
  }
  const std::size_t num_species = spec.composition.size();
  if (spec.min_distances.size() != num_species * num_species) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "PackingSpec min_distances must have size S*S.",
    });
  }
  for (const double dist : spec.min_distances) {
    if (!std::isfinite(dist) || dist < 0.0) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "PackingSpec min_distances must be finite and >= 0.",
      });
    }
  }

  std::size_t total_atoms = 0;
  for (const auto &[symbol, count] : spec.composition) {
    if (symbol.empty()) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::InvalidConfiguration,
          .message = "Element symbol in PackingSpec must not be empty.",
      });
    }
    total_atoms += count;
  }
  if (total_atoms == 0) {
    return std::unexpected(InverseError{
        .code = InverseErrorCode::InvalidConfiguration,
        .message = "PackingSpec total atom count must be positive.",
    });
  }
  return total_atoms;
}

[[nodiscard]] double cubicMinDistSq(std::array<double, 3> pos_a, std::array<double, 3> pos_b,
                                    double box_len, double inv_len) noexcept {
  double delta_x = pos_b[0] - pos_a[0];
  double delta_y = pos_b[1] - pos_a[1];
  double delta_z = pos_b[2] - pos_a[2];
  delta_x -= box_len * std::round(delta_x * inv_len);
  delta_y -= box_len * std::round(delta_y * inv_len);
  delta_z -= box_len * std::round(delta_z * inv_len);
  return (delta_x * delta_x) + (delta_y * delta_y) + (delta_z * delta_z);
}

class CubicPackGrid {
public:
  CubicPackGrid(double box_len, double max_rmin) : box_len_(box_len), inv_len_(1.0 / box_len) {
    dim_ = (max_rmin > 0.0 && box_len > max_rmin)
               ? std::max(1, static_cast<int>(std::floor(box_len / max_rmin)))
               : 1;
    bins_.resize(static_cast<std::size_t>(dim_) * static_cast<std::size_t>(dim_) *
                 static_cast<std::size_t>(dim_));
  }

  [[nodiscard]] bool hasOverlap(std::array<double, 3> candidate, std::size_t species_id,
                                const std::vector<PlacedAtom> &placed,
                                const std::vector<double> &rmin_sq,
                                std::size_t num_species) const noexcept {
    const auto [cell_x, cell_y, cell_z] = toCoords(candidate);
    const int off_min = (dim_ >= 3) ? -1 : 0;
    const int off_max = (dim_ >= 3) ? 1 : (dim_ - 1);

    for (int off_x = off_min; off_x <= off_max; ++off_x) {
      const int idx_x = wrap(cell_x + off_x);
      for (int off_y = off_min; off_y <= off_max; ++off_y) {
        const int idx_y = wrap(cell_y + off_y);
        for (int off_z = off_min; off_z <= off_max; ++off_z) {
          const int idx_z = wrap(cell_z + off_z);
          for (const std::size_t idx : bins_[linear(idx_x, idx_y, idx_z)]) {
            const auto &other = placed[idx];
            const double thresh = rmin_sq[(species_id * num_species) + other.species];
            if (cubicMinDistSq(candidate, other.pos, box_len_, inv_len_) < thresh) {
              return true;
            }
          }
        }
      }
    }
    return false;
  }

  void insert(std::size_t atom_idx, std::array<double, 3> pos) {
    const auto [cell_x, cell_y, cell_z] = toCoords(pos);
    bins_[linear(cell_x, cell_y, cell_z)].push_back(atom_idx);
  }

private:
  [[nodiscard]] int wrap(int idx) const noexcept {
    if (idx < 0) {
      return idx + dim_;
    }
    if (idx >= dim_) {
      return idx - dim_;
    }
    return idx;
  }

  [[nodiscard]] std::array<int, 3> toCoords(std::array<double, 3> pos) const noexcept {
    const double scale = static_cast<double>(dim_) * inv_len_;
    return {
        std::clamp(static_cast<int>(pos[0] * scale), 0, dim_ - 1),
        std::clamp(static_cast<int>(pos[1] * scale), 0, dim_ - 1),
        std::clamp(static_cast<int>(pos[2] * scale), 0, dim_ - 1),
    };
  }

  [[nodiscard]] std::size_t linear(int idx_x, int idx_y, int idx_z) const noexcept {
    return ((static_cast<std::size_t>(idx_x) * static_cast<std::size_t>(dim_)) +
            static_cast<std::size_t>(idx_y)) *
               static_cast<std::size_t>(dim_) +
           static_cast<std::size_t>(idx_z);
  }

  double box_len_{1.0};
  double inv_len_{1.0};
  int dim_{1};
  std::vector<std::vector<std::size_t>> bins_;
};

[[nodiscard]] std::vector<std::size_t> buildPlacementOrder(const PackingSpec &spec) {
  const std::size_t num_species = spec.composition.size();
  std::vector<std::size_t> species_order(num_species);
  for (std::size_t idx = 0; idx < species_order.size(); ++idx) {
    species_order[idx] = idx;
  }
  std::ranges::sort(species_order, [&](std::size_t lhs, std::size_t rhs) {
    return spec.min_distances[(lhs * num_species) + lhs] >
           spec.min_distances[(rhs * num_species) + rhs];
  });

  std::vector<std::size_t> atoms_to_place;
  for (const std::size_t species_id : species_order) {
    atoms_to_place.insert(atoms_to_place.end(), spec.composition[species_id].second, species_id);
  }
  return atoms_to_place;
}

} // namespace

std::expected<core::Cell, InverseError> packRandomBox(const PackingSpec &spec) {
  const auto total_expected = validateSpec(spec);
  if (!total_expected) {
    return std::unexpected(total_expected.error());
  }
  const std::size_t total_atoms = *total_expected;
  const std::size_t num_species = spec.composition.size();

  const double volume = static_cast<double>(total_atoms) / spec.number_density;
  const double box_len = std::cbrt(volume);

  std::vector<double> rmin_sq(num_species * num_species, 0.0);
  double max_rmin = 0.0;
  for (std::size_t i = 0; i < num_species; ++i) {
    for (std::size_t j = 0; j < num_species; ++j) {
      const double dist = std::max(spec.min_distances[(i * num_species) + j],
                                   spec.min_distances[(j * num_species) + i]);
      rmin_sq[(i * num_species) + j] = dist * dist;
      max_rmin = std::max(max_rmin, dist);
    }
  }

  CubicPackGrid grid(box_len, max_rmin);
  std::vector<PlacedAtom> placed;
  placed.reserve(total_atoms);

  std::mt19937_64 rng(spec.seed);
  std::uniform_real_distribution<double> uniform(0.0, box_len);
  const auto atoms_to_place = buildPlacementOrder(spec);

  for (const std::size_t species_id : atoms_to_place) {
    bool inserted = false;
    for (std::size_t attempt = 0; attempt < spec.max_attempts_per_atom; ++attempt) {
      const std::array<double, 3> cand{uniform(rng), uniform(rng), uniform(rng)};
      if (!grid.hasOverlap(cand, species_id, placed, rmin_sq, num_species)) {
        const std::size_t idx = placed.size();
        placed.push_back({.pos = cand, .species = species_id});
        grid.insert(idx, cand);
        inserted = true;
        break;
      }
    }
    if (!inserted) {
      return std::unexpected(InverseError{
          .code = InverseErrorCode::PackingFailed,
          .message =
              "Failed to place atom within max_attempts_per_atom; density or r_min too high.",
      });
    }
  }

  const auto len_real = static_cast<real_t>(box_len);
  core::Cell cell({len_real, static_cast<real_t>(0.0), static_cast<real_t>(0.0)},
                  {static_cast<real_t>(0.0), len_real, static_cast<real_t>(0.0)},
                  {static_cast<real_t>(0.0), static_cast<real_t>(0.0), len_real});

  for (std::size_t sp_idx = 0; sp_idx < num_species; ++sp_idx) {
    const auto &symbol = spec.composition[sp_idx].first;
    for (const auto &atom : placed) {
      if (atom.species == sp_idx) {
        cell.addAtom(symbol, {static_cast<real_t>(atom.pos[0]), static_cast<real_t>(atom.pos[1]),
                              static_cast<real_t>(atom.pos[2])});
      }
    }
  }
  return cell;
}

} // namespace correlation::inverse
