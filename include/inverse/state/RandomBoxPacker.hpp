/**
 * @file RandomBoxPacker.hpp
 * @brief Periodic random-packed amorphous box generator honoring r_min^{ab} constraints.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "inverse/InverseError.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>
#include <utility>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Specification for generating an initial random-packed cubic periodic box.
 */
struct PackingSpec {
  std::vector<std::pair<std::string, std::size_t>> composition; ///< {symbol, count} per species.
  double number_density{0.0};        ///< Target number density in atoms / Angstrom^3.
  std::vector<double> min_distances; ///< Flattened S x S symmetric matrix of r_min (Angstroms).
  std::uint64_t seed{42};            ///< Deterministic RNG seed.
  std::size_t max_attempts_per_atom{10'000}; ///< Rejection-sampling budget per atom.
};

/**
 * @brief Generates a cubic periodic Cell with atoms placed randomly while respecting r_min^{ab}.
 * @param spec Composition, density, and minimum approach distance matrix.
 * @return Packed core::Cell on success, or InverseError if parameters are invalid or packing fails.
 */
[[nodiscard]] std::expected<core::Cell, InverseError> packRandomBox(const PackingSpec &spec);

} // namespace correlation::inverse
