/**
 * @file SteinhardtInternal.hpp
 * @brief Internal spherical-harmonic vectors and invariant kernel declarations for
 * SteinhardtCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/order/SteinhardtCalculator.hpp"
#include "core/NeighborGraph.hpp"
#include "math/Precision.hpp"

#include <array>
#include <complex>
#include <cstddef>
#include <utility>
#include <vector>

namespace correlation::calculators::steinhardt_detail {

struct GlobalSteinhardtFactors {
  real_t global_q4_factor;
  real_t global_q6_factor;
};

struct AtomHarmonicVectors {
  std::array<std::complex<real_t>, 9> q4m{};
  std::array<std::complex<real_t>, 13> q6m{};
  bool has_neighbors{false};
};

[[nodiscard]] AtomHarmonicVectors
computeHarmonicVectors(size_t atom_idx, const correlation::core::NeighborGraph &neighbor_graph);

[[nodiscard]] SteinhardtCalculator::SingleAtomSteinhardt
computeSingleAtomInvariants(const AtomHarmonicVectors &vecs, GlobalSteinhardtFactors factors);

[[nodiscard]] std::pair<real_t, real_t> computeLechnerDellagoAveraged(
    size_t atom_idx, const correlation::core::NeighborGraph &neighbor_graph,
    const std::vector<AtomHarmonicVectors> &all_vecs, GlobalSteinhardtFactors factors);

} // namespace correlation::calculators::steinhardt_detail
