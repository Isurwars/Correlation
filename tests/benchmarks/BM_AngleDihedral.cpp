/**
 * @file BM_AngleDihedral.cpp
 * @brief Microbenchmarks for Plane-Angle (PAD) and Dihedral-Angle (DAD) distributions.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "CrystalTestHelper.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "calculators/spatial/DADCalculator.hpp"
#include "calculators/spatial/PADCalculator.hpp"
#include "core/Cell.hpp"
#include "math/Precision.hpp"

#include <benchmark/benchmark.h>
#include <memory>

using correlation::real_t;

namespace correlation::benchmarks {

namespace {

correlation::analysis::BondCutoffMatrix makeCutoffMatrix(real_t min_sq, real_t max_sq) {
  correlation::analysis::BondCutoffMatrix matrix(1);
  matrix[0][0] = correlation::analysis::BondCutoffRange{
      .min_sq = min_sq,
      .max_sq = max_sq,
  };
  return matrix;
}

void benchPADMidCell(benchmark::State &state) {
  // 6x6x6 FCC supercell (864 atoms, CN=12 -> 57,024 angles)
  const auto cell = std::make_shared<const core::Cell>(
      testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 6, 6, 6));
  const real_t cutoff = 3.0;
  const auto bond_cutoffs = makeCutoffMatrix(0.0, cutoff * cutoff);

  for ([[maybe_unused]] auto const iter : state) {
    state.PauseTiming();
    const analysis::StructureAnalyzer analyzer(cell, cutoff, bond_cutoffs, true);
    state.ResumeTiming();

    const auto hists =
        calculators::PADCalculator::calculate(*cell, &analyzer, static_cast<real_t>(1.0));
    benchmark::DoNotOptimize(hists.size());
    benchmark::ClobberMemory();
  }
  state.SetItemsProcessed(state.iterations() * static_cast<int64_t>(cell->atomCount()));
}

void benchPADLargeCell(benchmark::State &state) {
  // 12x12x12 FCC supercell (6,912 atoms, CN=12 -> 456,192 angles)
  const auto cell = std::make_shared<const core::Cell>(
      testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 12, 12, 12));
  const real_t cutoff = 3.0;
  const auto bond_cutoffs = makeCutoffMatrix(0.0, cutoff * cutoff);

  for ([[maybe_unused]] auto const iter : state) {
    state.PauseTiming();
    const analysis::StructureAnalyzer analyzer(cell, cutoff, bond_cutoffs, true);
    state.ResumeTiming();

    const auto hists =
        calculators::PADCalculator::calculate(*cell, &analyzer, static_cast<real_t>(1.0));
    benchmark::DoNotOptimize(hists.size());
    benchmark::ClobberMemory();
  }
  state.SetItemsProcessed(state.iterations() * static_cast<int64_t>(cell->atomCount()));
}

void benchDADMidCell(benchmark::State &state) {
  // 5x5x5 FCC supercell (500 atoms, CN=12 -> ~360k dihedrals)
  const auto cell = std::make_shared<const core::Cell>(
      testing::crystals::createFCCCell(static_cast<real_t>(3.61), "Cu", 5, 5, 5));
  const real_t cutoff = 3.0;
  const auto bond_cutoffs = makeCutoffMatrix(0.0, cutoff * cutoff);

  for ([[maybe_unused]] auto const iter : state) {
    state.PauseTiming();
    const analysis::StructureAnalyzer analyzer(cell, cutoff, bond_cutoffs, true);
    state.ResumeTiming();

    const auto hists =
        calculators::DADCalculator::calculate(*cell, &analyzer, static_cast<real_t>(2.0));
    benchmark::DoNotOptimize(hists.size());
    benchmark::ClobberMemory();
  }
  state.SetItemsProcessed(state.iterations() * static_cast<int64_t>(cell->atomCount()));
}

} // namespace

BENCHMARK(benchPADMidCell);
BENCHMARK(benchPADLargeCell);
BENCHMARK(benchDADMidCell);

} // namespace correlation::benchmarks
