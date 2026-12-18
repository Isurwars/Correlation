// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

/**
 * @file EdgeCaseMatrixTests.cpp
 * @brief Systematic edge-case and pathological-input matrix across all registered calculators.
 */

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/scattering/StructureFactorCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "math/Precision.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <exception>
#include <gtest/gtest.h>
#include <ranges>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>

namespace correlation::testing {

namespace {

using correlation::real_t;
using correlation::analysis::AnalysisSettings;
using correlation::analysis::BondCutoffMatrix;
using correlation::analysis::DistributionFunctions;
using correlation::calculators::CalculatorFactory;
using correlation::calculators::StructureFactorCalculator;
using correlation::core::Cell;
using correlation::core::Trajectory;

void assertAllHistogramsFinite(const DistributionFunctions &dists, std::string_view calc_name,
                               std::string_view scenario) {
  for (const auto &[hist_name, hist] : dists.getAllHistograms()) {
    const bool bins_finite =
        std::ranges::all_of(hist.bins, [](real_t val) { return std::isfinite(val); });
    EXPECT_TRUE(bins_finite) << scenario << " / " << calc_name << " / " << hist_name
                             << ": non-finite bin coordinate";
    for (const auto &[partial_key, values] : hist.partials) {
      const bool vals_finite =
          std::ranges::all_of(values, [](real_t val) { return std::isfinite(val); });
      EXPECT_TRUE(vals_finite) << scenario << " / " << calc_name << " / " << hist_name << "["
                               << partial_key << "]: non-finite value";
    }
  }
}

AnalysisSettings makeFastEdgeSettings(real_t r_max = static_cast<real_t>(4.0)) {
  AnalysisSettings settings;
  settings.r_max = r_max;
  settings.r_bin_width = static_cast<real_t>(0.25);
  settings.q_max = static_cast<real_t>(4.0);
  settings.q_bin_width = static_cast<real_t>(0.5);
  settings.r_int_max = r_max;
  settings.angle_bin_width = static_cast<real_t>(5.0);
  settings.dihedral_bin_width = static_cast<real_t>(10.0);
  settings.lef_cutoff = r_max;
  return settings;
}

BondCutoffMatrix computeCutoffs(const Cell &cell) {
  if (cell.isEmpty()) {
    return BondCutoffMatrix(0);
  }
  Trajectory traj;
  traj.addFrame(cell);
  traj.precomputeBondCutoffs();
  return traj.getBondCutoffsSQ();
}

void runAllFrameCalculators(const Cell &cell, const AnalysisSettings &settings, real_t cutoff,
                            std::string_view scenario) {
  const auto &calculators = CalculatorFactory::instance().getCalculators();
  ASSERT_FALSE(calculators.empty()) << "No calculators registered in CalculatorFactory";
  const BondCutoffMatrix cutoffs = computeCutoffs(cell);
  const real_t effective_cutoff = cell.isEmpty() ? static_cast<real_t>(0.0) : cutoff;

  for (const auto &calc_ptr : calculators) {
    if (!calc_ptr->isFrameCalculator() || !calc_ptr->isConfigured()) {
      continue;
    }
    const std::string_view calc_name = calc_ptr->getShortName();
    // Frozen-phonon / Eliashberg calculators run 6*N MLIP force displacements per cell
    // and are covered by dedicated FrozenPhononCalculatorTests / EliashbergCalculatorTests.
    if (calc_name == "Phonon" || calc_name == "a2F") {
      continue;
    }
    DistributionFunctions dists(cell, effective_cutoff, cutoffs);
    try {
      calc_ptr->calculateFrame(dists, settings);
    } catch (const std::exception &err) {
      ADD_FAILURE() << scenario << " / " << calc_name << " threw: " << err.what();
      continue;
    } catch (...) {
      ADD_FAILURE() << scenario << " / " << calc_name << " threw unknown exception";
      continue;
    }
    assertAllHistogramsFinite(dists, calc_name, scenario);
  }
}

Cell makeSimpleCubicSmallBox() {
  Cell cell({static_cast<real_t>(6.0), static_cast<real_t>(6.0), static_cast<real_t>(6.0),
             static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  for (int ix = 0; ix < 2; ++ix) {
    for (int iy = 0; iy < 2; ++iy) {
      for (int iz = 0; iz < 2; ++iz) {
        cell.addAtom("Si", {static_cast<real_t>(ix * 3.0), static_cast<real_t>(iy * 3.0),
                            static_cast<real_t>(iz * 3.0)});
      }
    }
  }
  return cell;
}

void runAllTrajectoryCalculators(const Trajectory &traj, const AnalysisSettings &settings,
                                 std::string_view scenario) {
  const auto &calculators = CalculatorFactory::instance().getCalculators();
  ASSERT_FALSE(calculators.empty());
  const Cell seed_cell = traj.getFrameCount() > 0 ? traj.getFrame(0) : makeSimpleCubicSmallBox();
  const BondCutoffMatrix cutoffs = computeCutoffs(seed_cell);

  for (const auto &calc_ptr : calculators) {
    if (!calc_ptr->isTrajectoryCalculator() || !calc_ptr->isConfigured()) {
      continue;
    }
    const std::string_view calc_name = calc_ptr->getShortName();
    DistributionFunctions dists(seed_cell, static_cast<real_t>(3.0), cutoffs);
    try {
      calc_ptr->calculateTrajectory(dists, traj, settings);
    } catch (const std::exception &err) {
      ADD_FAILURE() << scenario << " / " << calc_name << " threw: " << err.what();
      continue;
    } catch (...) {
      ADD_FAILURE() << scenario << " / " << calc_name << " threw unknown exception";
      continue;
    }
    assertAllHistogramsFinite(dists, calc_name, scenario);
  }
}

Cell makeSkewedTriclinicCell() {
  Cell cell({static_cast<real_t>(9.0), static_cast<real_t>(9.5), static_cast<real_t>(10.0),
             static_cast<real_t>(65.0), static_cast<real_t>(75.0), static_cast<real_t>(80.0)});
  for (int ix = 0; ix < 2; ++ix) {
    for (int iy = 0; iy < 2; ++iy) {
      for (int iz = 0; iz < 4; ++iz) {
        const std::string_view symbol = ((ix + iy + iz) % 2 == 0) ? "Si" : "O";
        cell.addAtom(symbol,
                     {static_cast<real_t>(ix * 3.1 + 0.5), static_cast<real_t>(iy * 3.2 + 0.7),
                      static_cast<real_t>(iz * 2.1 + 0.4)});
      }
    }
  }
  cell.wrapPositions();
  return cell;
}

} // namespace

TEST(EdgeCaseMatrixTests, EmptyCellRejectedByDistributionFunctions) {
  const Cell empty_cell({static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                         static_cast<real_t>(10.0), static_cast<real_t>(90.0),
                         static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  EXPECT_THROW((DistributionFunctions{empty_cell}), std::invalid_argument);
}

TEST(EdgeCaseMatrixTests, SingleAtomCellAllFrameCalculators) {
  Cell single_cell({static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                    static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                    static_cast<real_t>(90.0)});
  single_cell.addAtom(
      "Si", {static_cast<real_t>(5.0), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});
  runAllFrameCalculators(single_cell, makeFastEdgeSettings(), static_cast<real_t>(3.0),
                         "SingleAtom");
}

TEST(EdgeCaseMatrixTests, CoincidentAtomsAllFrameCalculators) {
  Cell overlap_cell({static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                     static_cast<real_t>(10.0), static_cast<real_t>(90.0),
                     static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  overlap_cell.addAtom(
      "Si", {static_cast<real_t>(5.0), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});
  overlap_cell.addAtom(
      "Si", {static_cast<real_t>(5.0), static_cast<real_t>(5.0), static_cast<real_t>(5.0)});
  runAllFrameCalculators(overlap_cell, makeFastEdgeSettings(), static_cast<real_t>(3.0),
                         "CoincidentAtoms");
}

TEST(EdgeCaseMatrixTests, CutoffExceedingHalfBoxAllFrameCalculators) {
  const Cell small_cell = makeSimpleCubicSmallBox();
  runAllFrameCalculators(small_cell, makeFastEdgeSettings(static_cast<real_t>(8.0)),
                         static_cast<real_t>(4.5), "CutoffGtHalfBox");
}

TEST(EdgeCaseMatrixTests, StronglySkewedTriclinicCellAllFrameCalculators) {
  const Cell triclinic = makeSkewedTriclinicCell();
  runAllFrameCalculators(triclinic, makeFastEdgeSettings(static_cast<real_t>(4.0)),
                         static_cast<real_t>(3.0), "SkewedTriclinic");
}

TEST(EdgeCaseMatrixTests, EmptyAndSingleFrameTrajectoryCalculators) {
  const AnalysisSettings settings = makeFastEdgeSettings();
  const Trajectory empty_traj;
  runAllTrajectoryCalculators(empty_traj, settings, "EmptyTrajectory");

  Trajectory single_traj;
  single_traj.addFrame(makeSimpleCubicSmallBox());
  runAllTrajectoryCalculators(single_traj, settings, "SingleFrameTrajectory");
}

TEST(EdgeCaseMatrixTests, InvalidParametersRejected) {
  const Cell cell = makeSimpleCubicSmallBox();
  const BondCutoffMatrix cutoffs = computeCutoffs(cell);
  DistributionFunctions dists(cell, static_cast<real_t>(3.0), cutoffs);

  EXPECT_THROW(dists.calculateRDF(
                   {.r_max = static_cast<real_t>(0.0), .r_bin_width = static_cast<real_t>(0.1)}),
               std::invalid_argument);
  EXPECT_THROW(dists.calculateRDF(
                   {.r_max = static_cast<real_t>(3.0), .r_bin_width = static_cast<real_t>(0.0)}),
               std::invalid_argument);
  EXPECT_THROW(dists.calculateRDF(
                   {.r_max = static_cast<real_t>(-2.0), .r_bin_width = static_cast<real_t>(0.1)}),
               std::invalid_argument);
  EXPECT_THROW(dists.calculatePAD(static_cast<real_t>(0.0)), std::invalid_argument);
  EXPECT_THROW(dists.calculatePAD(static_cast<real_t>(-1.0)), std::invalid_argument);
  EXPECT_THROW(dists.calculateXRD({.lambda = static_cast<real_t>(0.0)}), std::invalid_argument);
  EXPECT_THROW(dists.calculateXRD({.theta_min = static_cast<real_t>(60.0),
                                   .theta_max = static_cast<real_t>(30.0)}),
               std::invalid_argument);

  const StructureFactorCalculator sq_calc;
  AnalysisSettings bad_sq;
  bad_sq.q_max = static_cast<real_t>(0.0);
  EXPECT_THROW(sq_calc.calculateFrame(dists, bad_sq), std::invalid_argument);
  bad_sq.q_max = static_cast<real_t>(5.0);
  bad_sq.q_bin_width = static_cast<real_t>(-0.1);
  EXPECT_THROW(sq_calc.calculateFrame(dists, bad_sq), std::invalid_argument);
}

TEST(EdgeCaseMatrixTests, IsolatedZeroNeighborAtomsAllFrameCalculators) {
  Cell sparse_cell({static_cast<real_t>(30.0), static_cast<real_t>(30.0), static_cast<real_t>(30.0),
                    static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                    static_cast<real_t>(90.0)});
  sparse_cell.addAtom(
      "Si", {static_cast<real_t>(2.0), static_cast<real_t>(2.0), static_cast<real_t>(2.0)});
  sparse_cell.addAtom(
      "O", {static_cast<real_t>(12.0), static_cast<real_t>(12.0), static_cast<real_t>(12.0)});
  sparse_cell.addAtom(
      "Si", {static_cast<real_t>(22.0), static_cast<real_t>(22.0), static_cast<real_t>(22.0)});
  sparse_cell.addAtom(
      "O", {static_cast<real_t>(2.0), static_cast<real_t>(15.0), static_cast<real_t>(25.0)});
  runAllFrameCalculators(sparse_cell, makeFastEdgeSettings(static_cast<real_t>(3.0)),
                         static_cast<real_t>(2.0), "IsolatedZeroNeighbors");
}

TEST(EdgeCaseMatrixTests, CollinearAtomsAllFrameCalculators) {
  Cell line_cell({static_cast<real_t>(16.0), static_cast<real_t>(16.0), static_cast<real_t>(16.0),
                  static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  for (int idx = 0; idx < 6; ++idx) {
    line_cell.addAtom(
        (idx % 2 == 0) ? "Si" : "O",
        {static_cast<real_t>(2.0 + idx * 2.0), static_cast<real_t>(8.0), static_cast<real_t>(8.0)});
  }
  runAllFrameCalculators(line_cell, makeFastEdgeSettings(static_cast<real_t>(5.0)),
                         static_cast<real_t>(3.0), "CollinearAtoms");
}

TEST(EdgeCaseMatrixTests, CoplanarAtomsAllFrameCalculators) {
  Cell plane_cell({static_cast<real_t>(14.0), static_cast<real_t>(14.0), static_cast<real_t>(14.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  for (int ix = 0; ix < 3; ++ix) {
    for (int iy = 0; iy < 3; ++iy) {
      plane_cell.addAtom(((ix + iy) % 2 == 0) ? "Si" : "O",
                         {static_cast<real_t>(2.0 + ix * 2.2), static_cast<real_t>(2.0 + iy * 2.2),
                          static_cast<real_t>(7.0)});
    }
  }
  runAllFrameCalculators(plane_cell, makeFastEdgeSettings(static_cast<real_t>(5.0)),
                         static_cast<real_t>(3.0), "CoplanarAtoms");
}

TEST(EdgeCaseMatrixTests, UnwrappedFarOutsideBoxAtomsAllFrameCalculators) {
  Cell unwrapped({static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
                  static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  unwrapped.addAtom("Si", {static_cast<real_t>(-1003.5), static_cast<real_t>(2042.2),
                           static_cast<real_t>(-511.7)});
  unwrapped.addAtom(
      "O", {static_cast<real_t>(1001.2), static_cast<real_t>(-998.1), static_cast<real_t>(500.3)});
  unwrapped.addAtom("Si", {static_cast<real_t>(-1001.4), static_cast<real_t>(2042.5),
                           static_cast<real_t>(-511.2)});
  unwrapped.addAtom(
      "O", {static_cast<real_t>(1002.9), static_cast<real_t>(-996.4), static_cast<real_t>(501.8)});
  runAllFrameCalculators(unwrapped, makeFastEdgeSettings(static_cast<real_t>(4.0)),
                         static_cast<real_t>(3.0), "UnwrappedFarOutsideBox");
}

TEST(EdgeCaseMatrixTests, ExtremeAspectRatioNeedleCellAllFrameCalculators) {
  Cell needle({static_cast<real_t>(36.0), static_cast<real_t>(3.5), static_cast<real_t>(3.5),
               static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  for (int idx = 0; idx < 10; ++idx) {
    needle.addAtom((idx % 2 == 0) ? "Cu" : "Al",
                   {static_cast<real_t>(1.0 + idx * 3.4), static_cast<real_t>(1.75),
                    static_cast<real_t>(1.75)});
  }
  runAllFrameCalculators(needle, makeFastEdgeSettings(static_cast<real_t>(4.0)),
                         static_cast<real_t>(3.5), "ExtremeAspectRatioNeedle");
}

TEST(EdgeCaseMatrixTests, HighSpeciesCountAllFrameCalculators) {
  Cell multi({static_cast<real_t>(12.0), static_cast<real_t>(12.0), static_cast<real_t>(12.0),
              static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  constexpr std::array<const char *, 6> SYMBOLS = {"Si", "O", "Fe", "Cu", "Al", "Mg"};
  for (std::size_t idx = 0; idx < SYMBOLS.size(); ++idx) {
    const auto offset = static_cast<real_t>(1.5 + static_cast<double>(idx) * 1.4);
    const auto pos_y = static_cast<real_t>(3.0 + static_cast<double>(idx % 3) * 2.1);
    const auto pos_z = static_cast<real_t>(2.5 + static_cast<double>(idx % 2) * 2.3);
    multi.addAtom(SYMBOLS.at(idx), {offset, pos_y, pos_z});
  }
  runAllFrameCalculators(multi, makeFastEdgeSettings(static_cast<real_t>(4.0)),
                         static_cast<real_t>(3.2), "HighSpeciesCount");
}

TEST(EdgeCaseMatrixTests, UnknownElementRejectedByXrdAndSafeForOthers) {
  Cell dummy({static_cast<real_t>(10.0), static_cast<real_t>(10.0), static_cast<real_t>(10.0),
              static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  dummy.addAtom("Xx",
                {static_cast<real_t>(2.0), static_cast<real_t>(2.0), static_cast<real_t>(2.0)});
  dummy.addAtom("Si",
                {static_cast<real_t>(4.0), static_cast<real_t>(2.0), static_cast<real_t>(2.0)});
  const BondCutoffMatrix cutoffs = computeCutoffs(dummy);
  DistributionFunctions dists(dummy, static_cast<real_t>(3.0), cutoffs);
  EXPECT_THROW(dists.calculateXRD(), std::exception);
  EXPECT_NO_THROW(dists.calculateRDF(
      {.r_max = static_cast<real_t>(4.0), .r_bin_width = static_cast<real_t>(0.25)}));
  assertAllHistogramsFinite(dists, "RDF", "UnknownElement");
}

TEST(EdgeCaseMatrixTests, TrajectoryWithZeroTimestepAndPbcJumpsAllCalculators) {
  Trajectory traj;
  traj.setTimeStep(static_cast<real_t>(0.0));
  for (int frame = 0; frame < 4; ++frame) {
    Cell cell = makeSimpleCubicSmallBox();
    const auto shift = static_cast<real_t>(frame * 2.9);
    for (auto &atom : cell.atoms()) {
      const auto pos = atom.position();
      atom.setPosition(
          {pos.x() + shift, pos.y() - shift, pos.z() + shift * static_cast<real_t>(0.5)});
    }
    cell.wrapPositions();
    traj.addFrame(cell);
  }
  runAllTrajectoryCalculators(traj, makeFastEdgeSettings(), "ZeroTimestepAndPbcJumps");
}

} // namespace correlation::testing
