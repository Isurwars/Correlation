/**
 * @file InverseP2Tests.cpp
 * @brief Unit and PADCalculator oracle parity tests for correlation_inverse P2 components.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/StructureAnalyzer.hpp"
#include "calculators/spatial/PADCalculator.hpp"
#include "inverse/constraints/CoordinationConstraint.hpp"
#include "inverse/constraints/MinDistanceConstraint.hpp"
#include "inverse/io/TargetCurveLoader.hpp"
#include "inverse/observables/IncrementalPAD.hpp"
#include "inverse/state/BondedNeighborList.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"
#include "inverse/state/RandomBoxPacker.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace correlation::inverse {
namespace {

[[nodiscard]] std::mt19937_64 makeDeterministicRng(std::uint64_t seed) {
  return std::mt19937_64{seed};
}

struct WalkSummary {
  int accepted{0};
  int rejected{0};
};

[[nodiscard]] WalkSummary runPadCnWalk(MutableCell &mcell, CellList &grid,
                                       BondedNeighborList &bonds,
                                       const MinDistanceConstraint &min_dist,
                                       CoordinationConstraint &cn_constraint, IncrementalPAD &pad,
                                       int num_steps, std::uint64_t seed) {
  auto rng = makeDeterministicRng(seed);
  std::uniform_int_distribution<std::size_t> atom_dist(0, mcell.atomCount() - 1);
  std::uniform_real_distribution<double> disp_dist(-0.35, 0.35);
  std::uniform_real_distribution<double> prob(0.0, 1.0);

  WalkSummary stats;
  for (int step = 0; step < num_steps; ++step) {
    MoveProposal move;
    if (step % 6 == 0) {
      const std::size_t idx_a = atom_dist(rng);
      const std::size_t idx_b = atom_dist(rng);
      if (idx_a == idx_b || mcell.species()[idx_a] == mcell.species()[idx_b]) {
        continue;
      }
      move.is_swap = true;
      move.atom_index = idx_a;
      move.swap_partner = idx_b;
      move.old_species = mcell.species()[idx_a];
      move.new_species = mcell.species()[idx_b];
    } else {
      const std::size_t idx = atom_dist(rng);
      const auto old_pos = mcell.position(idx);
      move.atom_index = idx;
      move.old_pos = old_pos;
      move.new_pos = mcell.wrapPosition(
          {old_pos[0] + disp_dist(rng), old_pos[1] + disp_dist(rng), old_pos[2] + disp_dist(rng)});
      move.old_species = mcell.species()[idx];
      move.new_species = move.old_species;
    }

    if (!min_dist.isMoveValid(mcell, grid, move)) {
      ++stats.rejected;
      continue;
    }

    bonds.proposeMove(mcell, grid, move);
    const double d_cn = cn_constraint.proposeMove(mcell, bonds);
    const double d_pad = pad.proposeMove(mcell, bonds);

    if ((d_cn + d_pad) <= 0.0 || prob(rng) < 0.45) {
      pad.commitMove();
      cn_constraint.commitMove();
      bonds.commitMove();
      mcell.applyMove(move);
      if (!move.is_swap) {
        grid.updateAtom(move.atom_index, mcell, move.new_pos);
      }
      ++stats.accepted;
    } else {
      pad.rejectMove();
      cn_constraint.rejectMove();
      bonds.rejectMove();
      ++stats.rejected;
    }
  }
  return stats;
}

void expectVectorsNear(const std::vector<double> &actual, const std::vector<real_t> &expected,
                       double tol) {
  ASSERT_EQ(actual.size(), expected.size());
  for (std::size_t k = 0; k < actual.size(); ++k) {
    EXPECT_NEAR(actual[k], static_cast<double>(expected[k]), tol);
  }
}

void verifyPadMatchesOracle(const IncrementalPAD &pad, const core::Cell &final_cell,
                            double sio_cutoff, double bin_width) {
  analysis::BondCutoffMatrix cutoff_mat(2, 2);
  const auto cut_sq = static_cast<real_t>(sio_cutoff * sio_cutoff);
  cutoff_mat(0, 1) = {.min_sq = static_cast<real_t>(0.0), .max_sq = cut_sq};
  cutoff_mat(1, 0) = {.min_sq = static_cast<real_t>(0.0), .max_sq = cut_sq};

  const analysis::StructureAnalyzer analyzer(final_cell, static_cast<real_t>(sio_cutoff + 0.5),
                                             cutoff_mat, true);
  const auto oracle =
      calculators::PADCalculator::calculate(final_cell, &analyzer, static_cast<real_t>(bin_width));
  const auto &oracle_pad = oracle.at("PAD").partials;

  expectVectorsNear(pad.totalPAD(), oracle_pad.at("Total"), 1e-4);
  expectVectorsNear(pad.partialPAD(1, 0, 1), oracle_pad.at("O-Si-O"), 1e-4);
  expectVectorsNear(pad.partialPAD(0, 1, 0), oracle_pad.at("Si-O-Si"), 1e-4);
}

void verifyBondedNeighborsMatchBruteForce(const MutableCell &mcell, const BondedNeighborList &bonds,
                                          double sio_cut) {
  const double cut_sq = sio_cut * sio_cut;
  const auto sp_span = mcell.species();
  for (std::size_t i = 0; i < mcell.atomCount(); ++i) {
    std::set<std::size_t> brute;
    for (std::size_t j = 0; j < mcell.atomCount(); ++j) {
      if (j != i && sp_span[i] != sp_span[j] &&
          mcell.minImageDistanceSq(mcell.position(i), mcell.position(j)) < cut_sq) {
        brute.insert(j);
      }
    }
    std::set<std::size_t> inc;
    for (const auto &entry : bonds.neighbors(i)) {
      inc.insert(entry.neighbor);
    }
    EXPECT_EQ(inc, brute);
  }
}

TEST(BondedNeighborListTests, MatchesBruteForceAfterMixedMovesAndSwaps) {
  PackingSpec spec;
  spec.composition = {{"Si", 24}, {"O", 48}};
  spec.number_density = 0.066;
  spec.min_distances = {2.0, 1.3, 1.3, 1.8};
  spec.seed = 31415;

  const auto cell_exp = packRandomBox(spec);
  ASSERT_TRUE(cell_exp.has_value());
  auto mc_exp = MutableCell::fromCell(*cell_exp);
  ASSERT_TRUE(mc_exp.has_value());
  auto &mcell = *mc_exp;

  const double sio_cut = 2.7;
  const std::vector<double> bond_cuts = {0.0, sio_cut, sio_cut, 0.0};
  CellList grid(mcell, 3.5);
  auto bonds_exp = BondedNeighborList::create(2, bond_cuts);
  ASSERT_TRUE(bonds_exp.has_value());
  auto &bonds = *bonds_exp;
  bonds.initialize(mcell, grid);

  const auto min_dist_exp = MinDistanceConstraint::create(2, spec.min_distances);
  ASSERT_TRUE(min_dist_exp.has_value());
  auto cn_exp = CoordinationConstraint::create(2, {});
  ASSERT_TRUE(cn_exp.has_value());
  cn_exp->initialize(mcell, bonds);
  auto pad_exp = IncrementalPAD::create({.angle_bin_width = 2.0, .targets = {}});
  ASSERT_TRUE(pad_exp.has_value());
  pad_exp->initialize(mcell, bonds);

  const auto stats = runPadCnWalk(mcell, grid, bonds, *min_dist_exp, *cn_exp, *pad_exp, 400, 101);
  ASSERT_GT(stats.accepted, 50);

  verifyBondedNeighborsMatchBruteForce(mcell, bonds, sio_cut);
}

TEST(IncrementalPADAndCNTests, MatchesPADCalculatorOracleAndZeroDriftAfterMixedMoves) {
  PackingSpec spec;
  spec.composition = {{"Si", 28}, {"O", 56}};
  spec.number_density = 0.066;
  spec.min_distances = {2.0, 1.3, 1.3, 1.8};
  spec.seed = 27182;

  const auto cell_exp = packRandomBox(spec);
  ASSERT_TRUE(cell_exp.has_value());
  auto mc_exp = MutableCell::fromCell(*cell_exp);
  ASSERT_TRUE(mc_exp.has_value());
  auto &mcell = *mc_exp;

  const double sio_cut = 2.8;
  const double bin_width = 2.0;
  const auto num_bins = static_cast<std::size_t>(std::ceil(180.0 / bin_width));

  CellList grid(mcell, 3.5);
  auto bonds_exp = BondedNeighborList::create(2, {0.0, sio_cut, sio_cut, 0.0});
  ASSERT_TRUE(bonds_exp.has_value());
  auto &bonds = *bonds_exp;
  bonds.initialize(mcell, grid);

  const auto min_dist_exp = MinDistanceConstraint::create(2, spec.min_distances);
  ASSERT_TRUE(min_dist_exp.has_value());

  const std::vector<CoordinationRule> cn_rules = {
      {.center_species = 0, .neighbor_species = 1, .min_cn = 4, .max_cn = 4, .weight = 1.0},
      {.center_species = 1, .neighbor_species = 0, .min_cn = 2, .max_cn = 2, .weight = 0.5},
  };
  auto cn_exp = CoordinationConstraint::create(2, cn_rules);
  ASSERT_TRUE(cn_exp.has_value());
  auto &cn_constraint = *cn_exp;
  cn_constraint.initialize(mcell, bonds);

  const TargetCurve total_target{.label = "Total",
                                 .x = {},
                                 .y = std::vector<double>(num_bins, 0.005),
                                 .sigma = {},
                                 .weight = 1.0};
  const TargetCurve osio_target{.label = "O-Si-O",
                                .x = {},
                                .y = std::vector<double>(num_bins, 0.003),
                                .sigma = {},
                                .weight = 2.0};
  const IncrementalPADConfig pad_cfg{
      .angle_bin_width = bin_width,
      .targets = {total_target, osio_target},
  };

  auto pad_exp = IncrementalPAD::create(pad_cfg);
  ASSERT_TRUE(pad_exp.has_value());
  auto &pad = *pad_exp;
  pad.initialize(mcell, bonds);

  const auto stats =
      runPadCnWalk(mcell, grid, bonds, *min_dist_exp, cn_constraint, pad, 1200, 998877);
  ASSERT_GT(stats.accepted, 100);
  ASSERT_GT(stats.rejected, 100);

  // 1. Verify zero cumulative drift in CoordinationConstraint & IncrementalPAD
  auto fresh_cn = CoordinationConstraint::create(2, cn_rules);
  ASSERT_TRUE(fresh_cn.has_value());
  fresh_cn->initialize(mcell, bonds);
  EXPECT_NEAR(cn_constraint.currentPenalty(), fresh_cn->currentPenalty(), 1e-10);

  auto fresh_pad = IncrementalPAD::create(pad_cfg);
  ASSERT_TRUE(fresh_pad.has_value());
  fresh_pad->initialize(mcell, bonds);
  EXPECT_EQ(pad.totalTripletCount(), fresh_pad->totalTripletCount());
  EXPECT_NEAR(pad.currentChi2(), fresh_pad->currentChi2(), 1e-10);

  // 2. Verify exact parity against PADCalculator oracle
  verifyPadMatchesOracle(pad, mcell.toCell(), sio_cut, bin_width);
}

TEST(TargetCurveLoaderTests, LoadsFromHistogramAndResamplesCSV) {
  analysis::Histogram hist;
  hist.bins = {static_cast<real_t>(1.0), static_cast<real_t>(2.0), static_cast<real_t>(3.0)};
  hist.partials["Total"] = {static_cast<real_t>(0.0), static_cast<real_t>(1.0),
                            static_cast<real_t>(2.0)};

  const std::vector<std::string> selected = {"Total"};
  const auto from_hist = loadTargetsFromHistogram(hist, selected, 2.5);
  ASSERT_TRUE(from_hist.has_value());
  ASSERT_EQ(from_hist->size(), 1U);
  EXPECT_DOUBLE_EQ((*from_hist)[0].weight, 2.5);
  EXPECT_NEAR((*from_hist)[0].y[1], 1.0, 1e-6);

  const auto temp_path = std::filesystem::temp_directory_path() / "correlation_rmc_target_test.csv";
  {
    std::ofstream out(temp_path);
    out << "# Experimental PDF\n";
    out << "r, g(r), sigma\n";
    out << "0.0, 0.0, 0.1\n";
    out << "2.0, 4.0, 0.2\n";
    out << "4.0, 2.0, 0.2\n";
  }

  const auto loaded = loadTargetFromFile(temp_path, "Total", 1.5);
  std::filesystem::remove(temp_path);
  ASSERT_TRUE(loaded.has_value()) << loaded.error().message;
  ASSERT_EQ(loaded->x.size(), 3U);
  ASSERT_EQ(loaded->sigma.size(), 3U);

  const std::vector<double> target_bins = {1.0, 3.0};
  const auto resampled = resampleTargetCurve(*loaded, target_bins);
  ASSERT_TRUE(resampled.has_value());
  ASSERT_EQ(resampled->y.size(), 2U);
  EXPECT_NEAR(resampled->y[0], 2.0, 1e-12);
  EXPECT_NEAR(resampled->y[1], 3.0, 1e-12);
  EXPECT_NEAR(resampled->sigma[0], 0.15, 1e-12);
}

} // namespace
} // namespace correlation::inverse
