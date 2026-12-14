/**
 * @file InverseP1Tests.cpp
 * @brief Unit and RDFCalculator oracle parity tests for correlation_inverse P1 components.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/spatial/RDFCalculator.hpp"
#include "inverse/constraints/MinDistanceConstraint.hpp"
#include "inverse/observables/IncrementalPDF.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"
#include "inverse/state/RandomBoxPacker.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <map>
#include <random>
#include <set>
#include <string>
#include <vector>

namespace correlation::inverse {
namespace {

[[nodiscard]] std::mt19937_64 makeDeterministicRng(std::uint64_t seed) {
  return std::mt19937_64{seed};
}

[[nodiscard]] core::Cell makeTriclinicTestCell() {
  const math::Vector3<real_t> vec_a{static_cast<real_t>(12.0), static_cast<real_t>(0.0),
                                    static_cast<real_t>(0.0)};
  const math::Vector3<real_t> vec_b{static_cast<real_t>(2.5), static_cast<real_t>(11.5),
                                    static_cast<real_t>(0.0)};
  const math::Vector3<real_t> vec_c{static_cast<real_t>(1.2), static_cast<real_t>(1.8),
                                    static_cast<real_t>(11.0)};
  core::Cell cell(vec_a, vec_b, vec_c);
  auto rng = makeDeterministicRng(2026);
  std::uniform_real_distribution<double> unit(0.0, 1.0);
  for (int i = 0; i < 60; ++i) {
    const double frac_a = unit(rng);
    const double frac_b = unit(rng);
    const double frac_c = unit(rng);
    const math::Vector3<real_t> pos = (vec_a * static_cast<real_t>(frac_a)) +
                                      (vec_b * static_cast<real_t>(frac_b)) +
                                      (vec_c * static_cast<real_t>(frac_c));
    cell.addAtom((i % 3 == 0) ? "Si" : "O", pos);
  }
  return cell;
}

struct WalkStats {
  int accepted{0};
  int rejected{0};
};

[[nodiscard]] WalkStats runRandomRmcWalk(MutableCell &mcell, CellList &grid,
                                         const MinDistanceConstraint &min_dist, IncrementalPDF &pdf,
                                         int num_steps) {
  auto rng = makeDeterministicRng(20261214);
  std::uniform_int_distribution<std::size_t> atom_dist(0, mcell.atomCount() - 1);
  std::uniform_real_distribution<double> disp_dist(-0.4, 0.4);
  std::uniform_real_distribution<double> prob(0.0, 1.0);

  WalkStats stats;
  for (int step = 0; step < num_steps; ++step) {
    MoveProposal move;
    if (step % 5 == 0) {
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

    const double dchi2 = pdf.proposeMove(mcell, grid, move);
    if (dchi2 <= 0.0 || prob(rng) < 0.4) {
      pdf.commitMove();
      mcell.applyMove(move);
      if (!move.is_swap) {
        grid.updateAtom(move.atom_index, mcell, move.new_pos);
      }
      ++stats.accepted;
    } else {
      pdf.rejectMove();
      ++stats.rejected;
    }
  }
  return stats;
}

[[nodiscard]] const std::vector<real_t> &
findPartialEitherOrder(const std::map<std::string, std::vector<real_t>> &partials,
                       const std::string &key_ab, const std::string &key_ba) {
  if (const auto iter = partials.find(key_ab); iter != partials.end()) {
    return iter->second;
  }
  return partials.at(key_ba);
}

TEST(MutableCellTests, RejectsEmptyCell) {
  const core::Cell empty;
  const auto res = MutableCell::fromCell(empty);
  ASSERT_FALSE(res.has_value());
  EXPECT_EQ(res.error().code, InverseErrorCode::EmptyCell);
}

TEST(MutableCellTests, TriclinicMinImageMatchesCoreCell) {
  const core::Cell cell = makeTriclinicTestCell();
  const auto mc_exp = MutableCell::fromCell(cell);
  ASSERT_TRUE(mc_exp.has_value());
  const auto &mcell = *mc_exp;

  EXPECT_FALSE(mcell.isOrthorhombic());
  EXPECT_EQ(mcell.atomCount(), cell.atomCount());

  const auto atoms = cell.atomSpan();
  for (std::size_t i = 0; i < 15; ++i) {
    for (std::size_t j = i + 1; j < 15; ++j) {
      const auto diff = atoms[j].position() - atoms[i].position();
      const auto ref_vec = cell.minimumImage(diff);
      const auto ref_sq = static_cast<double>(math::dot(ref_vec, ref_vec));
      const double inc_sq = mcell.minImageDistanceSq(mcell.position(i), mcell.position(j));
      EXPECT_NEAR(inc_sq, ref_sq, 1e-3);
    }
  }
}

TEST(CellListTests, MatchesBruteForceOnTriclinicAfterMoves) {
  const core::Cell cell = makeTriclinicTestCell();
  auto mc_exp = MutableCell::fromCell(cell);
  ASSERT_TRUE(mc_exp.has_value());
  auto &mcell = *mc_exp;

  const double cutoff = 4.0;
  const double cutoff_sq = cutoff * cutoff;
  CellList grid(mcell, cutoff);

  auto rng = makeDeterministicRng(777);
  std::uniform_int_distribution<std::size_t> atom_dist(0, mcell.atomCount() - 1);
  std::uniform_real_distribution<double> step_dist(-1.5, 1.5);

  for (int step = 0; step < 300; ++step) {
    const std::size_t idx = atom_dist(rng);
    const auto old_pos = mcell.position(idx);
    const auto new_pos = mcell.wrapPosition(
        {old_pos[0] + step_dist(rng), old_pos[1] + step_dist(rng), old_pos[2] + step_dist(rng)});
    MoveProposal move;
    move.atom_index = idx;
    move.old_pos = old_pos;
    move.new_pos = new_pos;
    move.old_species = mcell.species()[idx];
    mcell.applyMove(move);
    grid.updateAtom(idx, mcell, new_pos);
  }

  for (std::size_t i = 0; i < mcell.atomCount(); ++i) {
    std::set<std::size_t> brute;
    for (std::size_t j = 0; j < mcell.atomCount(); ++j) {
      if (j != i && mcell.minImageDistanceSq(mcell.position(i), mcell.position(j)) < cutoff_sq) {
        brute.insert(j);
      }
    }
    std::set<std::size_t> from_grid;
    grid.forEachCandidate(mcell, mcell.position(i), [&](std::size_t neigh_idx) {
      if (neigh_idx != i &&
          mcell.minImageDistanceSq(mcell.position(i), mcell.position(neigh_idx)) < cutoff_sq) {
        from_grid.insert(neigh_idx);
      }
    });
    EXPECT_EQ(from_grid, brute);
  }
}

TEST(RandomBoxPackerTests, PacksBinaryBoxRespectingMinDistances) {
  PackingSpec spec;
  spec.composition = {{"Si", 30}, {"O", 60}};
  spec.number_density = 0.066;
  spec.min_distances = {2.2, 1.4, 1.4, 2.0};
  spec.seed = 12345;

  const auto cell_exp = packRandomBox(spec);
  ASSERT_TRUE(cell_exp.has_value()) << cell_exp.error().message;
  const auto &cell = *cell_exp;
  EXPECT_EQ(cell.atomCount(), 90U);
  EXPECT_NEAR(static_cast<double>(cell.volume()), 90.0 / 0.066, 1e-2);

  const auto mc_exp = MutableCell::fromCell(cell);
  ASSERT_TRUE(mc_exp.has_value());
  const CellList grid(*mc_exp, 3.0);

  const auto constraint_exp = MinDistanceConstraint::create(2, spec.min_distances);
  ASSERT_TRUE(constraint_exp.has_value());
  EXPECT_TRUE(constraint_exp->isCellValid(*mc_exp, grid));
}

TEST(MinDistanceConstraintTests, RejectsOverlappingMoveAndAcceptsValidMove) {
  PackingSpec spec;
  spec.composition = {{"Si", 20}};
  spec.number_density = 0.04;
  spec.min_distances = {2.0};
  spec.seed = 99;

  const auto cell_exp = packRandomBox(spec);
  ASSERT_TRUE(cell_exp.has_value());
  const auto mc_exp = MutableCell::fromCell(*cell_exp);
  ASSERT_TRUE(mc_exp.has_value());
  const CellList grid(*mc_exp, 3.0);
  const auto constraint_exp = MinDistanceConstraint::create(1, {2.0});
  ASSERT_TRUE(constraint_exp.has_value());

  const auto pos1 = mc_exp->position(1);
  MoveProposal bad_move;
  bad_move.atom_index = 0;
  bad_move.old_pos = mc_exp->position(0);
  bad_move.new_pos = mc_exp->wrapPosition({pos1[0] + 0.5, pos1[1], pos1[2]});
  bad_move.old_species = 0;
  EXPECT_FALSE(constraint_exp->isMoveValid(*mc_exp, grid, bad_move));
}

void expectVectorsNear(const std::vector<double> &actual, const std::vector<real_t> &expected,
                       double tol) {
  ASSERT_EQ(actual.size(), expected.size());
  for (std::size_t k = 0; k < actual.size(); ++k) {
    EXPECT_NEAR(actual[k], static_cast<double>(expected[k]), tol);
  }
}

void verifyPdfMatchesOracle(const IncrementalPDF &pdf, const core::Cell &final_cell,
                            const std::map<std::string, real_t> &weights_r, double r_max,
                            double bin_width) {
  const auto oracle = calculators::RDFCalculator::calculate(
      final_cell, nullptr, weights_r, static_cast<real_t>(r_max), static_cast<real_t>(bin_width));

  const auto &oracle_unweighted = oracle.at("g_r_unweighted").partials;
  expectVectorsNear(pdf.partialG(0, 0), oracle_unweighted.at("Si-Si"), 1e-3);
  expectVectorsNear(pdf.partialG(0, 1), findPartialEitherOrder(oracle_unweighted, "Si-O", "O-Si"),
                    1e-3);
  expectVectorsNear(pdf.partialG(1, 1), oracle_unweighted.at("O-O"), 1e-3);
  expectVectorsNear(pdf.totalG(), oracle.at("g_r").partials.at("Total"), 1e-3);
  expectVectorsNear(pdf.totalReducedG(), oracle.at("G_r").partials.at("Total"), 5e-3);
}

TEST(IncrementalPDFTests, MatchesRDFCalculatorOracleAfterMixedMovesAndSwaps) {
  PackingSpec spec;
  spec.composition = {{"Si", 32}, {"O", 64}};
  spec.number_density = 0.066;
  spec.min_distances = {2.0, 1.3, 1.3, 1.8};
  spec.seed = 4242;

  const auto init_cell_exp = packRandomBox(spec);
  ASSERT_TRUE(init_cell_exp.has_value());
  auto mc_exp = MutableCell::fromCell(*init_cell_exp);
  ASSERT_TRUE(mc_exp.has_value());
  auto &mcell = *mc_exp;

  const double r_max = 5.0;
  const double bin_width = 0.1;
  const auto num_bins = static_cast<std::size_t>(std::floor(r_max / bin_width));

  CellList grid(mcell, r_max);
  const auto min_dist_exp = MinDistanceConstraint::create(2, spec.min_distances);
  ASSERT_TRUE(min_dist_exp.has_value());

  const std::map<std::string, double> weights_d = {{"Si-Si", 0.2}, {"Si-O", 0.5}, {"O-O", 0.3}};
  const std::map<std::string, real_t> weights_r = {
      {"Si-Si", static_cast<real_t>(0.2)},
      {"Si-O", static_cast<real_t>(0.5)},
      {"O-Si", static_cast<real_t>(0.5)},
      {"O-O", static_cast<real_t>(0.3)},
  };

  TargetCurve total_target{.label = "Total",
                           .x = {},
                           .y = std::vector<double>(num_bins, 1.0),
                           .sigma = {},
                           .weight = 1.0};
  TargetCurve sio_target{.label = "Si-O",
                         .x = {},
                         .y = std::vector<double>(num_bins, 1.0),
                         .sigma = {},
                         .weight = 2.0};

  const IncrementalPDFConfig pdf_cfg{
      .r_max = r_max,
      .r_bin_width = bin_width,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = weights_d,
      .targets = {total_target, sio_target},
  };

  auto pdf_exp = IncrementalPDF::create(pdf_cfg);
  ASSERT_TRUE(pdf_exp.has_value());
  auto &pdf = *pdf_exp;
  pdf.initialize(mcell, grid);

  const WalkStats stats = runRandomRmcWalk(mcell, grid, *min_dist_exp, pdf, 2000);
  ASSERT_GT(stats.accepted, 200);
  ASSERT_GT(stats.rejected, 200);

  auto fresh_exp = IncrementalPDF::create(pdf_cfg);
  ASSERT_TRUE(fresh_exp.has_value());
  fresh_exp->initialize(mcell, grid);
  EXPECT_NEAR(pdf.currentChi2(), fresh_exp->currentChi2(), 1e-10);

  verifyPdfMatchesOracle(pdf, mcell.toCell(), weights_r, r_max, bin_width);
}

} // namespace
} // namespace correlation::inverse
