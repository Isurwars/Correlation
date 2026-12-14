/**
 * @file InverseP3Tests.cpp
 * @brief Synthetic-twin joint PDF+PAD recovery and Parallel Tempering tests.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/constraints/MinDistanceConstraint.hpp"
#include "inverse/engine/ParallelTemperingRunner.hpp"
#include "inverse/state/BondedNeighborList.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"
#include "inverse/state/RandomBoxPacker.hpp"

#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <stop_token>
#include <vector>

namespace correlation::inverse {
namespace {

struct TargetGridParams {
  double r_max{5.0};
  double dr_bin{0.2};
  double bond_cut{3.0};
  double angle_bin{5.0};
};

struct SyntheticTargets {
  TargetCurve pdf_total;
  TargetCurve pad_total;
};

[[nodiscard]] SyntheticTargets extractReferenceTargets(const core::Cell &ref_cell,
                                                       const TargetGridParams &params) {
  auto mc_exp = MutableCell::fromCell(ref_cell);
  EXPECT_TRUE(mc_exp.has_value());
  const auto &mcell = *mc_exp;

  const CellList grid(mcell, std::max(params.r_max, params.bond_cut));
  auto bonds_exp = BondedNeighborList::create(1, {params.bond_cut});
  EXPECT_TRUE(bonds_exp.has_value());
  bonds_exp->initialize(mcell, grid);

  auto pdf_exp = IncrementalPDF::create({
      .r_max = params.r_max,
      .r_bin_width = params.dr_bin,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {},
  });
  EXPECT_TRUE(pdf_exp.has_value());
  pdf_exp->initialize(mcell, grid);

  auto pad_exp = IncrementalPAD::create({.angle_bin_width = params.angle_bin, .targets = {}});
  EXPECT_TRUE(pad_exp.has_value());
  pad_exp->initialize(mcell, *bonds_exp);

  return {
      .pdf_total = {.label = "Total",
                    .x = pdf_exp->bins(),
                    .y = pdf_exp->totalG(),
                    .sigma = {},
                    .weight = 1.0},
      .pad_total = {.label = "Total",
                    .x = pad_exp->bins(),
                    .y = pad_exp->totalPAD(),
                    .sigma = {},
                    .weight = 500.0},
  };
}

void verifyCellRespectsMinDist(const core::Cell &cell, double r_min) {
  const auto best_mc = MutableCell::fromCell(cell);
  ASSERT_TRUE(best_mc.has_value());
  const CellList verify_grid(*best_mc, r_min + 0.5);
  const auto min_dist = MinDistanceConstraint::create(1, {r_min});
  ASSERT_TRUE(min_dist.has_value());
  EXPECT_TRUE(min_dist->isCellValid(*best_mc, verify_grid));
}

[[nodiscard]] RMCConfig makeSyntheticConfig(const SyntheticTargets &targets,
                                            const TargetGridParams &grid_params, double r_min) {
  RMCConfig cfg;
  cfg.pdf_config = {
      .r_max = grid_params.r_max,
      .r_bin_width = grid_params.dr_bin,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {targets.pdf_total},
  };
  cfg.pad_config = {.angle_bin_width = grid_params.angle_bin, .targets = {targets.pad_total}};
  cfg.min_distances = {r_min};
  cfg.bond_cutoffs = {grid_params.bond_cut};
  cfg.weights = {.pdf_weight = 1.0, .pad_weight = 1.0, .cn_weight = 0.0, .sq_weight = 0.0};
  cfg.num_replicas = 4;
  cfg.temp_min = 0.002;
  cfg.temp_max = 0.2;
  cfg.exchange_interval = 400;
  cfg.adapt_interval = 200;
  cfg.seed = 2026;
  return cfg;
}

struct ConvergenceExpectation {
  double initial_chi2{0.0};
  std::size_t expected_snaps{0};
  double r_min{0.0};
};

void verifyConvergenceResult(const RMCSnapshot &final_snap, std::size_t snap_count,
                             const ConvergenceExpectation &expected) {
  EXPECT_EQ(snap_count, expected.expected_snaps);
  EXPECT_EQ(final_snap.completed_rounds, 30U);
  EXPECT_GT(final_snap.moves_per_second, 0.0);
  EXPECT_LT(final_snap.best_chi2, expected.initial_chi2 * 0.25);
  verifyCellRespectsMinDist(final_snap.best_cell, expected.r_min);
}

TEST(ParallelTemperingTests, SyntheticTwinRecoversJointPdfAndPad) {
  const double r_min = 2.0;
  const TargetGridParams grid_params{
      .r_max = 5.0, .dr_bin = 0.2, .bond_cut = 3.0, .angle_bin = 5.0};

  PackingSpec ref_spec;
  ref_spec.composition = {{"Si", 48}};
  ref_spec.number_density = 0.050;
  ref_spec.min_distances = {r_min};
  ref_spec.seed = 1001;
  const auto ref_cell_exp = packRandomBox(ref_spec);
  ASSERT_TRUE(ref_cell_exp.has_value());

  const SyntheticTargets targets = extractReferenceTargets(*ref_cell_exp, grid_params);

  PackingSpec init_spec = ref_spec;
  init_spec.seed = 9999;
  const auto init_cell_exp = packRandomBox(init_spec);
  ASSERT_TRUE(init_cell_exp.has_value());

  auto runner_exp = ParallelTemperingRunner::create(
      *init_cell_exp, makeSyntheticConfig(targets, grid_params, r_min));
  ASSERT_TRUE(runner_exp.has_value());
  auto &runner = **runner_exp;

  const auto initial_snap = runner.captureSnapshot(0.0);
  ASSERT_GT(initial_snap->best_chi2, 0.0);

  std::size_t snap_count = 0;
  const std::stop_source stop_src;
  const auto final_snap = runner.run(
      30, stop_src.get_token(),
      [&](const std::shared_ptr<const RMCSnapshot> &snap) {
        if (snap != nullptr) {
          ++snap_count;
        }
      },
      10);

  verifyConvergenceResult(
      *final_snap, snap_count,
      {.initial_chi2 = initial_snap->best_chi2, .expected_snaps = 3U, .r_min = r_min});
}

TEST(ParallelTemperingTests, SupportsCooperativeCancellationAndLiveWeights) {
  PackingSpec spec;
  spec.composition = {{"Si", 30}};
  spec.number_density = 0.045;
  spec.min_distances = {1.9};
  spec.seed = 55;
  const auto init_cell_exp = packRandomBox(spec);
  ASSERT_TRUE(init_cell_exp.has_value());

  const TargetGridParams grid_params{
      .r_max = 4.0, .dr_bin = 0.2, .bond_cut = 2.8, .angle_bin = 10.0};
  const auto targets = extractReferenceTargets(*init_cell_exp, grid_params);

  RMCConfig cfg;
  cfg.pdf_config = {
      .r_max = grid_params.r_max,
      .r_bin_width = grid_params.dr_bin,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {targets.pdf_total},
  };
  cfg.pad_config = {.angle_bin_width = grid_params.angle_bin, .targets = {targets.pad_total}};
  cfg.min_distances = {1.9};
  cfg.bond_cutoffs = {grid_params.bond_cut};
  cfg.num_replicas = 1;
  cfg.exchange_interval = 100;

  auto runner_exp = ParallelTemperingRunner::create(*init_cell_exp, cfg);
  ASSERT_TRUE(runner_exp.has_value());
  auto &runner = **runner_exp;

  std::stop_source stop_src;
  std::size_t callbacks = 0;
  const auto final_snap = runner.run(
      0, stop_src.get_token(),
      [&](const std::shared_ptr<const RMCSnapshot> & /*snap*/) {
        ++callbacks;
        if (callbacks == 2) {
          runner.updateWeights(
              {.pdf_weight = 2.0, .pad_weight = 0.5, .cn_weight = 0.0, .sq_weight = 0.0});
        }
        if (callbacks >= 3) {
          stop_src.request_stop();
        }
      },
      1);

  EXPECT_EQ(callbacks, 3U);
  EXPECT_EQ(final_snap->completed_rounds, 3U);
  EXPECT_DOUBLE_EQ(runner.currentWeights().pdf_weight, 2.0);
}

} // namespace
} // namespace correlation::inverse
