/**
 * @file InverseP5Tests.cpp
 * @brief Unit and physical sum-rule tests for opt-in IncrementalSQ in correlation_inverse.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "inverse/engine/ParallelTemperingRunner.hpp"
#include "inverse/observables/IncrementalSQ.hpp"
#include "inverse/observables/IncrementalXRD.hpp"
#include "inverse/state/CellList.hpp"
#include "inverse/state/MutableCell.hpp"
#include "inverse/state/RandomBoxPacker.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <stop_token>
#include <vector>

namespace correlation::inverse {
namespace {

TEST(IncrementalSQTests, HighQAsymptoticLimitApproachesUnity) {
  PackingSpec spec;
  spec.composition = {{"Si", 64}};
  spec.number_density = 0.050;
  spec.min_distances = {2.0};
  spec.seed = 707;
  const auto cell_exp = packRandomBox(spec);
  ASSERT_TRUE(cell_exp.has_value());
  const auto mc_exp = MutableCell::fromCell(*cell_exp);
  ASSERT_TRUE(mc_exp.has_value());

  const CellList grid(*mc_exp, 5.0);
  auto pdf_exp = IncrementalPDF::create({
      .r_max = 5.0,
      .r_bin_width = 0.05,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {},
  });
  ASSERT_TRUE(pdf_exp.has_value());
  pdf_exp->initialize(*mc_exp, grid);

  auto sq_exp = IncrementalSQ::create({
      .q_min = 0.5,
      .q_max = 20.0,
      .q_bin_width = 0.5,
      .use_lorch = true,
      .targets = {},
  });
  ASSERT_TRUE(sq_exp.has_value());
  sq_exp->initialize(*mc_exp, *pdf_exp);

  const auto sq_vals = sq_exp->computeSQ(*pdf_exp);
  ASSERT_FALSE(sq_vals.empty());
  // Physical high-Q sum rule: S(Q -> inf) -> 1
  EXPECT_NEAR(sq_vals.back(), 1.0, 0.25);
}

TEST(IncrementalSQTests, OptInSQReducesChi2WhenEnabled) {
  PackingSpec ref_spec;
  ref_spec.composition = {{"Si", 40}};
  ref_spec.number_density = 0.050;
  ref_spec.min_distances = {2.0};
  ref_spec.seed = 404;
  const auto ref_cell = packRandomBox(ref_spec);
  ASSERT_TRUE(ref_cell.has_value());
  const auto ref_mc = MutableCell::fromCell(*ref_cell);
  ASSERT_TRUE(ref_mc.has_value());

  const CellList ref_grid(*ref_mc, 5.0);
  auto ref_pdf = IncrementalPDF::create({
      .r_max = 5.0,
      .r_bin_width = 0.2,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {},
  });
  ASSERT_TRUE(ref_pdf.has_value());
  ref_pdf->initialize(*ref_mc, ref_grid);

  auto ref_sq = IncrementalSQ::create({
      .q_min = 0.5,
      .q_max = 10.5,
      .q_bin_width = 0.5,
      .use_lorch = true,
      .targets = {},
  });
  ASSERT_TRUE(ref_sq.has_value());
  ref_sq->initialize(*ref_mc, *ref_pdf);
  const auto target_sq_vals = ref_sq->computeSQ(*ref_pdf);

  PackingSpec init_spec = ref_spec;
  init_spec.seed = 808;
  const auto init_cell = packRandomBox(init_spec);
  ASSERT_TRUE(init_cell.has_value());

  RMCConfig cfg;
  cfg.pdf_config = {
      .r_max = 5.0,
      .r_bin_width = 0.2,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {{.label = "Total",
                   .x = ref_pdf->bins(),
                   .y = ref_pdf->totalG(),
                   .sigma = {},
                   .weight = 1.0}},
  };
  cfg.pad_config = {.angle_bin_width = 10.0, .targets = {}};
  cfg.sq_config = {
      .q_min = 0.5,
      .q_max = 10.5,
      .q_bin_width = 0.5,
      .use_lorch = true,
      .targets = {{.label = "Total",
                   .x = ref_sq->qBins(),
                   .y = target_sq_vals,
                   .sigma = {},
                   .weight = 1.0}},
  };
  cfg.min_distances = {2.0};
  cfg.weights = {.pdf_weight = 0.0, .pad_weight = 0.0, .cn_weight = 0.0, .sq_weight = 1.0};
  cfg.num_replicas = 2;
  cfg.temp_min = 1e-5;
  cfg.temp_max = 1e-3;
  cfg.exchange_interval = 250;
  cfg.seed = 505;

  auto runner_exp = ParallelTemperingRunner::create(*init_cell, cfg);
  ASSERT_TRUE(runner_exp.has_value());
  auto &runner = **runner_exp;

  const auto init_snap = runner.captureSnapshot(0.0);
  ASSERT_GT(init_snap->sq_chi2, 0.0);

  const std::stop_source stop_src;
  const auto final_snap = runner.run(20, stop_src.get_token());
  EXPECT_LT(final_snap->sq_chi2, init_snap->sq_chi2 * 0.4);
}

TEST(IncrementalXRDTests, OptInXRDReducesChi2WhenEnabled) {
  PackingSpec ref_spec;
  ref_spec.composition = {{"Si", 32}};
  ref_spec.number_density = 0.04;
  ref_spec.min_distances = {2.0};
  ref_spec.seed = 909;
  const auto ref_cell = packRandomBox(ref_spec);
  ASSERT_TRUE(ref_cell.has_value());

  const auto ref_mc = MutableCell::fromCell(*ref_cell);
  ASSERT_TRUE(ref_mc.has_value());
  const CellList ref_grid(*ref_mc, 5.0);
  auto ref_pdf = IncrementalPDF::create({
      .r_max = 5.0,
      .r_bin_width = 0.2,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {},
  });
  ASSERT_TRUE(ref_pdf.has_value());
  ref_pdf->initialize(*ref_mc, ref_grid);

  auto ref_xrd = IncrementalXRD::create({
      .lambda = 1.5406,
      .theta_min = 10.0,
      .theta_max = 90.0,
      .bin_width = 2.0,
      .use_lorch = true,
      .targets = {},
  });
  ASSERT_TRUE(ref_xrd.has_value());
  ref_xrd->initialize(*ref_mc, *ref_pdf);
  const auto target_xrd_vals = ref_xrd->computeXRD(*ref_pdf);
  ASSERT_EQ(target_xrd_vals.size(), ref_xrd->thetaBins().size());

  PackingSpec init_spec = ref_spec;
  init_spec.seed = 1010;
  const auto init_cell = packRandomBox(init_spec);
  ASSERT_TRUE(init_cell.has_value());

  RMCConfig cfg;
  cfg.pdf_config = {
      .r_max = 5.0,
      .r_bin_width = 0.2,
      .quantity = PdfQuantity::PairCorrelationG,
      .pair_weights = {},
      .targets = {{.label = "Total",
                   .x = ref_pdf->bins(),
                   .y = ref_pdf->totalG(),
                   .sigma = {},
                   .weight = 1.0}},
  };
  cfg.pad_config = {.angle_bin_width = 10.0, .targets = {}};
  cfg.xrd_config = {
      .lambda = 1.5406,
      .theta_min = 10.0,
      .theta_max = 90.0,
      .bin_width = 2.0,
      .use_lorch = true,
      .targets = {{.label = "Total",
                   .x = ref_xrd->thetaBins(),
                   .y = target_xrd_vals,
                   .sigma = {},
                   .weight = 1.0}},
  };
  cfg.min_distances = {2.0};
  cfg.weights = {
      .pdf_weight = 0.0,
      .pad_weight = 0.0,
      .cn_weight = 0.0,
      .sq_weight = 0.0,
      .xrd_weight = 1.0,
  };
  cfg.num_replicas = 2;
  cfg.temp_min = 1e-3;
  cfg.temp_max = 1e-1;
  cfg.exchange_interval = 250;
  cfg.seed = 606;

  auto runner_exp = ParallelTemperingRunner::create(*init_cell, cfg);
  ASSERT_TRUE(runner_exp.has_value());
  auto &runner = **runner_exp;

  const auto init_snap = runner.captureSnapshot(0.0);
  ASSERT_GT(init_snap->xrd_chi2, 0.0);
  ASSERT_EQ(init_snap->xrd_bins.size(), ref_xrd->thetaBins().size());

  const std::stop_source stop_src;
  const auto final_snap = runner.run(20, stop_src.get_token());
  EXPECT_LT(final_snap->xrd_chi2, init_snap->xrd_chi2 * 0.4);
}

} // namespace
} // namespace correlation::inverse
