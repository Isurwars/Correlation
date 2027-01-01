/**
 * @file DftTaskSpecTests.cpp
 * @brief Unit tests for DftTaskSpec enum parsing and DftPreflightValidator diagnostics.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "decks/DftPreflightValidator.hpp"
#include "decks/DftTaskSpec.hpp"

#include <algorithm>
#include <gtest/gtest.h>
#include <string_view>

namespace correlation::decks {
namespace {

core::Cell makeSiliconCell() {
  core::Cell cell({static_cast<real_t>(5.43), static_cast<real_t>(5.43), static_cast<real_t>(5.43),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("Si",
               {static_cast<real_t>(1.3575), static_cast<real_t>(1.3575),
                static_cast<real_t>(1.3575)});
  return cell;
}

bool hasCode(const PreflightReport &report, std::string_view code) {
  return std::ranges::any_of(report.diagnostics,
                             [code](const PreflightDiagnostic &d) { return d.code == code; });
}

TEST(DftTaskSpecTests, ParsesCodesTasksAndFunctionals) {
  EXPECT_EQ(parseDftCode("CASTEP").value(), DftCode::CASTEP);
  EXPECT_EQ(parseDftCode("vasp").value(), DftCode::VASP);
  EXPECT_EQ(parseDftCode("QE").value(), DftCode::QuantumEspresso);
  EXPECT_EQ(parseDftCode("dmol3").value(), DftCode::DMol3);
  EXPECT_FALSE(parseDftCode("unknown").has_value());

  EXPECT_EQ(parseDftTaskType("vc-relax").value(), DftTaskType::CellRelax);
  EXPECT_EQ(parseDftTaskType("neb").value(), DftTaskType::TransitionState);
  EXPECT_FALSE(parseDftTaskType("bad_task").has_value());

  EXPECT_EQ(parseXcFunctional("r2SCAN").value(), XcFunctional::R2SCAN);
  EXPECT_TRUE(isHybridFunctional(parseXcFunctional("HSE06").value()));
  EXPECT_FALSE(isHybridFunctional(XcFunctional::PBE));
}

TEST(DftPreflightValidatorTests, ValidDefaultSpecHasNoErrorsOrWarnings) {
  const auto cell = makeSiliconCell();
  DftTaskSpec spec;
  spec.code = DftCode::VASP;
  spec.task = DftTaskType::SinglePoint;

  const auto report = DftPreflightValidator::validate(cell, spec);
  EXPECT_FALSE(report.hasErrors());
  EXPECT_FALSE(report.hasWarnings());
}

TEST(DftPreflightValidatorTests, CatchesEmptyCellAndInvalidSeed) {
  const core::Cell empty_cell;
  DftTaskSpec spec;
  spec.seed_name = "bad/seed name";

  const auto report = DftPreflightValidator::validate(empty_cell, spec);
  EXPECT_TRUE(report.hasErrors());
  EXPECT_TRUE(hasCode(report, "ERR_EMPTY_CELL"));
  EXPECT_TRUE(hasCode(report, "ERR_INVALID_SEED"));
}

TEST(DftPreflightValidatorTests, CatchesSelectiveDynamicsMismatchAndLowCutoff) {
  const auto cell = makeSiliconCell();
  DftTaskSpec spec;
  spec.cutoff_energy_ev = 200.0;
  spec.selective_dynamics.movable_flags = {{true, true, true}}; // 1 != 2 atoms

  const auto report = DftPreflightValidator::validate(cell, spec);
  EXPECT_TRUE(report.hasErrors());
  EXPECT_TRUE(report.hasWarnings());
  EXPECT_TRUE(hasCode(report, "ERR_SELECTIVE_DYNAMICS_SIZE"));
  EXPECT_TRUE(hasCode(report, "WARN_LOW_CUTOFF"));
}

TEST(DftPreflightValidatorTests, ValidatesQeAndDmolSpecificRules) {
  const auto cell = makeSiliconCell();

  DftTaskSpec qe_spec;
  qe_spec.code = DftCode::QuantumEspresso;
  qe_spec.qe.ecutrho_ratio = 2.0;
  qe_spec.qe.mixing_beta = 1.5;
  const auto qe_report = DftPreflightValidator::validate(cell, qe_spec);
  EXPECT_TRUE(hasCode(qe_report, "ERR_QE_ECUTRHO_RATIO"));
  EXPECT_TRUE(hasCode(qe_report, "ERR_QE_MIXING_BETA"));

  DftTaskSpec dmol_spec;
  dmol_spec.code = DftCode::DMol3;
  dmol_spec.spin = SpinMode::SpinOrbit;
  dmol_spec.dmol.core_treatment = "all";
  dmol_spec.hubbard_u.push_back(HubbardUSpec{.species = "Fe", .angular_momentum_l = 2, .u_ev = 4.0});
  const auto dmol_report = DftPreflightValidator::validate(cell, dmol_spec);
  EXPECT_FALSE(dmol_report.hasErrors());
  EXPECT_TRUE(hasCode(dmol_report, "WARN_DMOL_SOC_CORE"));
  EXPECT_TRUE(hasCode(dmol_report, "WARN_DMOL_HUBBARD_UNSUPPORTED"));
  EXPECT_TRUE(hasCode(dmol_report, "WARN_HUBBARD_UNKNOWN_SPECIES"));
}

} // namespace
} // namespace correlation::decks
