/**
 * @file DftDeckDispatcherTests.cpp
 * @brief Cross-code unit tests for DftDeckDispatcher (CASTEP, VASP, QE, DMol3).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "decks/DftDeckDispatcher.hpp"

#include <gtest/gtest.h>

namespace correlation::decks {
namespace {

core::Cell makeFeOCell() {
  core::Cell cell({static_cast<real_t>(4.3), static_cast<real_t>(4.3), static_cast<real_t>(4.3),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Fe", {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  cell.addAtom("O", {static_cast<real_t>(2.15), static_cast<real_t>(2.15),
                     static_cast<real_t>(2.15)});
  return cell;
}

TEST(DftDeckDispatcherTests, SwitchesSamePhysicsSpecAcrossAllFourCodes) {
  const auto cell = makeFeOCell();
  DftTaskSpec spec;
  spec.seed_name = "feo";
  spec.task = DftTaskType::Relax;
  spec.dispersion = DispersionCorrection::D3BJ;
  spec.spin = SpinMode::Collinear;
  spec.hubbard_u.push_back(HubbardUSpec{.species = "Fe", .angular_momentum_l = 2, .u_ev = 5.3});

  // VASP
  spec.code = DftCode::VASP;
  const auto vasp = DftDeckDispatcher::generate(cell, spec);
  ASSERT_TRUE(vasp.has_value());
  EXPECT_NE(vasp->files.at("INCAR").find("LDAU   = .TRUE."), std::string::npos);
  EXPECT_NE(vasp->files.at("INCAR").find("IVDW   = 12"), std::string::npos);

  // CASTEP
  spec.code = DftCode::CASTEP;
  const auto castep = DftDeckDispatcher::generate(cell, spec);
  ASSERT_TRUE(castep.has_value());
  EXPECT_NE(castep->files.at("feo.param").find("sedc_scheme        : D3-BJ"), std::string::npos);
  EXPECT_NE(castep->files.at("feo.cell").find("%BLOCK HUBBARD_U"), std::string::npos);

  // Quantum ESPRESSO
  spec.code = DftCode::QuantumEspresso;
  const auto qe_deck = DftDeckDispatcher::generate(cell, spec);
  ASSERT_TRUE(qe_deck.has_value());
  EXPECT_NE(qe_deck->files.at("feo.pw.in").find("HUBBARD {ortho-atomic}"), std::string::npos);

  // DMol3
  spec.code = DftCode::DMol3;
  const auto dmol = DftDeckDispatcher::generate(cell, spec);
  ASSERT_TRUE(dmol.has_value());
  EXPECT_NE(dmol->files.at("feo.input").find("DFT_D                   Grimme"), std::string::npos);
}

} // namespace
} // namespace correlation::decks
