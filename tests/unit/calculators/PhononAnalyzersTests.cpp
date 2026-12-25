/**
 * @file PhononAnalyzersTests.cpp
 * @brief Scientific validation tests for PhononThermodynamics (ZPE, Dulong-Petit Cv limit),
 *        PhononSpectrumAnalyzer (DOS/IR/Raman), and PhononModeAnimator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/phonon/PhononModeAnimator.hpp"
#include "calculators/phonon/PhononSpectrumAnalyzer.hpp"
#include "calculators/phonon/PhononThermodynamics.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <complex>

namespace correlation::calculators::phonon {

namespace {

results::PhononData makeEinsteinCrystal(int n_modes, double freq_cm1, bool with_imaginary = false) {
  results::PhononData data;
  data.num_atoms = n_modes / 3;
  data.qpoints.push_back({0.0, 0.0, 0.0});
  data.qpoint_weights.push_back(1.0);
  data.modes_by_qpoint.emplace_back();

  if (with_imaginary) {
    results::PhononMode imag_mode;
    imag_mode.frequency_cm1 = -45.0;
    imag_mode.frequency_thz = -45.0 * 0.0299792458;
    data.modes_by_qpoint[0].push_back(imag_mode);
  }

  for (int i = 0; i < n_modes; ++i) {
    results::PhononMode m;
    m.frequency_cm1 = freq_cm1;
    m.frequency_thz = freq_cm1 * 0.0299792458;
    if (i == 0) {
      m.ir_intensity = 5.0;
    }
    if (i == 1) {
      m.raman_activity = 12.0;
    }
    data.modes_by_qpoint[0].push_back(m);
  }
  return data;
}

} // namespace

TEST(PhononAnalyzersTests, ThermodynamicsSatisfiesZpeAndDulongPetitLimit) {
  constexpr double kFreq = 500.0; // cm^-1
  constexpr double kCm1ToEv = 1.2398419843320026e-4;
  constexpr double kGasConstJ = 8.31446261815324;

  const auto phonons = makeEinsteinCrystal(6, kFreq, true);
  const auto thermo = PhononThermodynamics::calculate(phonons, {0.0, 100.0, 300.0, 10000.0});
  ASSERT_TRUE(thermo.has_value()) << thermo.error();

  EXPECT_EQ(thermo->skipped_modes, 1);
  const double expected_zpe = 6.0 * 0.5 * kFreq * kCm1ToEv;
  EXPECT_NEAR(thermo->zero_point_energy_ev, expected_zpe, 1e-10);

  // T = 0 K: F(0) = ZPE, S(0) = 0, Cv(0) = 0
  EXPECT_NEAR(thermo->points[0].free_energy_ev, expected_zpe, 1e-10);
  EXPECT_DOUBLE_EQ(thermo->points[0].entropy_ev_per_k, 0.0);
  EXPECT_DOUBLE_EQ(thermo->points[0].heat_capacity_ev_per_k, 0.0);

  // Monotonicity: F decreases with T, S increases with T
  EXPECT_LT(thermo->points[2].free_energy_ev, thermo->points[1].free_energy_ev);
  EXPECT_GT(thermo->points[2].entropy_ev_per_k, thermo->points[1].entropy_ev_per_k);

  // High-T Dulong-Petit limit: Cv -> 6 * R = 49.8868 J/(mol*K)
  EXPECT_NEAR(thermo->points[3].heat_capacity_j_per_mol_k, 6.0 * kGasConstJ, 0.25);
}

TEST(PhononAnalyzersTests, BroadenedSpectraCaptureDosIrAndRamanPeaks) {
  const auto phonons = makeEinsteinCrystal(6, 515.0);
  PhononSpectrumSettings settings;
  settings.freq_min_cm1 = 0.0;
  settings.freq_max_cm1 = 1000.0;
  settings.freq_step_cm1 = 1.0;
  settings.sigma_cm1 = 10.0;
  settings.kernel = electronic::BroadeningKind::Gaussian;

  const auto spec = PhononSpectrumAnalyzer::calculate(phonons, settings);
  ASSERT_TRUE(spec.has_value()) << spec.error();

  // Integrated DOS should equal 6 modes
  double dos_int = 0.0;
  for (size_t i = 1; i < spec->frequencies_cm1.size(); ++i) {
    dos_int += 0.5 * (spec->phonon_dos[i - 1] + spec->phonon_dos[i]) * settings.freq_step_cm1;
  }
  EXPECT_NEAR(dos_int, 6.0, 1e-2);

  // IR and Raman peaks centered at 515 cm^-1
  EXPECT_GT(spec->ir_spectrum[515], 0.15);
  EXPECT_GT(spec->raman_spectrum[515], 0.35);
  EXPECT_LT(spec->ir_spectrum[100], 1e-6);
}

TEST(PhononAnalyzersTests, ModeAnimatorGeneratesExactAntiPhaseDisplacements) {
  core::Cell cell({static_cast<real_t>(4.0), static_cast<real_t>(4.0), static_cast<real_t>(4.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                      static_cast<real_t>(0.0)});
  cell.addAtom("Si", {static_cast<real_t>(2.0), static_cast<real_t>(2.0),
                      static_cast<real_t>(2.0)});

  results::PhononData phonons;
  phonons.num_atoms = 2;
  phonons.qpoints.push_back({0.0, 0.0, 0.0});
  results::PhononMode mode;
  mode.frequency_cm1 = 515.0;
  mode.eigenvectors = {
      {std::complex<double>{1.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}},
      {std::complex<double>{-1.0, 0.0}, {0.0, 0.0}, {0.0, 0.0}},
  };
  phonons.modes_by_qpoint.push_back({mode});

  ModeAnimationSettings settings;
  settings.amplitude_a = 0.25;
  settings.num_frames = 8;
  settings.supercell = {2, 1, 1};

  const auto traj = PhononModeAnimator::animate(cell, phonons, settings);
  ASSERT_TRUE(traj.has_value()) << traj.error();
  ASSERT_EQ(traj->getFrameCount(), 8U);
  EXPECT_EQ(traj->getFrame(0).atomCount(), 4U);

  // Frame 0 (phi=0): atom 0 displaced +0.25 A, atom 1 displaced -0.25 A along x
  EXPECT_NEAR(static_cast<double>(traj->getFrame(0).atoms()[0].position().x()), 0.25, 1e-5);
  EXPECT_NEAR(static_cast<double>(traj->getFrame(0).atoms()[1].position().x()), 1.75, 1e-5);

  // Frame 4 (phi=pi): exact opposite phase
  EXPECT_NEAR(static_cast<double>(traj->getFrame(4).atoms()[0].position().x()), -0.25, 1e-5);
  EXPECT_NEAR(static_cast<double>(traj->getFrame(4).atoms()[1].position().x()), 2.25, 1e-5);
}

} // namespace correlation::calculators::phonon
