/**
 * @file Phase4SpecialistEnginesTests.cpp
 * @brief Physical sum-rule unit tests for Phase 4 engines: OptaDOS (adaptive DOS, JDOS, SLME),
 *        Soprano NMR (Haeberlen/Herzfeld-Berger/MAS), VASPKIT VRH elasticity + catalysis thermo,
 *        and Euphonic powder INS S(Q, w).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/MechanicalAndCatalysisAnalyzer.hpp"
#include "calculators/electronic/NmrSpectrumAnalyzer.hpp"
#include "calculators/electronic/OptaDosCalculator.hpp"
#include "calculators/phonon/NeutronScatteringCalculator.hpp"

#include <array>
#include <complex>
#include <gtest/gtest.h>
#include <vector>

namespace correlation::calculators {
namespace {

TEST(Phase4SpecialistEnginesTests, AdaptiveDosConservesTotalStateCountAndComputesJdosAndSlme) {
  results::ElectronicBands bands{};
  bands.num_spins = 1;
  bands.num_kpoints = 2;
  bands.num_bands = 2;
  bands.fermi_energy_ev = 0.0;
  bands.kpoint_weights = {0.5, 0.5};
  bands.eigenvalues_ev = {-1.0, 1.5, -0.5, 2.0}; // 2 bands * spin_deg(2) = 4 states total

  electronic::AdaptiveDosSettings dos_cfg{};
  dos_cfg.energy_min_ev = -4.0;
  dos_cfg.energy_max_ev = 5.0;
  dos_cfg.energy_step_ev = 0.02;
  const auto dos = electronic::OptaDosCalculator::calculateAdaptiveDos(bands, dos_cfg);
  ASSERT_TRUE(dos.has_value()) << dos.error();
  EXPECT_NEAR(dos->integrated_states, 4.0, 0.05);

  const auto jdos = electronic::OptaDosCalculator::calculateJdos(bands);
  ASSERT_TRUE(jdos.has_value()) << jdos.error();
  // Transitions at 2.5 eV -> index 50 (step 0.05 eV) should be strictly positive
  EXPECT_GT(jdos->jdos[50], 0.5);

  std::vector<double> energies;
  std::vector<double> alpha;
  for (int idx = 0; idx <= 80; ++idx) {
    const double eng = 0.05 * static_cast<double>(idx);
    energies.push_back(eng);
    alpha.push_back(eng >= 1.3 ? 1.0e5 : 0.0);
  }
  const auto slme = electronic::OptaDosCalculator::calculateSlme(
      energies, alpha, {.band_gap_ev = 1.3, .direct_gap_ev = 1.3, .thickness_um = 1.0});
  ASSERT_TRUE(slme.has_value()) << slme.error();
  EXPECT_GT(slme->efficiency_percent, 15.0);
  EXPECT_LT(slme->efficiency_percent, 40.0);
  EXPECT_NEAR(slme->radiative_fraction, 1.0, 1e-9);
}

TEST(Phase4SpecialistEnginesTests, NmrAnalyzerComputesHaeberlenHerzfeldBergerAndMasSpectrum) {
  results::NmrData nmr{};
  results::NmrAtomData site{};
  site.species = "Si";
  site.atom_index = 0;
  site.shielding_tensor = {{{{100.0, 0.0, 0.0}, {0.0, 120.0, 0.0}, {0.0, 0.0, 170.0}}}};
  nmr.atoms.push_back(site);

  const auto analyzed = electronic::NmrSpectrumAnalyzer::analyzeSite(site, 320.0);
  ASSERT_TRUE(analyzed.has_value()) << analyzed.error();
  // iso = (100+120+170)/3 = 130.0 ppm -> shift = 320 - 130 = 190 ppm
  EXPECT_NEAR(analyzed->shielding_iso_ppm, 130.0, 1e-6);
  EXPECT_NEAR(analyzed->chemical_shift_iso_ppm, 190.0, 1e-6);
  EXPECT_NEAR(analyzed->hb_span_ppm, 70.0, 1e-6);
  EXPECT_NEAR(analyzed->hb_skew, 3.0 * (130.0 - 120.0) / 70.0, 1e-6);
  EXPECT_NEAR(analyzed->haeberlen_aniso_ppm, 40.0, 1e-6);

  electronic::MasNmrSettings mas_cfg{};
  mas_cfg.species_filter = "Si";
  mas_cfg.reference_shielding_ppm = 320.0;
  mas_cfg.ppm_min = 150.0;
  mas_cfg.ppm_max = 230.0;
  mas_cfg.ppm_step = 1.0;
  const auto spec = electronic::NmrSpectrumAnalyzer::simulateMasSpectrum(nmr, mas_cfg);
  ASSERT_TRUE(spec.has_value()) << spec.error();
  // Peak at 190 ppm -> index 40
  EXPECT_GT(spec->intensity[40], spec->intensity[0]);
}

TEST(Phase4SpecialistEnginesTests, VrhElasticIsotropyBornStabilityAndCatalysisZpe) {
  // Exact isotropic elastic tensor: lambda = 100 GPa, mu = 50 GPa -> C11=200, C12=100, C44=50
  std::array<std::array<double, 6>, 6> iso_c{};
  for (size_t idx = 0U; idx < 3U; ++idx) {
    iso_c.at(idx).at(idx) = 200.0;
    iso_c.at(idx + 3U).at(idx + 3U) = 50.0;
  }
  iso_c[0][1] = iso_c[1][0] = iso_c[0][2] = iso_c[2][0] = iso_c[1][2] = iso_c[2][1] = 100.0;

  const auto mech = analysis::thermo::MechanicalAndCatalysisAnalyzer::analyzeElasticTensor(iso_c);
  ASSERT_TRUE(mech.has_value()) << mech.error();
  EXPECT_TRUE(mech->born_stable);
  EXPECT_NEAR(mech->bulk_hill_gpa, 100.0 + (2.0 / 3.0) * 50.0, 1e-6);
  EXPECT_NEAR(mech->shear_hill_gpa, 50.0, 1e-6);
  EXPECT_NEAR(mech->universal_anisotropy, 0.0, 1e-9);

  // Unstable tensor (negative C44) must fail Born stability
  auto unstable_c = iso_c;
  unstable_c[3][3] = -10.0;
  const auto bad = analysis::thermo::MechanicalAndCatalysisAnalyzer::analyzeElasticTensor(unstable_c);
  ASSERT_TRUE(bad.has_value());
  EXPECT_FALSE(bad->born_stable);

  // Catalysis ZPE check: 1000 cm^-1 + imaginary -50 cm^-1 (ignored)
  const std::vector<double> freqs = {-50.0, 1000.0};
  const auto cat =
      analysis::thermo::MechanicalAndCatalysisAnalyzer::computeAdsorbateThermo(freqs, 298.15);
  ASSERT_TRUE(cat.has_value()) << cat.error();
  EXPECT_EQ(cat->active_modes, 1U);
  EXPECT_NEAR(cat->zpe_ev, 0.5 * 1000.0 * 1.2398419843320026e-4, 1e-6);
}

TEST(Phase4SpecialistEnginesTests, PowderInsProducesPeakAtOpticalPhononEnergy) {
  results::PhononData phonons{};
  phonons.num_atoms = 1;
  results::PhononMode opt_mode{};
  opt_mode.frequency_cm1 = 403.277; // ~50.0 meV
  opt_mode.eigenvectors = {{std::complex<double>(1.0, 0.0), std::complex<double>(0.0, 0.0),
                            std::complex<double>(0.0, 0.0)}};
  phonons.modes_by_qpoint.push_back({opt_mode});

  const std::vector<double> masses = {28.085};
  const std::vector<double> lengths = {4.149};
  phonon::InsSettings cfg{};
  cfg.num_q_bins = 5U;
  cfg.num_omega_bins = 101U;
  cfg.omega_min_mev = 0.0;
  cfg.omega_max_mev = 100.0;
  cfg.sigma_mev = 2.0;

  const auto ins = phonon::NeutronScatteringCalculator::calculatePowderIns(phonons, masses, lengths, cfg);
  ASSERT_TRUE(ins.has_value()) << ins.error();
  // Peak at 50 meV (bin 50) must far exceed 10 meV (bin 10)
  EXPECT_GT(ins->at(2U, 50U), 10.0 * ins->at(2U, 10U));
  EXPECT_THROW((void)ins->at(2U, 999U), std::out_of_range);
}

TEST(Phase4SpecialistEnginesTests, HandlesEdgeCasesAndInvalidInputsSafely) {
  // Undersized eigenvalue buffer must return error, not std::terminate
  results::ElectronicBands bad_bands{};
  bad_bands.num_spins = 1;
  bad_bands.num_kpoints = 2;
  bad_bands.num_bands = 2;
  EXPECT_FALSE(electronic::OptaDosCalculator::calculateAdaptiveDos(bad_bands).has_value());
  EXPECT_FALSE(electronic::OptaDosCalculator::calculateJdos(bad_bands).has_value());

  // Deeply indirect band gap -> radiative fraction ~ 0 -> 0% SLME (no unphysical jump)
  const std::vector<double> energies = {0.0, 1.0, 2.0, 3.0};
  const std::vector<double> alpha = {0.0, 1e5, 1e5, 1e5};
  const auto indirect_slme = electronic::OptaDosCalculator::calculateSlme(
      energies, alpha, {.band_gap_ev = 1.0, .direct_gap_ev = 4.0, .thickness_um = 1.0});
  ASSERT_TRUE(indirect_slme.has_value());
  EXPECT_DOUBLE_EQ(indirect_slme->efficiency_percent, 0.0);

  // Singular zero stiffness tensor must leave Hill/derived moduli at 0
  const std::array<std::array<double, 6>, 6> zero_c{};
  const auto sing = analysis::thermo::MechanicalAndCatalysisAnalyzer::analyzeElasticTensor(zero_c);
  ASSERT_TRUE(sing.has_value());
  EXPECT_FALSE(sing->born_stable);
  EXPECT_DOUBLE_EQ(sing->bulk_hill_gpa, 0.0);
  EXPECT_DOUBLE_EQ(sing->young_modulus_gpa, 0.0);

  // Negative freq_cutoff_cm1 must not allow 0/negative modes to cause NaN
  const std::vector<double> bad_freqs = {-100.0, 0.0, 500.0};
  const auto cat = analysis::thermo::MechanicalAndCatalysisAnalyzer::computeAdsorbateThermo(
      bad_freqs, 300.0, -50.0);
  ASSERT_TRUE(cat.has_value());
  EXPECT_EQ(cat->active_modes, 1U);
  EXPECT_TRUE(std::isfinite(cat->gibbs_correction_ev));

  // Negative Debye-Waller u^2 rejected
  results::PhononData phonons{};
  phonons.modes_by_qpoint.push_back({results::PhononMode{.frequency_cm1 = 200.0}});
  const std::vector<double> masses = {28.0};
  const std::vector<double> lengths = {4.0};
  EXPECT_FALSE(phonon::NeutronScatteringCalculator::calculatePowderIns(
                   phonons, masses, lengths, {.debye_waller_u2 = -0.01})
                   .has_value());
}

} // namespace
} // namespace correlation::calculators
