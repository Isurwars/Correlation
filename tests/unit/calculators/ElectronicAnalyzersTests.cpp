/**
 * @file ElectronicAnalyzersTests.cpp
 * @brief Scientific validation tests for BandGapCalculator, DosAnalyzer, and BandStructureAnalyzer
 *        using real CASTEP 2025 runs (Si, MgO, Cu) and analytical parabolic bands.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/electronic/BandGapCalculator.hpp"
#include "calculators/electronic/BandStructureAnalyzer.hpp"
#include "calculators/electronic/DosAnalyzer.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>

namespace correlation::calculators::electronic {

namespace {

std::filesystem::path castepTestDataDir() {
  for (const auto *candidate :
       {"../../tests/data/castep", "../tests/data/castep", "tests/data/castep"}) {
    if (std::filesystem::is_directory(candidate)) {
      return {candidate};
    }
  }
  return {"../../tests/data/castep"};
}

} // namespace

TEST(ElectronicAnalyzersTests, SiliconBandGapAndDosSumRule) {
  const auto res =
      results::parsers::ResultParserFactory::instance().parseDirectory(castepTestDataDir(), "mp-149");
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_TRUE(res->bands.has_value());
  ASSERT_TRUE(res->pdos.has_value());
  ASSERT_TRUE(res->trajectory.has_value());

  const auto &bands = res->bands.value();
  const auto &pdos = res->pdos.value();
  const auto gap = BandGapCalculator::calculate(bands);
  ASSERT_TRUE(gap.has_value()) << gap.error();
  EXPECT_FALSE(gap->is_metal);
  EXPECT_FALSE(gap->is_direct);
  EXPECT_GT(gap->band_gap_ev, 0.35);
  EXPECT_LT(gap->band_gap_ev, 1.2);
  EXPECT_GE(gap->direct_gap_ev, gap->band_gap_ev);

  DosSettings settings;
  settings.energy_min_ev = -20.0;
  settings.energy_max_ev = 20.0;
  settings.energy_step_ev = 0.02;
  settings.sigma_ev = 0.15;
  const core::Cell si_cell = res->trajectory.value().getFrame(0);
  const auto dos = DosAnalyzer::calculate(bands, settings, &pdos, &si_cell);
  ASSERT_TRUE(dos.has_value()) << dos.error();
  // Sum rule: integral of total DOS over all bands = 2 * num_bands = 12.0 states/cell.
  EXPECT_NEAR(dos->integrated_dos.back(), 2.0 * static_cast<double>(bands.num_bands), 0.15);
  EXPECT_TRUE(dos->orbital_pdos.contains("s"));
  EXPECT_TRUE(dos->orbital_pdos.contains("p"));
  EXPECT_TRUE(dos->element_pdos.contains("Si"));
}

TEST(ElectronicAnalyzersTests, MgOInsulatorAndCuMetalDBandCenter) {
  const auto mgo =
      results::parsers::ResultParserFactory::instance().parseDirectory(castepTestDataDir(), "mp-1265");
  ASSERT_TRUE(mgo.has_value()) << mgo.error();
  ASSERT_TRUE(mgo->bands.has_value());
  const auto mgo_gap = BandGapCalculator::calculate(mgo->bands.value());
  ASSERT_TRUE(mgo_gap.has_value());
  EXPECT_FALSE(mgo_gap->is_metal);
  EXPECT_GT(mgo_gap->band_gap_ev, 3.5);

  const auto copper =
      results::parsers::ResultParserFactory::instance().parseDirectory(castepTestDataDir(), "mp-30");
  ASSERT_TRUE(copper.has_value()) << copper.error();
  ASSERT_TRUE(copper->bands.has_value());
  ASSERT_TRUE(copper->pdos.has_value());
  ASSERT_TRUE(copper->trajectory.has_value());
  const auto &cu_bands = copper->bands.value();
  const auto &cu_pdos = copper->pdos.value();
  const auto cu_gap = BandGapCalculator::calculate(cu_bands);
  ASSERT_TRUE(cu_gap.has_value());
  EXPECT_TRUE(cu_gap->is_metal);
  EXPECT_DOUBLE_EQ(cu_gap->band_gap_ev, 0.0);

  DosSettings settings;
  settings.energy_min_ev = -12.0;
  settings.energy_max_ev = 6.0;
  settings.energy_step_ev = 0.02;
  settings.sigma_ev = 0.15;
  const core::Cell cu_cell = copper->trajectory.value().getFrame(0);
  const auto cu_dos = DosAnalyzer::calculate(cu_bands, settings, &cu_pdos, &cu_cell);
  ASSERT_TRUE(cu_dos.has_value()) << cu_dos.error();
  ASSERT_TRUE(cu_dos->element_orbital_pdos.contains("Cu_d"));

  const auto d_center = DosAnalyzer::bandCenter(cu_dos->energies_ev,
                                                cu_dos->element_orbital_pdos.at("Cu_d"), -10.0, 2.0);
  ASSERT_TRUE(d_center.has_value());
  // Copper's filled 3d band center lies well below E_F (typically -2.2 to -3.0 eV in PBE).
  EXPECT_LT(*d_center, -1.0);
  EXPECT_GT(*d_center, -5.0);
}

TEST(ElectronicAnalyzersTests, ParabolicEffectiveMassExactness) {
  // Simple cubic cell a = 2*pi A => reciprocal lattice b = 1.0 A^-1.
  constexpr double LATTICE_A = 2.0 * 3.14159265358979323846;
  core::Cell cell({static_cast<real_t>(LATTICE_A), static_cast<real_t>(LATTICE_A),
                   static_cast<real_t>(LATTICE_A), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                      static_cast<real_t>(0.0)});

  constexpr double HBAR_SQ_OVER_ME = 7.619964231073853;
  constexpr double TARGET_MASS = 0.5;

  results::ElectronicBands bands;
  bands.num_spins = 1;
  bands.num_kpoints = 11;
  bands.num_bands = 2;
  bands.fermi_energy_ev = 0.0;
  bands.eigenvalues_ev.resize(22);

  for (size_t idx = 0; idx < 11U; ++idx) {
    const double k_val = -0.25 + 0.05 * static_cast<double>(idx);
    bands.kpoints.push_back({k_val, 0.0, 0.0});
    bands.kpoint_weights.push_back(1.0 / 11.0);
    bands.eigenvalues_ev[idx * 2U] = -1.0 - (HBAR_SQ_OVER_ME / (2.0 * TARGET_MASS)) * k_val * k_val;
    bands.eigenvalues_ev[idx * 2U + 1U] =
        1.0 + (HBAR_SQ_OVER_ME / (2.0 * TARGET_MASS)) * k_val * k_val;
  }

  const auto band_struct = BandStructureAnalyzer::analyze(bands, cell, true);
  ASSERT_TRUE(band_struct.has_value()) << band_struct.error();
  EXPECT_FALSE(band_struct->gap.is_metal);
  EXPECT_TRUE(band_struct->gap.is_direct);
  EXPECT_NEAR(band_struct->gap.band_gap_ev, 2.0, 1e-6);

  const auto m_elec = BandStructureAnalyzer::effectiveMass(*band_struct, 0, 1, 5);
  ASSERT_TRUE(m_elec.has_value()) << m_elec.error();
  EXPECT_NEAR(m_elec->effective_mass_me, 0.5, 1e-4);

  const auto m_hole = BandStructureAnalyzer::effectiveMass(*band_struct, 0, 0, 5);
  ASSERT_TRUE(m_hole.has_value()) << m_hole.error();
  EXPECT_NEAR(m_hole->effective_mass_me, -0.5, 1e-4);
}

} // namespace correlation::calculators::electronic
