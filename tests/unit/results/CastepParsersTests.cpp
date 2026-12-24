/**
 * @file CastepParsersTests.cpp
 * @brief Golden-file and synthetic unit tests for CASTEP result parsers
 *        (.castep, .bands, .pdos_weights, .pdos_bin, .phonon, .phonon_dos, .den_fmt).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/CastepBandsParser.hpp"
#include "results/parsers/CastepDensityReader.hpp"
#include "results/parsers/CastepOutputParser.hpp"
#include "results/parsers/CastepPdosParser.hpp"
#include "results/parsers/CastepPhononParser.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <numeric>

namespace correlation::results::parsers {

namespace {

std::filesystem::path castepTestDataDir() {
  for (const auto *candidate :
       {"../../tests/data/castep", "../tests/data/castep", "tests/data/castep"}) {
    if (std::filesystem::is_directory(candidate)) {
      return std::filesystem::path(candidate);
    }
  }
  return std::filesystem::path("../../tests/data/castep");
}

} // namespace

TEST(CastepParsersTests, ParsesSiliconDirectoryEndToEnd) {
  const auto dir = castepTestDataDir();
  const auto res = ResultParserFactory::instance().parseDirectory(dir, "mp-149");
  ASSERT_TRUE(res.has_value()) << res.error();

  EXPECT_EQ(res->origin, CodeOrigin::CASTEP);
  EXPECT_TRUE(res->converged);
  EXPECT_NE(res->code_version.find("2025"), std::string::npos);

  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_NEAR(*res->total_energy_ev, -441.9208875716, 1e-6);

  ASSERT_TRUE(res->hasTrajectory());
  ASSERT_EQ(res->trajectory->getFrameCount(), 1U);
  EXPECT_EQ(res->trajectory->getFrame(0).atomCount(), 2U);
  EXPECT_EQ(res->forces_ev_a.size(), 2U);
  EXPECT_TRUE(res->stress.has_value());
  EXPECT_EQ(res->mulliken_charges.size(), 2U);
  ASSERT_FALSE(res->ionic_history.empty());
  EXPECT_GE(res->ionic_history.front().scf_steps.size(), 5U);

  ASSERT_TRUE(res->hasBands());
  EXPECT_EQ(res->bands->num_kpoints, 172);
  EXPECT_EQ(res->bands->num_spins, 1);
  EXPECT_EQ(res->bands->num_bands, 6);
  EXPECT_NEAR(res->bands->num_electrons, 8.0, 1e-6);
  const double wsum = std::accumulate(res->bands->kpoint_weights.begin(),
                                      res->bands->kpoint_weights.end(), 0.0);
  EXPECT_NEAR(wsum, 1.0, 1e-6);
  // First eigenvalue at k=0 (Hartree -> eV): -0.26861477 * 27.211386245988 = -7.30938 eV
  EXPECT_NEAR(res->bands->eigenvalue(0, 0, 0), -0.26861477 * 27.211386245988, 1e-4);

  ASSERT_TRUE(res->hasPdos());
  EXPECT_EQ(res->pdos->num_kpoints, 172);
  EXPECT_EQ(res->pdos->num_spins, 1);
  EXPECT_EQ(res->pdos->num_bands, 6);
  EXPECT_GT(res->pdos->num_orbitals, 0);
  // Sum of PDOS weights over all orbitals for band 0 at k=0 should be close to 1.0.
  double orb_sum = 0.0;
  for (int o = 0; o < res->pdos->num_orbitals; ++o) {
    orb_sum += res->pdos->weight(0, 0, 0, o);
  }
  EXPECT_NEAR(orb_sum, 1.0, 0.15);
}

TEST(CastepParsersTests, ParsesMgOAndCuAndBiSocAndCellulosePdosBin) {
  const auto dir = castepTestDataDir();

  const auto mgo = ResultParserFactory::instance().parseDirectory(dir, "mp-1265");
  ASSERT_TRUE(mgo.has_value()) << mgo.error();
  ASSERT_TRUE(mgo->total_energy_ev.has_value());
  EXPECT_NEAR(*mgo->total_energy_ev, -572.7975394161, 1e-6);
  ASSERT_TRUE(mgo->hasBands());
  ASSERT_TRUE(mgo->hasPdos());

  const auto cu = ResultParserFactory::instance().parseDirectory(dir, "mp-30");
  ASSERT_TRUE(cu.has_value()) << cu.error();
  ASSERT_TRUE(cu->total_energy_ev.has_value());
  EXPECT_NEAR(*cu->total_energy_ev, -1394.788904467, 1e-5);
  ASSERT_TRUE(cu->hasPdos());

  const auto bi_soc = ResultParserFactory::instance().parseDirectory(dir, "bi_soc");
  ASSERT_TRUE(bi_soc.has_value()) << bi_soc.error();
  ASSERT_TRUE(bi_soc->hasBands());
  EXPECT_GT(bi_soc->bands->num_bands, 0);

  // Cellulose uses .pdos_bin (with 2-record fversion + fheader preamble)
  const auto cellu = ResultParserFactory::instance().parseDirectory(dir, "cellulose_2000");
  ASSERT_TRUE(cellu.has_value()) << cellu.error();
  ASSERT_TRUE(cellu->hasBands());
  ASSERT_TRUE(cellu->hasPdos());
  EXPECT_GT(cellu->pdos->num_orbitals, 0);
}

TEST(CastepParsersTests, ParsesSyntheticPhononAndPhononDos) {
  const auto tmp_dir = std::filesystem::temp_directory_path() / "corr_castep_phonon_test";
  std::filesystem::create_directories(tmp_dir);

  const auto phonon_path = tmp_dir / "si_test.phonon";
  {
    std::ofstream out(phonon_path);
    out << " BEGIN header\n"
        << " Number of ions     2\n"
        << " Number of branches 6\n"
        << " Number of wavevectors 1\n"
        << " Frequencies in cm-1\n"
        << " END header\n"
        << " q-pt=    1    0.000000  0.000000  0.000000      1.0000000000\n"
        << "      1    0.000000     0.000000     0.000000\n"
        << "      2    0.000000     0.000000     0.000000\n"
        << "      3    0.000000     0.000000     0.000000\n"
        << "      4  515.200000     0.000000    12.500000\n"
        << "      5  515.200000     0.000000    12.500000\n"
        << "      6  515.200000     0.000000    12.500000\n"
        << "                        Phonon Eigenvectors\n"
        << "Mode Ion                X                                   Y                                   Z\n"
        << "   4   1   0.707107  0.000000   0.000000  0.000000   0.000000  0.000000\n"
        << "   4   2  -0.707107  0.000000   0.000000  0.000000   0.000000  0.000000\n";
  }

  const auto dos_path = tmp_dir / "si_test.phonon_dos";
  {
    std::ofstream out(dos_path);
    out << "# Frequency(cm-1) DOS\n"
        << "   0.0   0.00\n"
        << " 250.0   0.15\n"
        << " 515.0   0.85\n";
  }

  const auto res = ResultParserFactory::instance().parseDirectory(tmp_dir, "si_test");
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_TRUE(res->hasPhonons());
  EXPECT_EQ(res->phonons->num_atoms, 2);
  ASSERT_EQ(res->phonons->qpoints.size(), 1U);
  ASSERT_EQ(res->phonons->modes_by_qpoint[0].size(), 6U);
  EXPECT_NEAR(res->phonons->modes_by_qpoint[0][3].frequency_cm1, 515.2, 1e-6);
  EXPECT_NEAR(res->phonons->modes_by_qpoint[0][3].frequency_thz, 515.2 * 0.0299792458, 1e-6);
  ASSERT_TRUE(res->phonons->modes_by_qpoint[0][3].raman_activity.has_value());
  EXPECT_NEAR(*res->phonons->modes_by_qpoint[0][3].raman_activity, 12.5, 1e-6);
  ASSERT_EQ(res->phonons->modes_by_qpoint[0][3].eigenvectors.size(), 2U);
  EXPECT_NEAR(res->phonons->modes_by_qpoint[0][3].eigenvectors[0][0].real(), 0.707107, 1e-6);
  EXPECT_NEAR(res->phonons->modes_by_qpoint[0][3].eigenvectors[1][0].real(), -0.707107, 1e-6);
  EXPECT_EQ(res->phonons->dos_frequencies_cm1.size(), 3U);
  EXPECT_NEAR(res->phonons->dos_values[2], 0.85, 1e-6);

  std::filesystem::remove(phonon_path);
  std::filesystem::remove(dos_path);
  std::filesystem::remove(tmp_dir);
}

TEST(CastepParsersTests, ParsesSyntheticDenFmtWithSpinDensity) {
  const auto tmp_path = std::filesystem::temp_directory_path() / "corr_test_spin.den_fmt";
  {
    std::ofstream out(tmp_path);
    out << "BEGIN header\n"
        << "Real Lattice(A)\n"
        << "   4.000000   0.000000   0.000000\n"
        << "   0.000000   4.000000   0.000000\n"
        << "   0.000000   0.000000   4.000000\n"
        << "   2   2   2   ! fine FFT grid along <a,b,c>\n"
        << "END header\n";
    for (int ix = 1; ix <= 2; ++ix) {
      for (int iy = 1; iy <= 2; ++iy) {
        for (int iz = 1; iz <= 2; ++iz) {
          out << ix << " " << iy << " " << iz << " " << 1.5 << " " << 0.25 << "\n";
        }
      }
    }
  }

  const auto res = ResultParserFactory::instance().parseFile(tmp_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  ASSERT_EQ(res->grids.size(), 2U);
  const auto *chg = res->findGrid("charge_density");
  const auto *spn = res->findGrid("spin_density");
  ASSERT_NE(chg, nullptr);
  ASSERT_NE(spn, nullptr);
  EXPECT_NEAR(chg->integrate(), 1.5 * 64.0, 1e-5);
  EXPECT_NEAR(spn->integrate(), 0.25 * 64.0, 1e-5);

  std::filesystem::remove(tmp_path);
}

} // namespace correlation::results::parsers
