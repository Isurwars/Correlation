/**
 * @file QeParserTests.cpp
 * @brief Unit tests for QE pw.x stdout, data-file-schema.xml, bands.dat, and dos.dat parsers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "results/parsers/QeElectronicParser.hpp"
#include "results/parsers/QeOutputParser.hpp"
#include "results/parsers/ResultParserFactory.hpp"

#include <filesystem>
#include <fstream>
#include <gtest/gtest.h>

namespace correlation::results::parsers {
namespace {

TEST(QeParserTests, ParsesPwStdoutEnergyFermiForcesStressAndConvergence) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_qe_parser_test";
  std::filesystem::create_directories(temp_dir);
  const auto pwo_path = temp_dir / "si.pwo";
  {
    std::ofstream out(pwo_path);
    out << "     Program PWSCF v.7.2 starts on  1Jan2027\n"
        << "!    total energy              =     -15.84000000 Ry\n"
        << "     the Fermi energy is     6.2500 ev\n"
        << "     Forces acting on atoms (cartesian axes, Ry/au):\n"
        << "     atom    1 type  1   force =     0.01000000   -0.02000000    0.00000000\n"
        << "     Total force =     0.022361\n"
        << "          total   stress  (Ry/bohr**3)                   (kbar)     P=    10.00\n"
        << "   0.00010000   0.00000000   0.00000000         10.00        0.00        0.00\n"
        << "   0.00000000   0.00010000   0.00000000          0.00       10.00        0.00\n"
        << "   0.00000000   0.00000000   0.00010000          0.00        0.00       10.00\n"
        << "   JOB DONE.\n";
  }

  const auto res = ResultParserFactory::instance().parseFile(pwo_path);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_EQ(res->origin, CodeOrigin::QuantumEspresso);
  EXPECT_TRUE(res->converged);
  ASSERT_TRUE(res->total_energy_ev.has_value());
  EXPECT_NEAR(*res->total_energy_ev, -15.84 * 13.605693122994, 1e-4);
  ASSERT_TRUE(res->fermi_energy_ev.has_value());
  EXPECT_NEAR(*res->fermi_energy_ev, 6.25, 1e-6);
  ASSERT_EQ(res->forces_ev_a.size(), 1U);
  EXPECT_NEAR(res->forces_ev_a[0].x(), 0.01 * 25.71104309541616, 1e-4);
  ASSERT_TRUE(res->stress.has_value());
  EXPECT_NEAR(res->stress->gpa[0][0], 1.0, 1e-6);

  std::filesystem::remove_all(temp_dir);
}

TEST(QeParserTests, ParsesBandsAndDosAndMergesDirectory) {
  const auto temp_dir = std::filesystem::temp_directory_path() / "corr_qe_dir_test";
  std::filesystem::create_directories(temp_dir);
  {
    std::ofstream out(temp_dir / "data-file-schema.xml");
    out << "<qes:espresso><output><convergence_info><scf_conv>"
        << "<convergence_achieved>true</convergence_achieved></scf_conv></convergence_info>"
        << "<total_energy><etot>-7.92</etot></total_energy>"
        << "<band_structure><fermi_energy>0.25</fermi_energy></band_structure>"
        << "</output></qes:espresso>\n";
  }
  {
    std::ofstream out(temp_dir / "si.bands.dat");
    out << " &plot nbnd=   4, nks=   2 /\n"
        << "   0.000000  0.000000  0.000000\n"
        << "  -5.000   1.000   2.000   6.000\n"
        << "   0.500000  0.000000  0.000000\n"
        << "  -4.500   1.200   2.500   5.800\n";
  }
  {
    std::ofstream out(temp_dir / "si.dos.dat");
    out << "#  E (eV)   dosup(E)   dosdw(E)   Int dos(E) EFermi =    6.802 eV\n"
        << "  -2.000   0.500   0.400   0.900\n"
        << "   0.000   1.200   1.100   3.200\n";
  }

  const auto merged = ResultParserFactory::instance().parseDirectory(temp_dir);
  ASSERT_TRUE(merged.has_value()) << merged.error();
  EXPECT_EQ(merged->origin, CodeOrigin::QuantumEspresso);
  EXPECT_TRUE(merged->converged);
  ASSERT_TRUE(merged->bands.has_value());
  EXPECT_EQ(merged->bands->num_kpoints, 2);
  EXPECT_EQ(merged->bands->num_bands, 4);
  EXPECT_NEAR(merged->bands->eigenvalue(0, 1, 3), 5.8, 1e-6);
  ASSERT_TRUE(merged->dos.has_value());
  EXPECT_EQ(merged->dos->num_spins, 2);
  EXPECT_EQ(merged->dos->energies_ev.size(), 2U);

  std::filesystem::remove_all(temp_dir);
}

} // namespace
} // namespace correlation::results::parsers
