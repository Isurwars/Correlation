/**
 * @file HubCalculationServiceTests.cpp
 * @brief Unit tests for HubCalculationService (project summaries, symmetry, and deck wizard).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/HubCalculationService.hpp"

#include <filesystem>
#include <gtest/gtest.h>

namespace correlation::app {
namespace {

core::Cell makeSimpleCubicSi() {
  core::Cell cell({static_cast<real_t>(5.43), static_cast<real_t>(5.43), static_cast<real_t>(5.43),
                   static_cast<real_t>(90.0), static_cast<real_t>(90.0),
                   static_cast<real_t>(90.0)});
  cell.addAtom("Si", {static_cast<real_t>(0.0), static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  return cell;
}

TEST(HubCalculationServiceTests, SummarizesCalculationResultAndSymmetry) {
  results::CalculationResult result;
  result.origin = results::CodeOrigin::CASTEP;
  result.source_path = "si.castep";
  result.converged = true;
  result.total_energy_ev = -214.5678;
  result.fermi_energy_ev = 5.123;

  results::ThermoSeries run;
  run.column_names = {"Step", "Temp"};
  run.columns["Step"] = {0.0, 1.0, 2.0, 3.0};
  run.columns["Temp"] = {300.0, 301.0, 299.0, 300.5};
  result.thermo_runs.push_back(run);

  const HubProjectSummary summary = HubCalculationService::summarizeResult(result);
  EXPECT_TRUE(summary.has_result);
  EXPECT_EQ(summary.origin_label, "CASTEP");
  EXPECT_EQ(summary.converged_label, "Converged");
  EXPECT_NE(summary.total_energy_ev.find("-214.5678"), std::string::npos);
  EXPECT_NE(summary.thermo_summary.find("1 run(s)"), std::string::npos);

  const auto sym = HubCalculationService::summarizeSymmetry(makeSimpleCubicSi());
  ASSERT_TRUE(sym.has_value()) << sym.error();
  EXPECT_NE(sym->find("221"), std::string::npos);
}

TEST(HubCalculationServiceTests, GeneratesCastepAndLammpsDecksToDirectory) {
  const core::Cell cell = makeSimpleCubicSi();
  const std::filesystem::path tmp_dir =
      std::filesystem::temp_directory_path() / "correlation_hub_deck_test";
  std::filesystem::remove_all(tmp_dir);

  HubDeckRequest castep_req;
  castep_req.code_index = 0;
  castep_req.preset_index = 2; // BandStructure
  castep_req.seed_name = "si_hub";
  const auto castep_res = HubCalculationService::generateDeck(cell, castep_req, tmp_dir / "castep");
  ASSERT_TRUE(castep_res.has_value()) << castep_res.error();
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "castep" / "si_hub.cell"));
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "castep" / "si_hub.param"));

  HubDeckRequest lammps_req;
  lammps_req.code_index = 1;
  lammps_req.preset_index = 1; // NVT
  lammps_req.seed_name = "si_md";
  const auto lammps_res = HubCalculationService::generateDeck(cell, lammps_req, tmp_dir / "lammps");
  ASSERT_TRUE(lammps_res.has_value()) << lammps_res.error();
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "lammps" / "in.si_md"));
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "lammps" / "si_md.data"));

  HubDeckRequest vasp_req;
  vasp_req.code_index = 2;
  vasp_req.preset_index = 1; // Relax
  vasp_req.cutoff_energy_ev = 520.0;
  vasp_req.kpoint_mp_spacing = 0.04;
  const auto vasp_res = HubCalculationService::generateDeck(cell, vasp_req, tmp_dir / "vasp");
  ASSERT_TRUE(vasp_res.has_value()) << vasp_res.error();
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "vasp" / "POSCAR"));
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "vasp" / "INCAR"));
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "vasp" / "KPOINTS"));
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / "vasp" / "POTCAR.spec"));

  std::filesystem::remove_all(tmp_dir);
}

} // namespace
} // namespace correlation::app
