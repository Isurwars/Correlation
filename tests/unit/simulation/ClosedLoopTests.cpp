/**
 * @file ClosedLoopTests.cpp
 * @brief Physics and workflow validation tests for v6.0 Closed Loop modules:
 *        Hybrid RMC+MLIP, ActiveLearningSelector, ConvergenceWorkflow, HpcJobBatcher, and
 *        ConvexHullAnalyzer.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/thermo/ConvexHullAnalyzer.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "decks/ConvergenceWorkflow.hpp"
#include "decks/HpcJobBatcher.hpp"
#include "inverse/engine/RMCConfig.hpp"
#include "inverse/engine/RMCReplica.hpp"
#include "math/Precision.hpp"
#include "mlip/MLIPInterface.hpp"
#include "simulation/ActiveLearningSelector.hpp"

#include <gtest/gtest.h>

#include <filesystem>
#include <fstream>
#include <string>
#include <vector>

namespace {

using correlation::real_t;
using correlation::analysis::thermo::ConvexHullAnalyzer;
using correlation::analysis::thermo::PhaseEntry;
using correlation::core::Cell;
using correlation::core::Trajectory;
using correlation::decks::ConvergenceCode;
using correlation::decks::ConvergenceSweepKind;
using correlation::decks::ConvergenceSweepSpec;
using correlation::decks::ConvergenceWorkflow;
using correlation::decks::HpcJobBatcher;
using correlation::decks::HpcJobSpec;
using correlation::decks::HpcScheduler;
using correlation::inverse::RMCConfig;
using correlation::inverse::RMCReplica;
using correlation::inverse::RMCWeights;
using correlation::math::Vector3;
using correlation::mlip::MLIPInterface;
using correlation::mlip::MLIPOutput;
using correlation::simulation::ActiveLearningDeckCode;
using correlation::simulation::ActiveLearningOptions;
using correlation::simulation::ActiveLearningSelector;
using correlation::simulation::SelectionStrategy;

class HarmonicWellModel final : public MLIPInterface {
public:
  explicit HarmonicWellModel(Vector3<real_t> center) : center_(center) {}

  [[nodiscard]] std::string getModelName() const override { return "HarmonicWellModel"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    double energy = 0.0;
    for (const auto &atom : cell.atoms()) {
      const auto diff = cell.minimumImage(atom.position() - center_);
      const auto dx_val = static_cast<double>(diff.x());
      const auto dy_val = static_cast<double>(diff.y());
      const auto dz_val = static_cast<double>(diff.z());
      energy += 0.5 * (dx_val * dx_val + dy_val * dy_val + dz_val * dz_val);
    }
    out.total_energy = static_cast<real_t>(energy);
    out.energy_variance = static_cast<real_t>(energy * energy);
    out.force_variances.assign(cell.atomCount(), static_cast<real_t>(energy));
    return out;
  }

private:
  Vector3<real_t> center_;
};

Cell makeSimpleCell(const std::vector<Vector3<real_t>> &positions) {
  Cell cell({10.0F, 10.0F, 10.0F, 90.0F, 90.0F, 90.0F});
  for (const auto &pos : positions) {
    cell.addAtom("Si", pos);
  }
  return cell;
}

TEST(ClosedLoopTests, HybridRmcMlipLowersPotentialEnergy) {
  const HarmonicWellModel model({5.0F, 5.0F, 5.0F});
  const Cell initial = makeSimpleCell({{2.0F, 5.0F, 5.0F}, {8.0F, 5.0F, 5.0F}});

  RMCConfig cfg;
  cfg.pdf_config.r_max = 4.0;
  cfg.pdf_config.r_bin_width = 0.2;
  cfg.pad_config.angle_bin_width = 10.0;
  cfg.mlip_model = &model;
  cfg.mlip_temperature_k = 300.0;
  cfg.mlip_eval_stride = 1U;
  cfg.initial_step_size = 0.4;

  RMCWeights weights;
  weights.pdf_weight = 0.0;
  weights.pad_weight = 0.0;
  weights.cn_weight = 0.0;
  weights.mlip_weight = 1.0;

  auto replica_res = RMCReplica::create(initial, cfg, 0.0, 42U);
  ASSERT_TRUE(replica_res.has_value()) << replica_res.error().message;
  const double initial_e = replica_res.value()->mlipEnergyEv();
  replica_res.value()->runSteps(150U, weights);
  EXPECT_LT(replica_res.value()->mlipEnergyEv(), initial_e);
}

TEST(ClosedLoopTests, ActiveLearningUncertaintyAndFpsExportDecks) {
  Trajectory traj;
  traj.addFrame(makeSimpleCell({{5.0F, 5.0F, 5.0F}, {6.5F, 5.0F, 5.0F}}));
  traj.addFrame(makeSimpleCell({{5.0F, 5.0F, 5.0F}, {8.5F, 5.0F, 5.0F}})); // highest variance
  traj.addFrame(makeSimpleCell({{5.0F, 5.0F, 5.0F}, {6.6F, 5.0F, 5.0F}}));
  traj.addFrame(makeSimpleCell({{5.0F, 5.0F, 5.0F}, {7.5F, 5.0F, 5.0F}}));

  const HarmonicWellModel model({5.0F, 5.0F, 5.0F});
  ActiveLearningOptions unc_opts;
  unc_opts.strategy = SelectionStrategy::CommitteeUncertainty;
  unc_opts.num_select = 2U;
  const auto unc_res = ActiveLearningSelector::select(traj, &model, unc_opts);
  ASSERT_TRUE(unc_res.has_value()) << unc_res.error();
  ASSERT_EQ(unc_res.value().selected.size(), 2U);
  EXPECT_EQ(unc_res.value().selected[0].frame_index, 1U);

  ActiveLearningOptions fps_opts;
  fps_opts.strategy = SelectionStrategy::StructuralDiversityFPS;
  fps_opts.num_select = 2U;
  fps_opts.deck_code = ActiveLearningDeckCode::VASP;
  const auto fps_res = ActiveLearningSelector::select(traj, nullptr, fps_opts);
  ASSERT_TRUE(fps_res.has_value()) << fps_res.error();
  ASSERT_EQ(fps_res.value().selected.size(), 2U);

  const auto tmp_dir = std::filesystem::temp_directory_path() / "corr_v60_al_test_decks";
  std::filesystem::remove_all(tmp_dir);
  const auto exported =
      ActiveLearningSelector::exportDecks(traj, fps_res.value().selected, tmp_dir, fps_opts);
  ASSERT_TRUE(exported.has_value()) << exported.error();
  EXPECT_EQ(exported.value().size(), 2U);
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / exported.value()[0] / "POSCAR"));
  EXPECT_TRUE(std::filesystem::exists(tmp_dir / exported.value()[0] / "INCAR"));
  std::filesystem::remove_all(tmp_dir);
}

void writeSyntheticOszicarSweep(const std::filesystem::path &sweep_dir) {
  std::filesystem::remove_all(sweep_dir);
  const std::vector<std::pair<std::string, double>> synth = {
      {"encut_300", -10.0500},
      {"encut_400", -10.0050},
      {"encut_500", -10.0004},
      {"encut_600", -10.0000},
  };
  for (const auto &[sub, energy] : synth) {
    std::filesystem::create_directories(sweep_dir / sub);
    std::ofstream osz(sweep_dir / sub / "OSZICAR");
    osz << "   1 F= " << energy << " E0= " << energy << "  d E =" << energy << "\n";
  }
}

TEST(ClosedLoopTests, ConvergenceSweepGenerateAndAnalyze) {
  const Cell cell = makeSimpleCell({{0.0F, 0.0F, 0.0F}, {2.5F, 2.5F, 2.5F}});
  ConvergenceSweepSpec spec;
  spec.code = ConvergenceCode::VASP;
  spec.kind = ConvergenceSweepKind::CutoffEnergy;
  spec.values = {300.0, 400.0, 500.0, 600.0};

  const auto deck = ConvergenceWorkflow::generateSweep(cell, spec);
  ASSERT_TRUE(deck.has_value()) << deck.error();
  EXPECT_TRUE(deck.value().files.contains("encut_300/INCAR"));
  EXPECT_TRUE(deck.value().files.contains("encut_600/POSCAR"));

  const auto sweep_dir = std::filesystem::temp_directory_path() / "corr_v60_conv_test";
  writeSyntheticOszicarSweep(sweep_dir);

  const auto analysis =
      ConvergenceWorkflow::analyzeDirectory(sweep_dir, ConvergenceSweepKind::CutoffEnergy, 1.0);
  ASSERT_TRUE(analysis.has_value()) << analysis.error();
  ASSERT_EQ(analysis.value().points.size(), 4U);
  ASSERT_TRUE(analysis.value().converged_value.has_value());
  EXPECT_NEAR(analysis.value().converged_value.value(), 500.0, 1e-6);
  std::filesystem::remove_all(sweep_dir);
}

TEST(ClosedLoopTests, HpcBatcherGeneratesSlurmAndPbsScripts) {
  HpcJobSpec slurm_spec;
  slurm_spec.scheduler = HpcScheduler::Slurm;
  slurm_spec.use_job_array = true;
  const auto slurm_script =
      HpcJobBatcher::generateScript({"encut_300", "encut_400", "encut_500"}, slurm_spec);
  ASSERT_TRUE(slurm_script.has_value()) << slurm_script.error();
  EXPECT_NE(slurm_script.value().find("#SBATCH --array=0-2"), std::string::npos);

  HpcJobSpec pbs_spec;
  pbs_spec.scheduler = HpcScheduler::PBS;
  pbs_spec.use_job_array = true;
  const auto pbs_script = HpcJobBatcher::generateScript({"encut_300", "encut_400"}, pbs_spec);
  ASSERT_TRUE(pbs_script.has_value()) << pbs_script.error();
  EXPECT_NE(pbs_script.value().find("#PBS -J 0-1"), std::string::npos);
}

TEST(ClosedLoopTests, ConvexHullBinaryAndTernaryStability) {
  // Binary Li-Si: E(Li)=-1.0, E(Si)=-5.0 -> ref at LiSi is -3.0 eV/at.
  const std::vector<PhaseEntry> binary = {
      {.name = "Li", .composition = {{"Li", 1.0}}, .total_energy_ev = -1.0},
      {.name = "Si", .composition = {{"Si", 1.0}}, .total_energy_ev = -5.0},
      {.name = "LiSi",
       .composition = {{"Li", 1.0}, {"Si", 1.0}},
       .total_energy_ev = -6.8}, // dHf=-0.4
      {.name = "LiSi_meta",
       .composition = {{"Li", 1.0}, {"Si", 1.0}},
       .total_energy_ev = -6.5}, // dHf=-0.25
      {.name = "Li3Si",
       .composition = {{"Li", 3.0}, {"Si", 1.0}},
       .total_energy_ev = -8.4}, // e/at=-2.1, ref=-2.0 -> dHf=-0.1, hull=-0.2
  };
  const auto bin_res = ConvexHullAnalyzer::analyze(binary);
  ASSERT_TRUE(bin_res.has_value()) << bin_res.error();
  EXPECT_TRUE(bin_res.value().entries[0].is_stable);
  EXPECT_TRUE(bin_res.value().entries[1].is_stable);
  EXPECT_TRUE(bin_res.value().entries[2].is_stable);
  EXPECT_NEAR(bin_res.value().entries[2].formation_energy_ev_per_atom, -0.4, 1e-9);
  EXPECT_FALSE(bin_res.value().entries[3].is_stable);
  EXPECT_NEAR(bin_res.value().entries[3].energy_above_hull_ev_per_atom, 0.15, 1e-9);
  EXPECT_FALSE(bin_res.value().entries[4].is_stable);
  EXPECT_NEAR(bin_res.value().entries[4].energy_above_hull_ev_per_atom, 0.10, 1e-9);
  EXPECT_NEAR(bin_res.value().entries[4].decomposition.at("Li"), 0.5, 1e-6);
  EXPECT_NEAR(bin_res.value().entries[4].decomposition.at("LiSi"), 0.5, 1e-6);

  // Ternary A-B-C: A, B, C at 0 eV/at; stable ABC at -0.6 eV/at; unstable A2B2C2 at -0.3 eV/at.
  const std::vector<PhaseEntry> ternary = {
      {.name = "A", .composition = {{"A", 1.0}}, .total_energy_ev = 0.0},
      {.name = "B", .composition = {{"B", 1.0}}, .total_energy_ev = 0.0},
      {.name = "C", .composition = {{"C", 1.0}}, .total_energy_ev = 0.0},
      {.name = "ABC", .composition = {{"A", 1.0}, {"B", 1.0}, {"C", 1.0}}, .total_energy_ev = -1.8},
      {.name = "ABC_high",
       .composition = {{"A", 1.0}, {"B", 1.0}, {"C", 1.0}},
       .total_energy_ev = -0.9},
  };
  const auto tern_res = ConvexHullAnalyzer::analyze(ternary);
  ASSERT_TRUE(tern_res.has_value()) << tern_res.error();
  EXPECT_TRUE(tern_res.value().entries[3].is_stable);
  EXPECT_FALSE(tern_res.value().entries[4].is_stable);
  EXPECT_NEAR(tern_res.value().entries[4].energy_above_hull_ev_per_atom, 0.3, 1e-9);
}

} // namespace
