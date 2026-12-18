/**
 * @file EliashbergCalculatorTests.cpp
 * @brief Unit tests and physical sum-rule verification for EliashbergCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/ml/EliashbergCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "mlip/MLIPInterface.hpp"
#include "mlip/OrbV3GNNModel.hpp"

#include <array>
#include <atomic>
#include <cmath>
#include <filesystem>
#include <gtest/gtest.h>
#include <numbers>
#include <vector>

using correlation::real_t;
using correlation::analysis::CouplingEstimationMode;
using correlation::analysis::Histogram;

namespace correlation::calculators {

namespace {

constexpr double K_TWO_PI = 6.283185307179586;

class PositionDependentMockMLIP final : public correlation::mlip::MLIPInterface {
public:
  explicit PositionDependentMockMLIP(real_t slope = static_cast<real_t>(0.5)) : slope_(slope) {}

  [[nodiscard]] std::string getModelName() const override { return "PositionDependentMockMLIP"; }

  [[nodiscard]] correlation::mlip::MLIPOutput
  evaluate(const correlation::core::Cell &cell) const override {
    correlation::mlip::MLIPOutput out;
    const size_t n_atoms = cell.atoms().size();
    constexpr size_t K_BINS = 41;
    out.ldos_bins = K_BINS;
    out.ldos_e_min = static_cast<real_t>(-10.0);
    out.ldos_e_max = static_cast<real_t>(10.0);
    out.ldos.resize(n_atoms * K_BINS, static_cast<real_t>(0.0));

    for (size_t i = 0; i < n_atoms; ++i) {
      const auto pos_x = static_cast<double>(cell.atoms()[i].position().x());
      const double center = -5.0 + static_cast<double>(slope_) * pos_x;
      for (size_t bin_idx = 0; bin_idx < K_BINS; ++bin_idx) {
        const double energy = -10.0 + (static_cast<double>(bin_idx) + 0.5) * (20.0 / 41.0);
        const double diff = energy - center;
        const double peak = 5.0 * std::exp(-0.5 * diff * diff);
        const double fermi_bg = (std::abs(energy) < 1.5) ? 0.5 : 0.0;
        out.ldos[i * K_BINS + bin_idx] = static_cast<real_t>(peak + fermi_bg);
      }
    }
    return out;
  }

private:
  real_t slope_{static_cast<real_t>(0.5)};
};

[[nodiscard]] Histogram makeSyntheticVdos(const std::string &species, real_t peak_thz) {
  Histogram hist;
  constexpr size_t K_PTS = 201;
  const double max_thz = std::max(20.0, static_cast<double>(peak_thz) + 5.0);
  const double d_freq = max_thz / static_cast<double>(K_PTS - 1);
  hist.bins.resize(K_PTS);
  std::vector<real_t> total(K_PTS, static_cast<real_t>(0.0));
  for (size_t i = 0; i < K_PTS; ++i) {
    const double freq_nu = static_cast<double>(i) * d_freq;
    hist.bins[i] = static_cast<real_t>(freq_nu);
    if (i > 0) {
      const double diff = freq_nu - static_cast<double>(peak_thz);
      total[i] = static_cast<real_t>(std::exp(-0.5 * diff * diff) / std::sqrt(K_TWO_PI));
    }
  }
  hist.partials["Total"] = total;
  hist.partials[species] = total;
  return hist;
}

} // namespace

TEST(EliashbergCalculatorTests, DiscoveryInCalculatorFactory) {
  const auto &factory = CalculatorFactory::instance();
  const auto *calc = factory.getCalculator("Eliashberg Spectral Function");
  ASSERT_NE(calc, nullptr);
  EXPECT_EQ(calc->getShortName(), "a2F");
  EXPECT_EQ(calc->getGroup(), "Electronic & ML");
  EXPECT_TRUE(calc->isFrameCalculator());
  EXPECT_FALSE(calc->isTrajectoryCalculator());
}

TEST(EliashbergCalculatorTests, AnalyticalEinsteinModeSumRules) {
  constexpr double K_OMEGA0 = 15.0;
  constexpr double K_AREA = 7.5;
  constexpr double K_SIGMA = 0.25;
  constexpr size_t K_PTS = 2001;

  std::vector<real_t> omega(K_PTS);
  std::vector<real_t> a2f(K_PTS);
  const double norm = K_AREA / (K_SIGMA * std::sqrt(K_TWO_PI));
  for (size_t i = 0; i < K_PTS; ++i) {
    const double freq_w = static_cast<double>(i) * 0.02;
    omega[i] = static_cast<real_t>(freq_w);
    const double z_score = (freq_w - K_OMEGA0) / K_SIGMA;
    a2f[i] = static_cast<real_t>(norm * std::exp(-0.5 * z_score * z_score));
  }

  const auto diag = EliashbergCalculator::computeFromSpectrum(omega, a2f, static_cast<real_t>(0.10),
                                                              static_cast<real_t>(0.5));

  EXPECT_TRUE(diag.has_eliashberg);
  EXPECT_NEAR(diag.lambda, static_cast<real_t>(1.0), static_cast<real_t>(0.01));
  EXPECT_NEAR(diag.omega_log_mev, static_cast<real_t>(K_OMEGA0), static_cast<real_t>(0.15));
  EXPECT_NEAR(diag.omega_2_mev, static_cast<real_t>(K_OMEGA0), static_cast<real_t>(0.15));
  EXPECT_GT(diag.tc_allen_dynes_k, diag.tc_mcmillan_k);
}

TEST(EliashbergCalculatorTests, AllenDynesLiteratureCalibration) {
  constexpr double K_OMEGA0 = 4.826;
  constexpr double K_LAMBDA_TARGET = 1.55;
  constexpr double K_AREA = 0.5 * K_LAMBDA_TARGET * K_OMEGA0;
  constexpr double K_SIGMA = 0.15;
  constexpr size_t K_PTS = 1501;

  std::vector<real_t> omega(K_PTS);
  std::vector<real_t> a2f(K_PTS);
  const double norm = K_AREA / (K_SIGMA * std::sqrt(K_TWO_PI));
  for (size_t i = 0; i < K_PTS; ++i) {
    const double freq_w = static_cast<double>(i) * 0.01;
    omega[i] = static_cast<real_t>(freq_w);
    const double z_score = (freq_w - K_OMEGA0) / K_SIGMA;
    a2f[i] = static_cast<real_t>(norm * std::exp(-0.5 * z_score * z_score));
  }

  const auto diag = EliashbergCalculator::computeFromSpectrum(
      omega, a2f, static_cast<real_t>(0.105), static_cast<real_t>(0.5));
  EXPECT_NEAR(diag.lambda, static_cast<real_t>(1.55), static_cast<real_t>(0.02));
  EXPECT_NEAR(diag.tc_allen_dynes_k, static_cast<real_t>(7.2), static_cast<real_t>(0.8));

  const std::vector<real_t> weak_a2f(K_PTS, static_cast<real_t>(1e-4));
  const auto weak_diag = EliashbergCalculator::computeFromSpectrum(
      omega, weak_a2f, static_cast<real_t>(0.15), static_cast<real_t>(0.5));
  EXPECT_EQ(weak_diag.tc_mcmillan_k, static_cast<real_t>(0.0));
  EXPECT_EQ(weak_diag.tc_allen_dynes_k, static_cast<real_t>(0.0));
}

namespace {

correlation::core::Trajectory makeNbDimerTrajectory() {
  correlation::core::Trajectory traj;
  for (int frame_idx = 0; frame_idx < 6; ++frame_idx) {
    correlation::core::Cell cell({10.0, 10.0, 10.0, 90.0, 90.0, 90.0});
    const auto delta_x = static_cast<real_t>(frame_idx) * static_cast<real_t>(0.05);
    cell.addAtom("Nb", {delta_x, static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
    cell.addAtom("Nb", {static_cast<real_t>(5.0) - delta_x, static_cast<real_t>(5.0),
                        static_cast<real_t>(5.0)});
    traj.addFrame(cell);
  }
  return traj;
}

void verifyPositiveEliashbergResult(const EliashbergResult &res) {
  ASSERT_TRUE(res.diagnostics.has_eliashberg);
  EXPECT_GT(res.diagnostics.lambda, static_cast<real_t>(0.0));
  EXPECT_GT(res.coupling_weights.eta_by_species.at("Nb"), static_cast<real_t>(0.0));
}

void verifyEliashbergModesMatch(const EliashbergResult &res_traj, const EliashbergResult &res_fd) {
  verifyPositiveEliashbergResult(res_traj);
  ASSERT_FALSE(res_traj.spectral_function.bins.empty());
  verifyPositiveEliashbergResult(res_fd);
  EXPECT_NEAR(res_traj.coupling_weights.eta_by_species.at("Nb"),
              res_fd.coupling_weights.eta_by_species.at("Nb"), static_cast<real_t>(0.2));
}

} // namespace

TEST(EliashbergCalculatorTests, TrajectoryAndFiniteDisplacementCouplingModes) {
  const auto traj = makeNbDimerTrajectory();
  const PositionDependentMockMLIP model(static_cast<real_t>(2.0));
  const auto vdos = makeSyntheticVdos("Nb", static_cast<real_t>(5.0));

  EliashbergParams traj_params;
  traj_params.model = &model;
  traj_params.coupling_mode = CouplingEstimationMode::TrajectoryFluctuation;
  const auto res_traj = EliashbergCalculator::calculate(traj, vdos, traj_params);

  EliashbergParams fd_params;
  fd_params.model = &model;
  fd_params.coupling_mode = CouplingEstimationMode::FiniteDisplacement;
  fd_params.displacement_step = static_cast<real_t>(0.02);
  const auto res_fd = EliashbergCalculator::calculate(traj, vdos, fd_params);
  verifyEliashbergModesMatch(res_traj, res_fd);

  const std::atomic<bool> cancel{true};
  const auto res_cancel =
      EliashbergCalculator::calculate(traj, vdos, traj_params, nullptr, &cancel);
  EXPECT_TRUE(res_cancel.spectral_function.bins.empty());
}

TEST(EliashbergCalculatorTests, DimensionlessMcMillanHopfieldScaling) {
  const auto traj = makeNbDimerTrajectory();
  const PositionDependentMockMLIP model(static_cast<real_t>(0.5));
  const auto vdos = makeSyntheticVdos("Nb", static_cast<real_t>(5.0));

  EliashbergParams fd_params;
  fd_params.model = &model;
  fd_params.coupling_mode = CouplingEstimationMode::FiniteDisplacement;
  fd_params.displacement_step = static_cast<real_t>(0.02);
  const auto res = EliashbergCalculator::calculate(traj, vdos, fd_params);

  // Exact McMillan-Hopfield: lambda = 2 * (hbar^2 / 2m_u) * eta / (M * (hbar*<w>)^2).
  const double expected_eta = static_cast<double>(res.coupling_weights.eta_by_species.at("Nb"));
  const double mean_w_ev = 5.0 * 4.135667696e-3;
  const double expected_lambda =
      (2.0 * 2.09008e-3 * expected_eta) / (92.90637 * mean_w_ev * mean_w_ev);
  EXPECT_GT(res.diagnostics.lambda, static_cast<real_t>(1e-4));
  EXPECT_NEAR(static_cast<double>(res.diagnostics.lambda), expected_lambda,
              0.15 * expected_lambda);
}

namespace {

struct GaussianA2FSpec {
  double omega0_mev{10.0};
  double lambda_target{1.0};
  double sigma_mev{1.0};
  double mu_star{0.10};
};

[[nodiscard]] correlation::analysis::SuperconductingDiagnostics
evaluateGaussianA2F(const GaussianA2FSpec &spec) {
  constexpr size_t K_PTS = 2001;
  const double omega_max = std::max(30.0, spec.omega0_mev + 6.0 * spec.sigma_mev);
  const double d_omega = omega_max / static_cast<double>(K_PTS - 1);
  const double area = 0.5 * spec.lambda_target * spec.omega0_mev;
  const double norm = area / (spec.sigma_mev * std::sqrt(K_TWO_PI));

  std::vector<real_t> omega(K_PTS);
  std::vector<real_t> a2f(K_PTS);
  for (size_t i = 0; i < K_PTS; ++i) {
    const double freq_w = static_cast<double>(i) * d_omega;
    omega[i] = static_cast<real_t>(freq_w);
    const double z_score = (freq_w - spec.omega0_mev) / spec.sigma_mev;
    a2f[i] = static_cast<real_t>(norm * std::exp(-0.5 * z_score * z_score));
  }
  return EliashbergCalculator::computeFromSpectrum(omega, a2f, static_cast<real_t>(spec.mu_star),
                                                   static_cast<real_t>(0.5));
}

[[nodiscard]] std::string findJointModelPath() {
  const std::array<std::filesystem::path, 3> candidates = {
      std::filesystem::path("models/joint_ldos.bin"),
      std::filesystem::path("../models/joint_ldos.bin"),
      std::filesystem::path("../../models/joint_ldos.bin"),
  };
  for (const auto &cand : candidates) {
    if (std::filesystem::is_regular_file(cand)) {
      return std::filesystem::canonical(cand).string();
    }
  }
  return "";
}

[[nodiscard]] correlation::core::Cell buildBernalGraphiteCell() {
  constexpr double K_A = 2.46;
  constexpr double K_C = 6.71;
  correlation::core::Cell cell(
      {static_cast<real_t>(2.0 * K_A), static_cast<real_t>(2.0 * K_A), static_cast<real_t>(K_C),
       static_cast<real_t>(90.0), static_cast<real_t>(90.0), static_cast<real_t>(120.0)});
  constexpr std::array<std::array<double, 3>, 4> K_BASIS = {{
      {0.0, 0.0, 0.0},
      {1.0 / 3.0, 2.0 / 3.0, 0.0},
      {0.0, 0.0, 0.5},
      {2.0 / 3.0, 1.0 / 3.0, 0.5},
  }};
  for (int ix = 0; ix < 2; ++ix) {
    for (int iy = 0; iy < 2; ++iy) {
      for (const auto &frac : K_BASIS) {
        const double frac_x = (static_cast<double>(ix) + frac[0]) * 0.5;
        const double frac_y = (static_cast<double>(iy) + frac[1]) * 0.5;
        const double pos_x = frac_x * (2.0 * K_A) + frac_y * (-K_A);
        const double pos_y = frac_y * (K_A * std::numbers::sqrt3);
        const double pos_z = frac[2] * K_C;
        cell.addAtom("C", {static_cast<real_t>(pos_x), static_cast<real_t>(pos_y),
                           static_cast<real_t>(pos_z)});
      }
    }
  }
  return cell;
}

[[nodiscard]] correlation::core::Cell buildBismuthClusterCell() {
  correlation::core::Cell cell({static_cast<real_t>(9.0), static_cast<real_t>(9.0),
                                static_cast<real_t>(9.0), static_cast<real_t>(90.0),
                                static_cast<real_t>(90.0), static_cast<real_t>(90.0)});
  cell.addAtom("Bi", {static_cast<real_t>(1.5), static_cast<real_t>(1.5), static_cast<real_t>(1.5)});
  cell.addAtom("Bi", {static_cast<real_t>(4.6), static_cast<real_t>(1.5), static_cast<real_t>(1.5)});
  cell.addAtom("Bi", {static_cast<real_t>(3.0), static_cast<real_t>(4.2), static_cast<real_t>(1.5)});
  cell.addAtom("Bi", {static_cast<real_t>(3.0), static_cast<real_t>(2.5), static_cast<real_t>(4.3)});
  return cell;
}

} // namespace

TEST(EliashbergCalculatorTests, GraphiteAndAmorphousBismuthLiteratureBenchmarks) {
  // Pristine Bernal Graphite (Calandra & Mauri 2005; Park et al. 2008):
  // Weak coupling lambda ~ 0.15, high omega_log ~ 110 meV, mu* = 0.12 -> non-superconducting.
  const auto graphite = evaluateGaussianA2F(
      {.omega0_mev = 110.0, .lambda_target = 0.15, .sigma_mev = 10.0, .mu_star = 0.12});
  EXPECT_TRUE(graphite.has_eliashberg);
  EXPECT_NEAR(graphite.lambda, static_cast<real_t>(0.15), static_cast<real_t>(0.01));
  EXPECT_NEAR(graphite.omega_log_mev, static_cast<real_t>(110.0), static_cast<real_t>(2.0));
  EXPECT_LT(graphite.tc_allen_dynes_k, static_cast<real_t>(0.05));

  // Amorphous Bismuth (Dynes 1972; Allen & Dynes 1975):
  // Strong coupling lambda ~ 2.46, soft omega_log ~ 2.9 meV, mu* = 0.105 -> T_c ~ 6.1 K.
  const auto a_bi = evaluateGaussianA2F(
      {.omega0_mev = 2.9, .lambda_target = 2.46, .sigma_mev = 0.25, .mu_star = 0.105});
  EXPECT_TRUE(a_bi.has_eliashberg);
  EXPECT_NEAR(a_bi.lambda, static_cast<real_t>(2.46), static_cast<real_t>(0.05));
  EXPECT_NEAR(a_bi.tc_allen_dynes_k, static_cast<real_t>(6.1), static_cast<real_t>(0.8));
}

TEST(EliashbergCalculatorTests, JointModelGraphiteSemimetalVsBismuthMetal) {
  const std::string model_path = findJointModelPath();
  if (model_path.empty()) {
    GTEST_SKIP() << "models/joint_ldos.bin not present; skipping end-to-end Graphite vs Bi test.";
  }

  correlation::mlip::OrbV3GNNModel const model(model_path);
  ASSERT_TRUE(model.isLoaded());

  correlation::core::Trajectory gr_traj;
  gr_traj.addFrame(buildBernalGraphiteCell());
  EliashbergParams gr_params;
  gr_params.model = &model;
  gr_params.coupling_mode = CouplingEstimationMode::FiniteDisplacement;
  gr_params.samples_per_species = 1;
  const auto gr_res = EliashbergCalculator::calculate(
      gr_traj, makeSyntheticVdos("C", static_cast<real_t>(26.6)), gr_params);

  correlation::core::Trajectory bi_traj;
  bi_traj.addFrame(buildBismuthClusterCell());
  const EliashbergParams bi_params = gr_params;
  const auto bi_res = EliashbergCalculator::calculate(
      bi_traj, makeSyntheticVdos("Bi", static_cast<real_t>(1.5)), bi_params);

  // Graphite is semimetallic (tiny N(E_F), weak coupling, Tc = 0 K); Bi is metallic with higher λ.
  EXPECT_LT(gr_res.coupling_weights.total_fermi_dos, static_cast<real_t>(0.05));
  EXPECT_LT(gr_res.diagnostics.lambda, static_cast<real_t>(0.15));
  EXPECT_EQ(gr_res.diagnostics.tc_allen_dynes_k, static_cast<real_t>(0.0));
  EXPECT_GT(bi_res.coupling_weights.total_fermi_dos, static_cast<real_t>(0.05));
  EXPECT_GT(bi_res.diagnostics.lambda, gr_res.diagnostics.lambda);
}

} // namespace correlation::calculators
