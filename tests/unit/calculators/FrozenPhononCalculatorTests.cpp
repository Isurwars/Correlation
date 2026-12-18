/**
 * @file FrozenPhononCalculatorTests.cpp
 * @brief Scientific validation and unit tests for FrozenPhononCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/ml/FrozenPhononCalculator.hpp"
#include "mlip/MLIPModelFactory.hpp"
#include "mlip/TorchGNNModel.hpp"
#include "physics/PhysicalData.hpp"

#include <array>
#include <cmath>
#include <filesystem>
#include <gtest/gtest.h>
#include <numbers>
#include <string>
#include <vector>

namespace {

using correlation::real_t;
using correlation::calculators::FiniteDifferenceScheme;
using correlation::calculators::FrozenPhononCalculator;
using correlation::calculators::FrozenPhononParams;
using correlation::calculators::QPointPathSegment;
using correlation::core::Cell;
using correlation::math::Vector3;
using correlation::mlip::MLIPInterface;
using correlation::mlip::MLIPOutput;

constexpr double K_TO_THZ = 15.633302300230191;
constexpr double K_KB_EV_PER_K = 8.617333262e-5;

/**
 * @brief Exact 1D periodic harmonic chain MLIP along x (with optional transverse springs).
 */
class HarmonicChainMockMLIP final : public MLIPInterface {
public:
  HarmonicChainMockMLIP(double k_x, double k_y, double k_z, double eq_spacing)
      : kx_(k_x), ky_(k_y), kz_(k_z), eq_spacing_(eq_spacing) {}

  [[nodiscard]] std::string getModelName() const override { return "HarmonicChainMock"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    const auto &atoms = cell.atoms();
    const size_t num_atoms = atoms.size();
    out.forces.assign(num_atoms, Vector3<real_t>{0.0, 0.0, 0.0});
    if (num_atoms < 2) {
      return out;
    }

    const auto len_x = static_cast<double>(cell.latticeVectors()[0].x());
    for (size_t i = 0; i < num_atoms; ++i) {
      const size_t next = (i + 1) % num_atoms;
      double delta_x = static_cast<double>(atoms[next].position().x()) -
                       static_cast<double>(atoms[i].position().x());
      delta_x -= len_x * std::round(delta_x / len_x);
      const double stretch_x = delta_x - eq_spacing_;

      const double delta_y = static_cast<double>(atoms[next].position().y()) -
                             static_cast<double>(atoms[i].position().y());
      const double delta_z = static_cast<double>(atoms[next].position().z()) -
                             static_cast<double>(atoms[i].position().z());

      const double force_x = kx_ * stretch_x;
      const double force_y = ky_ * delta_y;
      const double force_z = kz_ * delta_z;

      out.forces[i][0] += static_cast<real_t>(force_x);
      out.forces[i][1] += static_cast<real_t>(force_y);
      out.forces[i][2] += static_cast<real_t>(force_z);
      out.forces[next][0] -= static_cast<real_t>(force_x);
      out.forces[next][1] -= static_cast<real_t>(force_y);
      out.forces[next][2] -= static_cast<real_t>(force_z);
    }
    return out;
  }

private:
  double kx_;
  double ky_;
  double kz_;
  double eq_spacing_;
};

/**
 * @brief Exact 3D simple-cubic nearest-neighbor harmonic spring MLIP (for Dulong-Petit tests).
 */
class SimpleCubicHarmonicMLIP final : public MLIPInterface {
public:
  SimpleCubicHarmonicMLIP(double k_spring, double lattice_a) : k_(k_spring), a_(lattice_a) {}

  [[nodiscard]] std::string getModelName() const override { return "SimpleCubicHarmonic"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    const auto &atoms = cell.atoms();
    const size_t num_atoms = atoms.size();
    out.forces.assign(num_atoms, Vector3<real_t>{0.0, 0.0, 0.0});

    const double r_cut = a_ * 1.15;
    for (size_t i = 0; i < num_atoms; ++i) {
      for (size_t j = i + 1; j < num_atoms; ++j) {
        const auto d_vec = cell.minimumImage(atoms[j].position() - atoms[i].position());
        const auto dist = static_cast<double>(correlation::math::norm(d_vec));
        if (dist > 1e-6 && dist < r_cut) {
          // Isotropic harmonic bond spring anchored to ideal neighbor vector
          const auto delta_x = static_cast<double>(d_vec.x());
          const auto delta_y = static_cast<double>(d_vec.y());
          const auto delta_z = static_cast<double>(d_vec.z());
          const double ideal_x = std::round(delta_x / a_) * a_;
          const double ideal_y = std::round(delta_y / a_) * a_;
          const double ideal_z = std::round(delta_z / a_) * a_;

          const Vector3<real_t> force{static_cast<real_t>(k_ * (delta_x - ideal_x)),
                                      static_cast<real_t>(k_ * (delta_y - ideal_y)),
                                      static_cast<real_t>(k_ * (delta_z - ideal_z))};
          out.forces[i] += force;
          out.forces[j] -= force;
        }
      }
    }
    return out;
  }

private:
  double k_;
  double a_;
};

TEST(FrozenPhononCalculatorTests, RegisteredInCalculatorFactory) {
  const auto *by_short =
      correlation::calculators::CalculatorFactory::instance().getCalculator("Phonon");
  const auto *by_name = correlation::calculators::CalculatorFactory::instance().getCalculator(
      "Frozen Phonon (Harmonic)");
  ASSERT_NE(by_short, nullptr);
  EXPECT_EQ(by_short, by_name);
  EXPECT_TRUE(by_short->isFrameCalculator());
  EXPECT_FALSE(by_short->isTrajectoryCalculator());
}

void verifyGammaFrequenciesZero(const std::vector<double> &frequencies_thz) {
  for (const double freq : frequencies_thz) {
    EXPECT_NEAR(freq, 0.0, 1e-3);
  }
}

void verifyMonatomicDispersion(const correlation::calculators::FrozenPhononResult &res,
                               double spring_x, double spring_y, double spring_z, double m_si) {
  verifyGammaFrequenciesZero(res.gamma_modes.frequencies_thz);
  for (size_t idx = 0; idx < res.dispersion.q_points.size(); ++idx) {
    const double q_x = res.dispersion.q_points[idx].x();
    const double sin_pi_q = std::abs(std::sin(std::numbers::pi * q_x));
    const double exp_z = 2.0 * std::sqrt(spring_z / m_si) * sin_pi_q * K_TO_THZ;
    const double exp_y = 2.0 * std::sqrt(spring_y / m_si) * sin_pi_q * K_TO_THZ;
    const double exp_x = 2.0 * std::sqrt(spring_x / m_si) * sin_pi_q * K_TO_THZ;
    EXPECT_NEAR(res.dispersion.bands_thz[idx][0], exp_z, 1e-2);
    EXPECT_NEAR(res.dispersion.bands_thz[idx][1], exp_y, 1e-2);
    EXPECT_NEAR(res.dispersion.bands_thz[idx][2], exp_x, 1e-2);
  }
}

void verifyDiatomicDosSumRule(const correlation::analysis::Histogram &phonon_dos) {
  ASSERT_TRUE(phonon_dos.partials.contains("Total"));
  ASSERT_TRUE(phonon_dos.partials.contains("Si"));
  ASSERT_TRUE(phonon_dos.partials.contains("O"));
  const auto &tot = phonon_dos.partials.at("Total");
  const auto &si_p = phonon_dos.partials.at("Si");
  const auto &o_p = phonon_dos.partials.at("O");
  double area = 0.0;
  const double delta_e =
      static_cast<double>(phonon_dos.bins[1]) - static_cast<double>(phonon_dos.bins[0]);
  for (size_t bin_idx = 0; bin_idx < tot.size(); ++bin_idx) {
    EXPECT_NEAR(static_cast<double>(si_p[bin_idx] + o_p[bin_idx]),
                static_cast<double>(tot[bin_idx]), 1e-4);
    area += static_cast<double>(tot[bin_idx]) * delta_e;
  }
  EXPECT_NEAR(area, 1.0, 1e-3);
}

void verifyMatrixSymmetry(const std::vector<double> &force_const, size_t dim) {
  for (size_t i = 0; i < dim; ++i) {
    for (size_t j = i + 1; j < dim; ++j) {
      EXPECT_NEAR(force_const[i * dim + j], force_const[j * dim + i], 1e-13);
    }
  }
}

void verifySymmetryAndRowSums(const std::vector<double> &force_const, size_t num_atoms,
                              size_t dim) {
  verifyMatrixSymmetry(force_const, dim);
  for (size_t i = 0; i < num_atoms; ++i) {
    for (size_t alpha = 0; alpha < 3; ++alpha) {
      for (size_t beta = 0; beta < 3; ++beta) {
        double sum = 0.0;
        for (size_t j = 0; j < num_atoms; ++j) {
          sum += force_const[(3 * i + alpha) * dim + (3 * j + beta)];
        }
        EXPECT_NEAR(sum, 0.0, 1e-12);
      }
    }
  }
}

TEST(FrozenPhononCalculatorTests, AnalyticMonatomicChainDispersionMatchesExactFormula) {
  // 1 Si atom in a = 3.0 A primitive cell, replicated 4x1x1
  Cell prim(Vector3<real_t>{3.0, 0.0, 0.0}, Vector3<real_t>{0.0, 12.0, 0.0},
            Vector3<real_t>{0.0, 0.0, 12.0});
  prim.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});

  constexpr double SPRING_X = 10.0;
  constexpr double SPRING_Y = 4.0;
  constexpr double SPRING_Z = 2.0;
  HarmonicChainMockMLIP model(SPRING_X, SPRING_Y, SPRING_Z, 3.0);

  FrozenPhononParams params;
  params.model = &model;
  params.displacement_step = static_cast<real_t>(0.02);
  params.supercell_dims = {4, 1, 1};
  params.q_mesh = {8, 1, 1};
  params.band_path = {
      QPointPathSegment{.start = {0.0, 0.0, 0.0},
                        .end = {0.5, 0.0, 0.0},
                        .start_label = "G",
                        .end_label = "X",
                        .num_points = 11},
  };

  const auto res = FrozenPhononCalculator::calculate(prim, params);
  ASSERT_EQ(res.gamma_modes.frequencies_thz.size(), 3U);
  EXPECT_EQ(res.imaginary_mode_count, 0U);

  const auto m_si = static_cast<double>(correlation::physics::getAtomicMass("Si"));
  ASSERT_EQ(res.dispersion.q_points.size(), 11U);
  verifyMonatomicDispersion(res, SPRING_X, SPRING_Y, SPRING_Z, m_si);

  // Forward difference matches central difference on purely harmonic potential
  params.diff_scheme = FiniteDifferenceScheme::Forward;
  const auto res_fwd = FrozenPhononCalculator::calculate(prim, params);
  EXPECT_NEAR(res_fwd.dispersion.bands_thz.back()[2], res.dispersion.bands_thz.back()[2], 2e-2);
}

TEST(FrozenPhononCalculatorTests, AnalyticDiatomicChainOpticalBranchAndPartialDosSumRule) {
  // 1D diatomic Si-O chain: a = 4.0 A, Si at x=0, O at x=2.0
  Cell prim(Vector3<real_t>{4.0, 0.0, 0.0}, Vector3<real_t>{0.0, 12.0, 0.0},
            Vector3<real_t>{0.0, 0.0, 12.0});
  prim.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});
  prim.addAtom("O", Vector3<real_t>{2.0, 0.0, 0.0});

  constexpr double SPRING_X = 12.0;
  HarmonicChainMockMLIP model(SPRING_X, 3.0, 3.0, 2.0);

  FrozenPhononParams params;
  params.model = &model;
  params.displacement_step = static_cast<real_t>(0.02);
  params.supercell_dims = {4, 1, 1};
  params.q_mesh = {12, 1, 1};
  params.band_path = {
      QPointPathSegment{.start = {0.0, 0.0, 0.0},
                        .end = {0.5, 0.0, 0.0},
                        .start_label = "G",
                        .end_label = "X",
                        .num_points = 5},
  };

  const auto res = FrozenPhononCalculator::calculate(prim, params);
  const auto m_si = static_cast<double>(correlation::physics::getAtomicMass("Si"));
  const auto m_o = static_cast<double>(correlation::physics::getAtomicMass("O"));

  // Highest Gamma optical mode = sqrt(2 * SPRING_X * (1/m_Si + 1/m_O)) * K_TO_THZ
  const double expected_opt_gamma = std::sqrt(2.0 * SPRING_X * (1.0 / m_si + 1.0 / m_o)) * K_TO_THZ;
  EXPECT_NEAR(res.gamma_modes.frequencies_thz[5], expected_opt_gamma, 2e-2);

  // Zone-boundary (q=0.5) longitudinal modes: sqrt(2*SPRING_X/m_Si) and sqrt(2*SPRING_X/m_O)
  const double expected_zb_ac = std::sqrt(2.0 * SPRING_X / m_si) * K_TO_THZ;
  const double expected_zb_opt = std::sqrt(2.0 * SPRING_X / m_o) * K_TO_THZ;
  const auto &zone_bound = res.dispersion.bands_thz.back();
  EXPECT_NEAR(zone_bound[4], expected_zb_ac, 2e-2);
  EXPECT_NEAR(zone_bound[5], expected_zb_opt, 2e-2);

  verifyDiatomicDosSumRule(res.phonon_dos);
}

TEST(FrozenPhononCalculatorTests, EnforceSymmetryAndASRRestoresZeroAcousticModes) {
  constexpr size_t NUM_ATOMS = 4;
  constexpr size_t DIM = 3 * NUM_ATOMS;
  std::vector<double> force_const(DIM * DIM, 0.0);
  // Construct noisy, asymmetric matrix with non-zero row sums
  for (size_t i = 0; i < DIM; ++i) {
    force_const[i * DIM + i] = 10.0;
    for (size_t j = 0; j < DIM; ++j) {
      if (i != j) {
        force_const[i * DIM + j] = -0.3 + 0.05 * static_cast<double>((i * 7 + j * 3) % 5);
      }
    }
  }

  FrozenPhononCalculator::enforceSymmetryAndASR(force_const, NUM_ATOMS, NUM_ATOMS, true, true);
  verifySymmetryAndRowSums(force_const, NUM_ATOMS, DIM);
}

TEST(FrozenPhononCalculatorTests, ImaginaryModesAndDulongPetitThermodynamics) {
  // 3D simple cubic Si crystal -> verify Dulong-Petit C_v -> 3 k_B/atom at high T
  Cell prim(Vector3<real_t>{3.0, 0.0, 0.0}, Vector3<real_t>{0.0, 3.0, 0.0},
            Vector3<real_t>{0.0, 0.0, 3.0});
  prim.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});

  SimpleCubicHarmonicMLIP model(8.0, 3.0);
  FrozenPhononParams params;
  params.model = &model;
  params.displacement_step = static_cast<real_t>(0.02);
  params.supercell_dims = {3, 3, 3};
  params.q_mesh = {6, 6, 6};
  params.temperatures_k = {static_cast<real_t>(0.0), static_cast<real_t>(300.0),
                           static_cast<real_t>(10000.0)};

  const auto res = FrozenPhononCalculator::calculate(prim, params);
  ASSERT_EQ(res.thermodynamics.size(), 3U);

  // T = 0 K: F = U = ZPE > 0, S = 0, C_v = 0
  const auto &temp_0 = res.thermodynamics[0];
  EXPECT_GT(temp_0.zpe_ev_per_atom, 0.0);
  EXPECT_NEAR(temp_0.free_energy_ev_per_atom, temp_0.zpe_ev_per_atom, 1e-12);
  EXPECT_NEAR(temp_0.internal_energy_ev_per_atom, temp_0.zpe_ev_per_atom, 1e-12);
  EXPECT_DOUBLE_EQ(temp_0.entropy_kb_per_atom, 0.0);
  EXPECT_DOUBLE_EQ(temp_0.heat_capacity_kb_per_atom, 0.0);

  // T = 300 K: F = U - T * k_B * S
  const auto &t300 = res.thermodynamics[1];
  EXPECT_NEAR(t300.free_energy_ev_per_atom,
              t300.internal_energy_ev_per_atom - 300.0 * K_KB_EV_PER_K * t300.entropy_kb_per_atom,
              1e-10);
  EXPECT_GT(t300.heat_capacity_kb_per_atom, 0.0);
  EXPECT_LT(t300.heat_capacity_kb_per_atom, 3.0);

  // T = 10000 K: Dulong-Petit limit C_v -> 3.0 k_B/atom (on 6x6x6 mesh, 3/648 modes are Gamma zero)
  const auto &thigh = res.thermodynamics[2];
  EXPECT_NEAR(thigh.heat_capacity_kb_per_atom, 3.0 * (215.0 / 216.0), 0.03);

  // Pre-computed force-constant matrix with negative curvature -> imaginary mode count
  const auto mapping = FrozenPhononCalculator::buildSupercell(prim, {1, 1, 1});
  std::vector<double> saddle_fc = {
      -5.0, 0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 0.0, 4.0,
  };
  FrozenPhononParams saddle_params;
  saddle_params.temperatures_k = {static_cast<real_t>(300.0)};
  const auto saddle_res =
      FrozenPhononCalculator::calculateFromForceConstants(prim, mapping, saddle_fc, saddle_params);
  EXPECT_EQ(saddle_res.imaginary_mode_count, 1U);
  EXPECT_LT(saddle_res.gamma_modes.frequencies_thz[0], -1.0);
  EXPECT_TRUE(std::isfinite(saddle_res.thermodynamics[0].free_energy_ev_per_atom));
}

/**
 * @brief Harmonic chain MLIP that also returns position-dependent per-atom LDOS in the same pass.
 */
class HarmonicLdosMockMLIP final : public MLIPInterface {
public:
  HarmonicLdosMockMLIP(double k_x, double eq_spacing, double ldos_slope_x)
      : force_model_(k_x, 4.0, 2.0, eq_spacing), ldos_slope_x_(ldos_slope_x) {}

  [[nodiscard]] std::string getModelName() const override { return "HarmonicLdosMock"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    eval_count_.fetch_add(1, std::memory_order_relaxed);
    MLIPOutput out = force_model_.evaluate(cell);
    constexpr size_t BINS = 16;
    const size_t num_atoms = cell.atomCount();
    out.ldos_bins = BINS;
    out.ldos_e_min = static_cast<real_t>(-10.0);
    out.ldos_e_max = static_cast<real_t>(10.0);
    out.ldos.resize(num_atoms * BINS, static_cast<real_t>(0.0));
    for (size_t i = 0; i < num_atoms; ++i) {
      const auto pos_x = static_cast<double>(cell.atoms()[i].position().x());
      const double center = -5.0 + ldos_slope_x_ * pos_x;
      for (size_t bin_idx = 0; bin_idx < BINS; ++bin_idx) {
        const double energy =
            -10.0 + (static_cast<double>(bin_idx) + 0.5) * (20.0 / static_cast<double>(BINS));
        const double diff = energy - center;
        const double peak = 5.0 * std::exp(-0.5 * diff * diff);
        const double fermi_bg = (std::abs(energy) < 1.5) ? 0.5 : 0.0;
        out.ldos[i * BINS + bin_idx] = static_cast<real_t>(peak + fermi_bg);
      }
    }
    return out;
  }

  [[nodiscard]] size_t evalCount() const noexcept {
    return eval_count_.load(std::memory_order_relaxed);
  }

private:
  HarmonicChainMockMLIP force_model_;
  double ldos_slope_x_;
  mutable std::atomic<size_t> eval_count_{0};
};

void verifyFermiDosGradients(const std::vector<double> &grads) {
  EXPECT_GT(grads[0], 1.5);
  EXPECT_NEAR(grads[1], 0.0, 1e-2);
  EXPECT_NEAR(grads[2], 0.0, 1e-2);
}

void verifyJointEliashbergDiagnostics(const correlation::calculators::FrozenPhononResult &res) {
  ASSERT_EQ(res.eliashberg_a2f.bins.size(), res.phonon_dos.bins.size());
  ASSERT_TRUE(res.eliashberg_a2f.partials.contains("Total"));
  ASSERT_TRUE(res.superconducting.has_eliashberg);
  EXPECT_GT(res.superconducting.lambda, static_cast<real_t>(0.0));
  EXPECT_GT(res.superconducting.omega_log_mev, static_cast<real_t>(0.0));
  verifyFermiDosGradients(res.fermi_dos_gradients);
}

TEST(FrozenPhononCalculatorTests, JointEliashbergAndProgressCallbackZeroExtraEvaluations) {
  Cell prim(Vector3<real_t>{3.0, 0.0, 0.0}, Vector3<real_t>{0.0, 12.0, 0.0},
            Vector3<real_t>{0.0, 0.0, 12.0});
  prim.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});

  HarmonicLdosMockMLIP model(10.0, 3.0, 2.5);
  FrozenPhononParams params;
  params.model = &model;
  params.displacement_step = static_cast<real_t>(0.02);
  params.supercell_dims = {4, 1, 1};
  params.q_mesh = {8, 1, 1};
  params.compute_eliashberg = true;

  std::vector<float> progress_vals;
  const auto res = FrozenPhononCalculator::calculate(
      prim, params, nullptr, [&progress_vals](float progress, const std::string & /*msg*/) {
        progress_vals.push_back(progress);
      });

  // Central differences on 1 primitive atom = exactly 6 MLIP evaluations (zero extra for a2F!)
  EXPECT_EQ(model.evalCount(), 6U);

  // Progress callback emitted per displacement + diagonalization + completion
  ASSERT_GE(progress_vals.size(), 4U);
  EXPECT_GT(progress_vals.front(), 0.0F);
  EXPECT_FLOAT_EQ(progress_vals.back(), 1.0F);

  verifyJointEliashbergDiagnostics(res);
}

[[nodiscard]] std::string findJointTorchScriptPath() {
  const std::array<std::filesystem::path, 3> candidates = {
      std::filesystem::path("models/joint_correlation.ts.pt"),
      std::filesystem::path("../models/joint_correlation.ts.pt"),
      std::filesystem::path("../../models/joint_correlation.ts.pt"),
  };
  for (const auto &cand : candidates) {
    if (std::filesystem::is_regular_file(cand)) {
      return std::filesystem::canonical(cand).string();
    }
  }
  return "";
}

[[nodiscard]] Cell buildAlphaBismuthPrimitiveCell() {
  constexpr double K_AR = 4.746;
  constexpr double K_ALPHA_DEG = 57.23;
  constexpr double K_ALPHA_RAD = K_ALPHA_DEG * std::numbers::pi / 180.0;
  const double cos_a = std::cos(K_ALPHA_RAD);
  const double sin_a = std::sin(K_ALPHA_RAD);
  const double c_y = (cos_a - cos_a * cos_a) / sin_a;
  const double c_z = std::sqrt(std::max(1e-9, 1.0 - cos_a * cos_a - c_y * c_y));

  const Vector3<double> vec_a{K_AR, 0.0, 0.0};
  const Vector3<double> vec_b{K_AR * cos_a, K_AR * sin_a, 0.0};
  const Vector3<double> vec_c{K_AR * cos_a, K_AR * c_y, K_AR * c_z};
  const Vector3<double> diag = vec_a + vec_b + vec_c;

  Cell cell(std::array<real_t, 6>{static_cast<real_t>(K_AR), static_cast<real_t>(K_AR),
                                  static_cast<real_t>(K_AR), static_cast<real_t>(K_ALPHA_DEG),
                                  static_cast<real_t>(K_ALPHA_DEG),
                                  static_cast<real_t>(K_ALPHA_DEG)});
  for (const double frac_u : {0.234, 1.0 - 0.234}) {
    cell.addAtom("Bi", Vector3<real_t>{static_cast<real_t>(frac_u * diag.x()),
                                       static_cast<real_t>(frac_u * diag.y()),
                                       static_cast<real_t>(frac_u * diag.z())});
  }
  return cell;
}

[[nodiscard]] Cell buildBernalGraphitePrimitiveCell() {
  constexpr double K_A = 2.46;
  constexpr double K_C = 6.71;
  Cell cell(std::array<real_t, 6>{static_cast<real_t>(K_A), static_cast<real_t>(K_A),
                                  static_cast<real_t>(K_C), static_cast<real_t>(90.0),
                                  static_cast<real_t>(90.0), static_cast<real_t>(120.0)});
  constexpr std::array<std::array<double, 3>, 4> K_BASIS = {{
      {0.0, 0.0, 0.0},
      {1.0 / 3.0, 2.0 / 3.0, 0.0},
      {0.0, 0.0, 0.5},
      {2.0 / 3.0, 1.0 / 3.0, 0.5},
  }};
  for (const auto &frac : K_BASIS) {
    const double pos_x = frac[0] * K_A - 0.5 * frac[1] * K_A;
    const double pos_y = 0.5 * frac[1] * K_A * std::numbers::sqrt3;
    const double pos_z = frac[2] * K_C;
    cell.addAtom("C", Vector3<real_t>{static_cast<real_t>(pos_x), static_cast<real_t>(pos_y),
                                      static_cast<real_t>(pos_z)});
  }
  return cell;
}

void verifyGraphiteFrozenEliashberg(const correlation::calculators::FrozenPhononResult &gr_res) {
  ASSERT_TRUE(gr_res.superconducting.has_eliashberg);
  EXPECT_GT(gr_res.superconducting.lambda, static_cast<real_t>(0.01));
  EXPECT_LT(gr_res.superconducting.lambda, static_cast<real_t>(0.25));
  EXPECT_LT(gr_res.superconducting.tc_allen_dynes_k, static_cast<real_t>(0.05));
}

void verifyAlphaBiFrozenEliashberg(const correlation::calculators::FrozenPhononResult &bi_res,
                                   real_t graphite_lambda) {
  ASSERT_TRUE(bi_res.superconducting.has_eliashberg);
  EXPECT_GT(bi_res.superconducting.lambda, static_cast<real_t>(0.20));
  EXPECT_GT(bi_res.superconducting.omega_log_mev, static_cast<real_t>(1.5));
  EXPECT_LT(bi_res.superconducting.omega_log_mev, static_cast<real_t>(8.0));
  EXPECT_GT(bi_res.superconducting.tc_allen_dynes_k, static_cast<real_t>(0.05));
  EXPECT_GT(bi_res.superconducting.lambda, graphite_lambda);
}

TEST(FrozenPhononCalculatorTests, EliashbergLambdaIsSupercellInvariant) {
  Cell prim1(Vector3<real_t>{3.0, 0.0, 0.0}, Vector3<real_t>{0.0, 12.0, 0.0},
             Vector3<real_t>{0.0, 0.0, 12.0});
  prim1.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});

  Cell prim2(Vector3<real_t>{6.0, 0.0, 0.0}, Vector3<real_t>{0.0, 12.0, 0.0},
             Vector3<real_t>{0.0, 0.0, 12.0});
  prim2.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});
  prim2.addAtom("Si", Vector3<real_t>{3.0, 0.0, 0.0});

  // Keep slope small enough that both x=0 and x=3 occupied peaks remain well below E_F = 0.
  HarmonicLdosMockMLIP model(10.0, 3.0, 0.2);
  FrozenPhononParams params1;
  params1.model = &model;
  params1.displacement_step = static_cast<real_t>(0.02);
  params1.supercell_dims = {4, 1, 1};
  params1.q_mesh = {8, 1, 1};
  params1.compute_eliashberg = true;

  FrozenPhononParams params2 = params1;
  params2.supercell_dims = {2, 1, 1};
  params2.q_mesh = {4, 1, 1};

  const auto res1 = FrozenPhononCalculator::calculate(prim1, params1);
  const auto res2 = FrozenPhononCalculator::calculate(prim2, params2);

  ASSERT_TRUE(res1.superconducting.has_eliashberg);
  ASSERT_TRUE(res2.superconducting.has_eliashberg);
  EXPECT_GT(res1.superconducting.lambda, static_cast<real_t>(0.0));
  EXPECT_NEAR(res1.superconducting.lambda, res2.superconducting.lambda,
              static_cast<real_t>(0.05) * res1.superconducting.lambda);
}

TEST(FrozenPhononCalculatorTests, LibTorchJointModelGraphiteAndAlphaBismuthEliashberg) {
  if (!correlation::mlip::MLIPModelFactory::hasLibTorch()) {
    GTEST_SKIP() << "LibTorch disabled; skipping joint_correlation.ts.pt frozen-phonon test.";
  }
  const std::string ts_path = findJointTorchScriptPath();
  if (ts_path.empty()) {
    GTEST_SKIP() << "models/joint_correlation.ts.pt not present; skipping test.";
  }

  const correlation::mlip::TorchGNNModel model(ts_path, "cpu", static_cast<real_t>(0.0));
  ASSERT_TRUE(model.isLoaded());

  FrozenPhononParams bi_params;
  bi_params.model = &model;
  bi_params.supercell_dims = {2, 2, 2};
  bi_params.q_mesh = {6, 6, 6};
  bi_params.dos_sigma_mev = static_cast<real_t>(0.5);
  bi_params.compute_eliashberg = true;
  const auto bi_res =
      FrozenPhononCalculator::calculate(buildAlphaBismuthPrimitiveCell(), bi_params);

  FrozenPhononParams gr_params;
  gr_params.model = &model;
  gr_params.supercell_dims = {2, 2, 1};
  gr_params.q_mesh = {6, 6, 2};
  gr_params.dos_sigma_mev = static_cast<real_t>(2.0);
  gr_params.compute_eliashberg = true;
  const auto gr_res =
      FrozenPhononCalculator::calculate(buildBernalGraphitePrimitiveCell(), gr_params);

  verifyGraphiteFrozenEliashberg(gr_res);
  verifyAlphaBiFrozenEliashberg(bi_res, gr_res.superconducting.lambda);
}

} // namespace
