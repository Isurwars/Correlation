/**
 * @file FrozenPhononCalculatorTests.cpp
 * @brief Scientific validation and unit tests for FrozenPhononCalculator.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/CalculatorFactory.hpp"
#include "calculators/ml/FrozenPhononCalculator.hpp"
#include "physics/PhysicalData.hpp"

#include <cmath>
#include <gtest/gtest.h>
#include <numbers>
#include <vector>

namespace {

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
  HarmonicChainMockMLIP(double kx, double ky, double kz, double eq_spacing)
      : kx_(kx), ky_(ky), kz_(kz), eq_spacing_(eq_spacing) {}

  [[nodiscard]] std::string getModelName() const override { return "HarmonicChainMock"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    const auto &atoms = cell.atoms();
    const size_t n = atoms.size();
    out.forces.assign(n, Vector3<real_t>{0.0, 0.0, 0.0});
    if (n < 2) {
      return out;
    }

    const double lx = static_cast<double>(cell.latticeVectors()[0].x());
    for (size_t i = 0; i < n; ++i) {
      const size_t next = (i + 1) % n;
      double dx =
          static_cast<double>(atoms[next].position().x()) - static_cast<double>(atoms[i].position().x());
      dx -= lx * std::round(dx / lx);
      const double stretch_x = dx - eq_spacing_;

      const double dy =
          static_cast<double>(atoms[next].position().y()) - static_cast<double>(atoms[i].position().y());
      const double dz =
          static_cast<double>(atoms[next].position().z()) - static_cast<double>(atoms[i].position().z());

      const double fx = kx_ * stretch_x;
      const double fy = ky_ * dy;
      const double fz = kz_ * dz;

      out.forces[i][0] += static_cast<real_t>(fx);
      out.forces[i][1] += static_cast<real_t>(fy);
      out.forces[i][2] += static_cast<real_t>(fz);
      out.forces[next][0] -= static_cast<real_t>(fx);
      out.forces[next][1] -= static_cast<real_t>(fy);
      out.forces[next][2] -= static_cast<real_t>(fz);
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
  SimpleCubicHarmonicMLIP(double k_spring, double lattice_a)
      : k_(k_spring), a_(lattice_a) {}

  [[nodiscard]] std::string getModelName() const override { return "SimpleCubicHarmonic"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    const auto &atoms = cell.atoms();
    const size_t n = atoms.size();
    out.forces.assign(n, Vector3<real_t>{0.0, 0.0, 0.0});

    const double r_cut = a_ * 1.15;
    for (size_t i = 0; i < n; ++i) {
      for (size_t j = i + 1; j < n; ++j) {
        const auto d_vec = cell.minimumImage(atoms[j].position() - atoms[i].position());
        const double dist = static_cast<double>(correlation::math::norm(d_vec));
        if (dist > 1e-6 && dist < r_cut) {
          // Isotropic harmonic bond spring anchored to ideal neighbor vector
          const double dx = static_cast<double>(d_vec.x());
          const double dy = static_cast<double>(d_vec.y());
          const double dz = static_cast<double>(d_vec.z());
          const double ux = std::round(dx / a_) * a_;
          const double uy = std::round(dy / a_) * a_;
          const double uz = std::round(dz / a_) * a_;

          const Vector3<real_t> force{static_cast<real_t>(k_ * (dx - ux)),
                                      static_cast<real_t>(k_ * (dy - uy)),
                                      static_cast<real_t>(k_ * (dz - uz))};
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
  const auto *by_short = correlation::calculators::CalculatorFactory::instance().getCalculator("Phonon");
  const auto *by_name = correlation::calculators::CalculatorFactory::instance().getCalculator(
      "Frozen Phonon (Harmonic)");
  ASSERT_NE(by_short, nullptr);
  EXPECT_EQ(by_short, by_name);
  EXPECT_TRUE(by_short->isFrameCalculator());
  EXPECT_FALSE(by_short->isTrajectoryCalculator());
}

TEST(FrozenPhononCalculatorTests, AnalyticMonatomicChainDispersionMatchesExactFormula) {
  // 1 Si atom in a = 3.0 A primitive cell, replicated 4x1x1
  Cell prim(Vector3<real_t>{3.0, 0.0, 0.0}, Vector3<real_t>{0.0, 12.0, 0.0},
            Vector3<real_t>{0.0, 0.0, 12.0});
  prim.addAtom("Si", Vector3<real_t>{0.0, 0.0, 0.0});

  constexpr double KX = 10.0;
  constexpr double KY = 4.0;
  constexpr double KZ = 2.0;
  HarmonicChainMockMLIP model(KX, KY, KZ, 3.0);

  FrozenPhononParams params;
  params.model = &model;
  params.displacement_step = static_cast<real_t>(0.02);
  params.supercell_dims = {4, 1, 1};
  params.q_mesh = {8, 1, 1};
  params.band_path = {
      QPointPathSegment{{0.0, 0.0, 0.0}, {0.5, 0.0, 0.0}, "G", "X", 11},
  };

  const auto res = FrozenPhononCalculator::calculate(prim, params);
  ASSERT_EQ(res.gamma_modes.frequencies_thz.size(), 3U);
  for (const double f : res.gamma_modes.frequencies_thz) {
    EXPECT_NEAR(f, 0.0, 1e-3);
  }
  EXPECT_EQ(res.imaginary_mode_count, 0U);

  const double m_si = static_cast<double>(correlation::physics::getAtomicMass("Si"));
  ASSERT_EQ(res.dispersion.q_points.size(), 11U);
  for (size_t idx = 0; idx < res.dispersion.q_points.size(); ++idx) {
    const double qx = res.dispersion.q_points[idx].x();
    const double sin_pi_q = std::abs(std::sin(std::numbers::pi * qx));
    const double exp_z = 2.0 * std::sqrt(KZ / m_si) * sin_pi_q * K_TO_THZ;
    const double exp_y = 2.0 * std::sqrt(KY / m_si) * sin_pi_q * K_TO_THZ;
    const double exp_x = 2.0 * std::sqrt(KX / m_si) * sin_pi_q * K_TO_THZ;

    EXPECT_NEAR(res.dispersion.bands_thz[idx][0], exp_z, 1e-2);
    EXPECT_NEAR(res.dispersion.bands_thz[idx][1], exp_y, 1e-2);
    EXPECT_NEAR(res.dispersion.bands_thz[idx][2], exp_x, 1e-2);
  }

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

  constexpr double KX = 12.0;
  HarmonicChainMockMLIP model(KX, 3.0, 3.0, 2.0);

  FrozenPhononParams params;
  params.model = &model;
  params.displacement_step = static_cast<real_t>(0.02);
  params.supercell_dims = {4, 1, 1};
  params.q_mesh = {12, 1, 1};
  params.band_path = {
      QPointPathSegment{{0.0, 0.0, 0.0}, {0.5, 0.0, 0.0}, "G", "X", 5},
  };

  const auto res = FrozenPhononCalculator::calculate(prim, params);
  const double m_si = static_cast<double>(correlation::physics::getAtomicMass("Si"));
  const double m_o = static_cast<double>(correlation::physics::getAtomicMass("O"));

  // Highest Gamma optical mode = sqrt(2 * KX * (1/m_Si + 1/m_O)) * K_TO_THZ
  const double expected_opt_gamma = std::sqrt(2.0 * KX * (1.0 / m_si + 1.0 / m_o)) * K_TO_THZ;
  EXPECT_NEAR(res.gamma_modes.frequencies_thz[5], expected_opt_gamma, 2e-2);

  // Zone-boundary (q=0.5) longitudinal modes: sqrt(2*KX/m_Si) and sqrt(2*KX/m_O)
  const double expected_zb_ac = std::sqrt(2.0 * KX / m_si) * K_TO_THZ;
  const double expected_zb_opt = std::sqrt(2.0 * KX / m_o) * K_TO_THZ;
  const auto &zb = res.dispersion.bands_thz.back();
  EXPECT_NEAR(zb[4], expected_zb_ac, 2e-2);
  EXPECT_NEAR(zb[5], expected_zb_opt, 2e-2);

  // Partial DOS sum rule & area normalization
  ASSERT_TRUE(res.phonon_dos.partials.contains("Total"));
  ASSERT_TRUE(res.phonon_dos.partials.contains("Si"));
  ASSERT_TRUE(res.phonon_dos.partials.contains("O"));
  const auto &tot = res.phonon_dos.partials.at("Total");
  const auto &si_p = res.phonon_dos.partials.at("Si");
  const auto &o_p = res.phonon_dos.partials.at("O");
  double area = 0.0;
  const double de =
      static_cast<double>(res.phonon_dos.bins[1]) - static_cast<double>(res.phonon_dos.bins[0]);
  for (size_t b = 0; b < tot.size(); ++b) {
    EXPECT_NEAR(static_cast<double>(si_p[b] + o_p[b]), static_cast<double>(tot[b]), 1e-4);
    area += static_cast<double>(tot[b]) * de;
  }
  EXPECT_NEAR(area, 1.0, 1e-3);
}

TEST(FrozenPhononCalculatorTests, EnforceSymmetryAndASRRestoresZeroAcousticModes) {
  constexpr size_t N = 4;
  constexpr size_t DIM = 3 * N;
  std::vector<double> fc(DIM * DIM, 0.0);
  // Construct noisy, asymmetric matrix with non-zero row sums
  for (size_t i = 0; i < DIM; ++i) {
    fc[i * DIM + i] = 10.0;
    for (size_t j = 0; j < DIM; ++j) {
      if (i != j) {
        fc[i * DIM + j] = -0.3 + 0.05 * static_cast<double>((i * 7 + j * 3) % 5);
      }
    }
  }

  FrozenPhononCalculator::enforceSymmetryAndASR(fc, N, N, true, true);

  // Check exact symmetry
  for (size_t i = 0; i < DIM; ++i) {
    for (size_t j = i + 1; j < DIM; ++j) {
      EXPECT_NEAR(fc[i * DIM + j], fc[j * DIM + i], 1e-13);
    }
  }
  // Check exact translational row sum = 0 for every (i, a, b)
  for (size_t i = 0; i < N; ++i) {
    for (size_t a = 0; a < 3; ++a) {
      for (size_t b = 0; b < 3; ++b) {
        double sum = 0.0;
        for (size_t j = 0; j < N; ++j) {
          sum += fc[(3 * i + a) * DIM + (3 * j + b)];
        }
        EXPECT_NEAR(sum, 0.0, 1e-12);
      }
    }
  }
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
  const auto &t0 = res.thermodynamics[0];
  EXPECT_GT(t0.zpe_ev_per_atom, 0.0);
  EXPECT_NEAR(t0.free_energy_ev_per_atom, t0.zpe_ev_per_atom, 1e-12);
  EXPECT_NEAR(t0.internal_energy_ev_per_atom, t0.zpe_ev_per_atom, 1e-12);
  EXPECT_DOUBLE_EQ(t0.entropy_kb_per_atom, 0.0);
  EXPECT_DOUBLE_EQ(t0.heat_capacity_kb_per_atom, 0.0);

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
      -5.0, 0.0, 0.0,
      0.0,  4.0, 0.0,
      0.0,  0.0, 4.0,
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
  HarmonicLdosMockMLIP(double kx, double eq_spacing, double ldos_slope_x)
      : force_model_(kx, 4.0, 2.0, eq_spacing), ldos_slope_x_(ldos_slope_x) {}

  [[nodiscard]] std::string getModelName() const override { return "HarmonicLdosMock"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    eval_count_.fetch_add(1, std::memory_order_relaxed);
    MLIPOutput out = force_model_.evaluate(cell);
    constexpr size_t BINS = 16;
    const size_t n = cell.atomCount();
    out.ldos_bins = BINS;
    out.ldos_e_min = static_cast<real_t>(-4.0);
    out.ldos_e_max = static_cast<real_t>(4.0);
    out.ldos.resize(n * BINS, static_cast<real_t>(0.0));
    for (size_t i = 0; i < n; ++i) {
      const double pos_x = static_cast<double>(cell.atoms()[i].position().x());
      const double n_ef = std::max(0.1, 1.5 + ldos_slope_x_ * pos_x);
      for (size_t b = 0; b < BINS; ++b) {
        out.ldos[i * BINS + b] = static_cast<real_t>(n_ef);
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
      prim, params, nullptr,
      [&progress_vals](float p, const std::string & /*msg*/) { progress_vals.push_back(p); });

  // Central differences on 1 primitive atom = exactly 6 MLIP evaluations (zero extra for a2F!)
  EXPECT_EQ(model.evalCount(), 6U);

  // Progress callback emitted per displacement + diagonalization + completion
  ASSERT_GE(progress_vals.size(), 4U);
  EXPECT_GT(progress_vals.front(), 0.0F);
  EXPECT_FLOAT_EQ(progress_vals.back(), 1.0F);

  // Joint a2F(w) and superconducting diagnostics populated on same energy grid as F(w)
  ASSERT_EQ(res.eliashberg_a2f.bins.size(), res.phonon_dos.bins.size());
  ASSERT_TRUE(res.eliashberg_a2f.partials.contains("Total"));
  ASSERT_TRUE(res.superconducting.has_eliashberg);
  EXPECT_GT(res.superconducting.lambda, static_cast<real_t>(0.0));
  EXPECT_GT(res.superconducting.omega_log_mev, static_cast<real_t>(0.0));
  EXPECT_NEAR(res.fermi_dos_gradients[0], 2.5, 1e-2);
  EXPECT_NEAR(res.fermi_dos_gradients[1], 0.0, 1e-2);
  EXPECT_NEAR(res.fermi_dos_gradients[2], 0.0, 1e-2);
}

} // namespace
