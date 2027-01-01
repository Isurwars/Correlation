/**
 * @file SimulationDriversTests.cpp
 * @brief Physics validation tests for GeometryOptimizer, MDDriver, and NEBDriver using analytic
 *        MLIPInterface models.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "core/Cell.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/Precision.hpp"
#include "mlip/MLIPInterface.hpp"
#include "simulation/GeometryOptimizer.hpp"
#include "simulation/MDDriver.hpp"
#include "simulation/NEBDriver.hpp"

#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

namespace {

using correlation::real_t;
using correlation::core::Cell;
using correlation::math::Matrix3;
using correlation::math::Vector3;
using correlation::mlip::MLIPInterface;
using correlation::mlip::MLIPOutput;
using correlation::simulation::GeometryOptimizationOptions;
using correlation::simulation::GeometryOptimizer;
using correlation::simulation::MDDriver;
using correlation::simulation::MDEnsemble;
using correlation::simulation::MDOptions;
using correlation::simulation::NEBDriver;
using correlation::simulation::NEBOptions;
using correlation::simulation::OptimizerMethod;

/**
 * @brief Harmonic oscillator potential around per-atom equilibrium sites plus optional isotropic
 *        lattice strain energy V_cell = 0.5 * k_cell * (a - a_eq)^2.
 */
struct HarmonicParams {
  double spring_k{1.0};
  double eq_lattice{10.0};
  double cell_stiffness{0.0};
};

class HarmonicCrystalModel final : public MLIPInterface {
public:
  HarmonicCrystalModel(std::vector<Vector3<real_t>> eq_positions, HarmonicParams params)
      : eq_positions_(std::move(eq_positions)), params_(params) {}

  [[nodiscard]] std::string getModelName() const override { return "HarmonicCrystalModel"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    const auto &atoms = cell.atoms();
    out.forces.resize(atoms.size(), Vector3<real_t>{0.0, 0.0, 0.0});
    double energy = 0.0;

    for (size_t idx = 0; idx < atoms.size(); ++idx) {
      const Vector3<real_t> disp = atoms[idx].position() - eq_positions_[idx];
      const auto disp_x = static_cast<double>(disp.x());
      const auto disp_y = static_cast<double>(disp.y());
      const auto disp_z = static_cast<double>(disp.z());
      energy += 0.5 * params_.spring_k * (disp_x * disp_x + disp_y * disp_y + disp_z * disp_z);
      out.forces[idx] = Vector3<real_t>{
          static_cast<real_t>(-params_.spring_k * disp_x),
          static_cast<real_t>(-params_.spring_k * disp_y),
          static_cast<real_t>(-params_.spring_k * disp_z),
      };
    }

    if (params_.cell_stiffness > 0.0) {
      const auto lat_a = static_cast<double>(cell.latticeParameters().at(0));
      const double delta_a = lat_a - params_.eq_lattice;
      energy += 0.5 * params_.cell_stiffness * delta_a * delta_a;
      const double stress_ev_a3 =
          params_.cell_stiffness * delta_a / std::max(1.0, static_cast<double>(cell.volume()));
      out.stress = Matrix3<real_t>::identity() * static_cast<real_t>(stress_ev_a3);
    }

    out.total_energy = static_cast<real_t>(energy);
    return out;
  }

private:
  std::vector<Vector3<real_t>> eq_positions_;
  HarmonicParams params_;
};

/**
 * @brief Symmetric 1D double-well potential V(x,y,z) = E_b * ((x - x0)^2 - 1)^2 + 2*(y^2 + z^2)
 *        with minima at x = x0 +/- 1 and saddle at x = x0 with exact barrier E_b.
 */
class DoubleWellModel final : public MLIPInterface {
public:
  DoubleWellModel(double center_x, double barrier_ev)
      : center_x_(center_x), barrier_ev_(barrier_ev) {}

  [[nodiscard]] std::string getModelName() const override { return "DoubleWellModel"; }

  [[nodiscard]] MLIPOutput evaluate(const Cell &cell) const override {
    MLIPOutput out;
    const auto &atoms = cell.atoms();
    out.forces.resize(atoms.size(), Vector3<real_t>{0.0, 0.0, 0.0});
    double energy = 0.0;
    for (size_t idx = 0; idx < atoms.size(); ++idx) {
      const double coord_x = static_cast<double>(atoms[idx].position().x()) - center_x_;
      const double coord_y = static_cast<double>(atoms[idx].position().y()) - 5.0;
      const double coord_z = static_cast<double>(atoms[idx].position().z()) - 5.0;
      const double term = (coord_x * coord_x) - 1.0;
      energy += barrier_ev_ * term * term + 2.0 * (coord_y * coord_y + coord_z * coord_z);
      const double force_x = -4.0 * barrier_ev_ * coord_x * term;
      const double force_y = -4.0 * coord_y;
      const double force_z = -4.0 * coord_z;
      out.forces[idx] = Vector3<real_t>{static_cast<real_t>(force_x), static_cast<real_t>(force_y),
                                        static_cast<real_t>(force_z)};
    }
    out.total_energy = static_cast<real_t>(energy);
    return out;
  }

private:
  double center_x_{5.0};
  double barrier_ev_{0.8};
};

Cell makeCubicCell(double box_length, const std::vector<Vector3<real_t>> &positions) {
  const auto box_r = static_cast<real_t>(box_length);
  Cell cell({box_r, box_r, box_r, static_cast<real_t>(90.0), static_cast<real_t>(90.0),
             static_cast<real_t>(90.0)});
  for (const auto &pos : positions) {
    cell.addAtom("Si", pos);
  }
  return cell;
}

TEST(SimulationDriversTests, FireAndLbfgsRecoverHarmonicMinimum) {
  const std::vector<Vector3<real_t>> eq_pos = {
      {2.0, 2.0, 2.0},
      {5.0, 5.0, 5.0},
  };
  const std::vector<Vector3<real_t>> displaced = {
      {static_cast<real_t>(2.4), static_cast<real_t>(1.7), static_cast<real_t>(2.3)},
      {static_cast<real_t>(4.6), static_cast<real_t>(5.5), static_cast<real_t>(4.8)},
  };
  const HarmonicCrystalModel model(eq_pos, {.spring_k = 4.0});
  const Cell initial = makeCubicCell(10.0, displaced);

  GeometryOptimizationOptions fire_opts;
  fire_opts.method = OptimizerMethod::FIRE;
  fire_opts.fmax_ev_a = 1e-5;
  fire_opts.max_steps = 400;
  const auto fire_res = GeometryOptimizer::optimize(initial, model, fire_opts);
  ASSERT_TRUE(fire_res.has_value()) << fire_res.error();
  EXPECT_TRUE(fire_res.value().converged);
  EXPECT_LT(fire_res.value().final_fmax_ev_a, 1e-5);
  EXPECT_NEAR(fire_res.value().final_energy_ev, 0.0, 1e-8);

  GeometryOptimizationOptions lbfgs_opts;
  lbfgs_opts.method = OptimizerMethod::LBFGS;
  lbfgs_opts.fmax_ev_a = 1e-5;
  lbfgs_opts.max_steps = 100;
  const auto lbfgs_res = GeometryOptimizer::optimize(initial, model, lbfgs_opts);
  ASSERT_TRUE(lbfgs_res.has_value()) << lbfgs_res.error();
  EXPECT_TRUE(lbfgs_res.value().converged);
  EXPECT_LT(lbfgs_res.value().final_fmax_ev_a, 1e-5);
  EXPECT_NEAR(lbfgs_res.value().final_energy_ev, 0.0, 1e-8);
}

TEST(SimulationDriversTests, VariableCellRelaxReducesHydrostaticStress) {
  const std::vector<Vector3<real_t>> eq_pos = {{5.0, 5.0, 5.0}};
  const HarmonicCrystalModel model(eq_pos,
                                   {.spring_k = 2.0, .eq_lattice = 10.0, .cell_stiffness = 20.0});
  const Cell strained = makeCubicCell(10.6, eq_pos);

  GeometryOptimizationOptions opts;
  opts.method = OptimizerMethod::FIRE;
  opts.relax_cell = true;
  opts.target_pressure_gpa = 0.0;
  opts.cell_step_scale = 0.02;
  opts.max_steps = 150;
  opts.fmax_ev_a = 1e-4;

  const auto res = GeometryOptimizer::optimize(strained, model, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto initial_lat = static_cast<double>(strained.latticeParameters().at(0));
  const auto final_lat = static_cast<double>(res.value().final_cell.latticeParameters().at(0));
  EXPECT_LT(std::abs(final_lat - 10.0), std::abs(initial_lat - 10.0));
}

TEST(SimulationDriversTests, VariableCellRelaxPreservesMonoclinicLatticeOrientation) {
  const Vector3<real_t> vec_a{10.5F, 0.0F, 0.0F};
  const Vector3<real_t> vec_b{2.0F, 10.0F, 0.0F};
  const Vector3<real_t> vec_c{0.0F, 0.0F, 10.0F};
  Cell monoclinic(vec_a, vec_b, vec_c);
  monoclinic.addAtom("Si", {5.0F, 5.0F, 5.0F});

  const HarmonicCrystalModel model({{5.0F, 5.0F, 5.0F}},
                                   {.spring_k = 2.0, .eq_lattice = 10.0, .cell_stiffness = 20.0});
  GeometryOptimizationOptions opts;
  opts.relax_cell = true;
  opts.max_steps = 20;
  opts.cell_step_scale = 0.02;

  const auto res = GeometryOptimizer::optimize(monoclinic, model, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  const auto &final_lat = res.value().final_cell.latticeVectors();
  // Column 0 (vec_a) must stay along +x (zero y, z); column 1 (vec_b) keeps its positive x tilt.
  EXPECT_NEAR(static_cast<double>(final_lat[0].y()), 0.0, 1e-5);
  EXPECT_GT(static_cast<double>(final_lat[1].x()), 1.0);
}

TEST(SimulationDriversTests, NveConservesTotalEnergy) {
  const std::vector<Vector3<real_t>> eq_pos = {
      {2.5, 2.5, 2.5},
      {7.5, 7.5, 7.5},
  };
  const std::vector<Vector3<real_t>> displaced = {
      {static_cast<real_t>(2.7), static_cast<real_t>(2.5), static_cast<real_t>(2.5)},
      {static_cast<real_t>(7.3), static_cast<real_t>(7.5), static_cast<real_t>(7.5)},
  };
  const HarmonicCrystalModel model(eq_pos, {.spring_k = 3.0});
  const Cell initial = makeCubicCell(10.0, displaced);

  MDOptions opts;
  opts.ensemble = MDEnsemble::NVE;
  opts.num_steps = 500;
  opts.timestep_fs = 0.5;
  opts.temperature_k = 300.0;
  opts.initialize_velocities = true;
  opts.random_seed = 12345U;
  opts.trajectory_stride = 50;

  const auto res = MDDriver::run(initial, model, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_GT(res.value().trajectory.getFrameCount(), 5U);
  const double rel_drift = std::abs(res.value().energy_drift_ev) /
                           std::max(1e-6, std::abs(res.value().mean_total_energy_ev));
  EXPECT_LT(rel_drift, 1e-3);
}

TEST(SimulationDriversTests, NvtEnsemblesAndNptRunCleanly) {
  const std::vector<Vector3<real_t>> eq_pos = {
      {2.0, 2.0, 2.0},
      {5.0, 5.0, 5.0},
      {8.0, 8.0, 8.0},
      {2.0, 8.0, 5.0},
  };
  const HarmonicCrystalModel model(eq_pos,
                                   {.spring_k = 2.5, .eq_lattice = 10.0, .cell_stiffness = 10.0});
  const Cell initial = makeCubicCell(10.0, eq_pos);

  for (const MDEnsemble ensemble :
       {MDEnsemble::NVTLangevin, MDEnsemble::NVTNoseHoover, MDEnsemble::NPTBerendsen}) {
    MDOptions opts;
    opts.ensemble = ensemble;
    opts.num_steps = 200;
    opts.timestep_fs = 1.0;
    opts.temperature_k = 300.0;
    opts.random_seed = 77U;
    opts.trajectory_stride = 50;

    const auto res = MDDriver::run(initial, model, opts);
    ASSERT_TRUE(res.has_value()) << res.error();
    EXPECT_GT(res.value().mean_temperature_k, 50.0);
    EXPECT_LT(res.value().mean_temperature_k, 900.0);
    EXPECT_EQ(res.value().thermo.rowCount(), 201U);
  }
}

TEST(SimulationDriversTests, CiNebRecoversExactDoubleWellBarrier) {
  constexpr double K_BARRIER_EV = 0.80;
  const DoubleWellModel model(5.0, K_BARRIER_EV);
  const Cell initial = makeCubicCell(10.0, {{4.0, 5.0, 5.0}});
  const Cell final_state = makeCubicCell(10.0, {{6.0, 5.0, 5.0}});

  NEBOptions opts;
  opts.num_images = 7;
  opts.spring_constant = 1.5;
  opts.climbing_image = true;
  opts.max_steps = 400;
  opts.fmax_ev_a = 1e-3;

  const auto res = NEBDriver::run(initial, final_state, model, opts);
  ASSERT_TRUE(res.has_value()) << res.error();
  EXPECT_TRUE(res.value().converged);
  EXPECT_EQ(res.value().energies_ev.size(), 7U);
  EXPECT_NEAR(res.value().forward_barrier_ev, K_BARRIER_EV, 0.01);
  EXPECT_NEAR(res.value().reverse_barrier_ev, K_BARRIER_EV, 0.01);
}

} // namespace
