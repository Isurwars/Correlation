/**
 * @file GeometryOptimizer.hpp
 * @brief FIRE and L-BFGS atomic and variable-cell geometry optimization drivers for MLIPInterface.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "mlip/MLIPInterface.hpp"
#include "results/CalculationResult.hpp"

#include <cstdint>
#include <expected>
#include <functional>
#include <string>

namespace correlation::simulation {

/**
 * @brief Supported geometry optimization algorithms.
 */
enum class OptimizerMethod : std::uint8_t {
  FIRE, ///< Fast Inertial Relaxation Engine (Bitzek et al., PRL 2006).
  LBFGS ///< Limited-memory Broyden-Fletcher-Goldfarb-Shanno quasi-Newton optimizer.
};

/**
 * @brief Configuration options for GeometryOptimizer.
 */
struct GeometryOptimizationOptions {
  OptimizerMethod method{OptimizerMethod::FIRE};
  int max_steps{500};
  double fmax_ev_a{1e-3};          ///< Convergence threshold on max |F_i| (eV/A).
  double max_step_a{0.2};          ///< Maximum single-atom displacement per step (A).
  double dt_fs{1.0};               ///< Initial FIRE pseudo-timestep (fs).
  double dt_max_fs{10.0};          ///< Maximum FIRE pseudo-timestep (fs).
  int lbfgs_memory{10};            ///< L-BFGS history depth m.
  bool relax_cell{false};          ///< Also relax lattice vectors against target pressure.
  double target_pressure_gpa{0.0}; ///< Target hydrostatic pressure for cell relaxation (GPa).
  double cell_step_scale{0.01};    ///< Strain step scaling per GPa of stress excess.
  int trajectory_stride{1};        ///< Record trajectory frame every N steps (>= 1).
};

/**
 * @brief Result returned by GeometryOptimizer::optimize.
 */
struct GeometryOptimizationResult {
  core::Cell final_cell;
  core::Trajectory trajectory;
  results::ThermoSeries log;
  bool converged{false};
  int steps_taken{0};
  double final_energy_ev{0.0};
  double final_fmax_ev_a{0.0};
};

/**
 * @class GeometryOptimizer
 * @brief Relaxes atomic coordinates (and optionally cell lattice) using any MLIPInterface.
 */
class GeometryOptimizer {
public:
  using ProgressCallback = std::function<void(int step, double energy_ev, double fmax_ev_a)>;

  /**
   * @brief Runs geometry optimization from `initial_cell` using `model`.
   */
  [[nodiscard]] static std::expected<GeometryOptimizationResult, std::string>
  optimize(const core::Cell &initial_cell, const mlip::MLIPInterface &model,
           const GeometryOptimizationOptions &options = {},
           const ProgressCallback &progress = nullptr);
};

} // namespace correlation::simulation
