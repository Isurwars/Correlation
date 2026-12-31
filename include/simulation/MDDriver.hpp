/**
 * @file MDDriver.hpp
 * @brief MLIP-driven Molecular Dynamics engine (NVE, NVT Langevin, NVT Nosé-Hoover, NPT Berendsen).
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
 * @brief Supported molecular dynamics thermodynamic ensembles.
 */
enum class MDEnsemble : std::uint8_t {
  NVE,           ///< Microcanonical Velocity-Verlet.
  NVTLangevin,   ///< Canonical BAOAB Langevin thermostat.
  NVTNoseHoover, ///< Canonical Nosé-Hoover thermostat.
  NPTBerendsen,  ///< Isothermal-isobaric Langevin + Berendsen isotropic barostat.
  NPTMTK         ///< Isothermal-isobaric Martyna-Tobias-Klein (MTK) Nosé-Hoover barostat.
};

/**
 * @brief Configuration options for MDDriver.
 */
struct MDOptions {
  MDEnsemble ensemble{MDEnsemble::NVE};
  int num_steps{500};
  double timestep_fs{1.0};
  double temperature_k{300.0};
  double pressure_gpa{0.0};
  double friction_inv_fs{0.01};         ///< Langevin friction gamma (fs^-1).
  double thermostat_tau_fs{50.0};       ///< Nosé-Hoover relaxation time (fs).
  double barostat_tau_fs{200.0};        ///< Berendsen barostat relaxation time (fs).
  double compressibility_inv_gpa{0.01}; ///< Estimated isothermal compressibility (GPa^-1).
  bool initialize_velocities{true};
  std::uint64_t random_seed{42U};
  int trajectory_stride{10};
};

/**
 * @brief Output of an MDDriver run: trajectory, thermodynamic log, and summary statistics.
 */
struct MDResult {
  core::Cell final_cell;
  core::Trajectory trajectory;
  results::ThermoSeries thermo;
  double mean_temperature_k{0.0};
  double mean_total_energy_ev{0.0};
  double energy_drift_ev{0.0};
};

/**
 * @class MDDriver
 * @brief Double-precision molecular dynamics integrator driven by any MLIPInterface.
 */
class MDDriver {
public:
  using ProgressCallback = std::function<void(int step, double temperature_k, double total_e_ev)>;

  /**
   * @brief Runs molecular dynamics from `initial_cell` using `model`.
   */
  [[nodiscard]] static std::expected<MDResult, std::string>
  run(const core::Cell &initial_cell, const mlip::MLIPInterface &model,
      const MDOptions &options = {}, const ProgressCallback &progress = nullptr);
};

} // namespace correlation::simulation
