/**
 * @file WorkFunctionCalculator.hpp
 * @brief Surface work-function calculator with automatic vacuum plateau detection and dipole step.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/volumetric/PlanarAverageCalculator.hpp"

#include <expected>
#include <optional>
#include <string>
#include <utility>
#include <vector>

namespace correlation::calculators::volumetric {

/**
 * @brief Options controlling vacuum plateau detection for slab electrostatic potentials.
 */
struct WorkFunctionOptions {
  size_t axis{2};                  ///< Slab normal axis (0=a, 1=b, 2=c).
  double macro_window_a{0.0};      ///< Optional macroscopic smoothing width (A).
  double gradient_tol_ev_a{0.05};  ///< Max |dV/dz| (eV/A) for a vacuum plateau point.
  double min_plateau_width_a{2.0}; ///< Minimum contiguous plateau width (A).
  /// Optional manual vacuum window [z_min, z_max] in Angstroms (overrides automatic detection).
  std::optional<std::pair<double, double>> manual_window_a;
};

/**
 * @brief Computed slab work function and vacuum plateau diagnostics.
 */
struct WorkFunctionResult {
  PlanarAverageResult planar;
  double fermi_energy_ev{0.0};
  double vacuum_level_ev{0.0};
  double work_function_ev{0.0};      ///< Primary work function Phi = V_vac - E_F (eV).
  double vacuum_window_start_a{0.0}; ///< Start coordinate of detected vacuum plateau (A).
  double vacuum_window_end_a{0.0};   ///< End coordinate of detected vacuum plateau (A).
  double vacuum_std_ev{0.0};         ///< Standard deviation of potential inside plateau (eV).
  std::optional<double> work_function_alt_ev; ///< Secondary surface Phi if dipole step detected.
  double dipole_asymmetry_ev{0.0}; ///< |V_vac_left - V_vac_right| across dipole step (eV).
};

/**
 * @brief Stateless calculator extracting slab work functions from LOCPOT / CASTEP potential grids.
 */
class WorkFunctionCalculator {
public:
  /**
   * @brief Computes slab work function from a 3D electrostatic potential grid and Fermi energy.
   */
  [[nodiscard]] static std::expected<WorkFunctionResult, std::string>
  calculate(const core::VolumetricGrid &potential_grid, double fermi_energy_ev,
            const WorkFunctionOptions &options = {});
};

} // namespace correlation::calculators::volumetric
