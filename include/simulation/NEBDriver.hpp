/**
 * @file NEBDriver.hpp
 * @brief Climbing-Image Nudged Elastic Band (CI-NEB) transition-state barrier solver for MLIPs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "mlip/MLIPInterface.hpp"

#include <expected>
#include <string>
#include <vector>

namespace correlation::simulation {

/**
 * @brief Configuration options for NEBDriver.
 */
struct NEBOptions {
  int num_images{5};           ///< Total images including fixed initial and final endpoints (>= 3).
  double spring_constant{1.0}; ///< Elastic spring constant k (eV/A^2).
  bool climbing_image{true};   ///< Enable Henkelman-Jonsson Climbing-Image NEB (CI-NEB).
  int max_steps{300};
  double fmax_ev_a{0.02}; ///< Convergence threshold on max NEB force (eV/A).
  double max_step_a{0.15};
  double dt_fs{1.0};
};

/**
 * @brief Output of a CI-NEB calculation: converged MEP images, energy profile, and barriers.
 */
struct NEBResult {
  core::Trajectory images;              ///< Converged minimum-energy path images (0 .. N-1).
  std::vector<double> reaction_coord_a; ///< Cumulative path distance in Angstroms.
  std::vector<double> energies_ev;      ///< Potential energy of each image (eV).
  int saddle_index{0};                  ///< Index of the highest-energy image.
  double forward_barrier_ev{0.0};       ///< E_saddle - E_initial (eV).
  double reverse_barrier_ev{0.0};       ///< E_saddle - E_final (eV).
  bool converged{false};
  int steps_taken{0};
  double final_fmax_ev_a{0.0};
};

/**
 * @class NEBDriver
 * @brief Finds minimum-energy reaction pathways and saddle points using CI-NEB + FIRE.
 */
class NEBDriver {
public:
  /**
   * @brief Interpolates `options.num_images` between `initial_cell` and `final_cell` and relaxes
   *        the band using `model`.
   */
  [[nodiscard]] static std::expected<NEBResult, std::string> run(const core::Cell &initial_cell,
                                                                 const core::Cell &final_cell,
                                                                 const mlip::MLIPInterface &model,
                                                                 const NEBOptions &options = {});
};

} // namespace correlation::simulation
