/**
 * @file NebProfileAnalyzer.hpp
 * @brief Minimum-energy path (MEP) spline interpolator and activation barrier analyzer for NEB/TS runs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <cstddef>
#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief Analyzed NEB minimum-energy path profile with interpolated barrier metrics.
 */
struct NebProfileResult {
  std::vector<double> image_coords;
  std::vector<double> image_energies_ev;
  std::vector<double> spline_coords;
  std::vector<double> spline_energies_ev;
  double forward_barrier_ev{0.0};
  double reverse_barrier_ev{0.0};
  double reaction_energy_ev{0.0};
  double ts_coord{0.0};
  double ts_energy_ev{0.0};
  std::size_t ts_image_index{0U};
};

/**
 * @brief Evaluates smooth NEB reaction pathways and forward/reverse activation barriers.
 */
class NebProfileAnalyzer {
public:
  /**
   * @brief Analyzes a sequence of image energies with uniform normalized reaction coordinate [0, 1].
   * @param[in] energies_ev Image energies from reactant (index 0) to product (index N-1).
   * @param[in] samples_per_segment Number of spline samples per inter-image interval (>= 2).
   * @return NebProfileResult or error message if fewer than 2 images are given.
   */
  [[nodiscard]] static std::expected<NebProfileResult, std::string>
  analyze(std::span<const double> energies_ev, int samples_per_segment = 20);

  /**
   * @brief Analyzes image energies with explicit monotonically increasing reaction coordinates.
   * @param[in] reaction_coords Reaction coordinate per image (same length as `energies_ev`).
   * @param[in] energies_ev Image energies in eV.
   * @param[in] samples_per_segment Number of spline samples per inter-image interval (>= 2).
   * @return NebProfileResult or error message.
   */
  [[nodiscard]] static std::expected<NebProfileResult, std::string>
  analyze(std::span<const double> reaction_coords, std::span<const double> energies_ev,
          int samples_per_segment = 20);
};

} // namespace correlation::analysis::thermo
