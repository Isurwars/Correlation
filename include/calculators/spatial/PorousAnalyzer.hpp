/**
 * @file PorousAnalyzer.hpp
 * @brief Porous materials characterization suite: Largest Cavity Diameter (LCD / D_i), Pore
 * Limiting Diameter (PLD / D_f), D_if, Gelb-Gubbins Pore Size Distribution (PSD), channel
 * percolation dimensionality (0D-3D), and directional geometric tortuosity.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "calculators/BaseCalculator.hpp"
#include "calculators/spatial/SurfaceMeshCalculator.hpp"
#include "core/Cell.hpp"
#include "render3d/Scene3D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <unordered_map>
#include <vector>

namespace correlation::calculators {

/**
 * @struct PorousAnalysisParams
 * @brief Configuration for porous network characterization (LCD/PLD, PSD, percolation, tortuosity).
 */
struct PorousAnalysisParams {
  ProbeGas probe_gas{ProbeGas::Custom};
  float probe_radius{1.28F};     ///< Probe radius for dimensionality & tortuosity (Angstroms).
  float grid_spacing{0.35F};     ///< Target voxel spacing (Angstroms).
  std::size_t max_grid_dim{72U}; ///< Maximum voxels per lattice axis.
  float radius_scale{1.0F};      ///< Scaling multiplier for framework vdW radii.
  std::size_t psd_bins{80U};     ///< Number of bins for Gelb-Gubbins PSD histogram.
  bool compute_psd{true};        ///< Enable Gelb-Gubbins geometric PSD calculation.
  bool compute_tortuosity{true}; ///< Enable directional Dijkstra tortuosity & skeleton extraction.
  std::unordered_map<std::string, float>
      custom_radii; ///< Optional per-element vdW radius overrides.
};

/**
 * @struct PorousAnalysisResult
 * @brief Complete porous network metrics, PSD histograms, and 3D channel skeleton geometry.
 */
struct PorousAnalysisResult {
  // Critical pore diameters (Angstroms)
  double lcd_ang{0.0}; ///< Largest Cavity Diameter D_i (largest included sphere).
  double pld_ang{0.0}; ///< Pore Limiting Diameter D_f (largest percolating free sphere).
  double dif_ang{0.0}; ///< Largest included sphere along the percolating free path D_if.
  std::array<float, 3> lcd_center{0.0F, 0.0F, 0.0F}; ///< World center of the LCD sphere (A).

  // Percolation topology & directional tortuosity
  int channel_dimensionality{0}; ///< Maximum percolation rank: 0 (0D), 1 (1D), 2 (2D), 3 (3D).
  std::array<bool, 3> percolates_axis{false, false, false}; ///< Percolation along a, b, c axes.
  std::array<double, 3> tortuosity{0.0, 0.0, 0.0}; ///< Geodesic/Euclidean tortuosity tau_a,b,c (>=1
                                                   ///< if percolating, 0 if blocked).

  // Gelb-Gubbins Pore Size Distribution histograms (2D PlotController ready)
  analysis::Histogram psd_histogram;            ///< Differential PSD dV/dd.
  analysis::Histogram cumulative_psd_histogram; ///< Cumulative pore volume fraction V(>= d).

  // 3D pore-channel skeleton tubes (Scene3D Vulkan & CPU ready)
  std::vector<render3d::ArrowInstance> channel_skeleton;
};

/**
 * @class PorousAnalyzer
 * @brief Computes Zeo++/PoreBlazer-grade porous characterization metrics natively in C++23.
 *
 * Citations:
 * - L. D. Gelb and K. E. Gubbins, Langmuir 15, 305-308 (1999) (Geometric PSD).
 * - T. F. Willems et al., Microporous Mesoporous Mater. 149, 134-141 (2012) (Zeo++ LCD/PLD).
 */
class PorousAnalyzer : public BaseCalculator {
public:
  [[nodiscard]] std::string_view getName() const override { return "PorousAnalyzer"; }
  [[nodiscard]] std::string_view getShortName() const override { return "porous"; }
  [[nodiscard]] std::string_view getGroup() const override { return groups::kTopologyPorosity; }
  [[nodiscard]] std::string_view getDescription() const override {
    return "Computes LCD/PLD pore diameters, Gelb-Gubbins PSD, percolation dimensionality, and "
           "tortuosity.";
  }

  [[nodiscard]] bool isFrameCalculator() const override { return true; }
  [[nodiscard]] bool isTrajectoryCalculator() const override { return false; }

  void calculateFrame(correlation::analysis::DistributionFunctions &dists,
                      const correlation::analysis::AnalysisSettings &settings) const override;

  /**
   * @brief Runs full porous network characterization on cell.
   * @param[in] cell Periodic simulation cell.
   * @param[in] params Probe gas/radius, grid resolution, and PSD/tortuosity toggles.
   * @return PorousAnalysisResult with LCD/PLD/D_if, dimensionality, tortuosity, PSD, and skeleton.
   */
  [[nodiscard]] static PorousAnalysisResult analyze(const correlation::core::Cell &cell,
                                                    const PorousAnalysisParams &params = {});

  /**
   * @brief Computes the differential Gelb-Gubbins Pore Size Distribution histogram.
   */
  [[nodiscard]] static correlation::analysis::Histogram
  calculate(const correlation::core::Cell &cell, const PorousAnalysisParams &params = {});
};

} // namespace correlation::calculators
