/**
 * @file ThermoAnalyzer.hpp
 * @brief Thermodynamic time-series statistics, MSER equilibration detection,
 *        and Flyvbjerg-Petersen block averaging.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "results/CalculationResult.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace correlation::analysis::thermo {

/**
 * @brief Summary statistics and block-averaging error analysis for one thermodynamic column.
 */
struct ThermoColumnStats {
  std::string name;                  ///< Column name (e.g. "Temp", "Press", "TotEng").
  size_t total_samples{0};           ///< Total number of samples in the input series.
  size_t equilibration_index{0};     ///< Index where production region starts.
  size_t production_samples{0};      ///< Number of samples used in statistics.
  double mean{0.0};                  ///< Sample mean over production region.
  double std_dev{0.0};               ///< Unbiased sample standard deviation.
  double sem_naive{0.0};             ///< Naive uncorrelated standard error: std_dev / sqrt(N).
  double sem_blocked{0.0};           ///< Flyvbjerg-Petersen plateau standard error estimate.
  double statistical_inefficiency{1.0}; ///< Estimated g = (sem_blocked / sem_naive)^2 >= 1.
  double min_value{0.0};             ///< Minimum value in production region.
  double max_value{0.0};             ///< Maximum value in production region.
  std::vector<size_t> block_sizes;   ///< Block sizes (1, 2, 4, ...) evaluated.
  std::vector<double> block_errors;  ///< Standard error of block means at each block size.
};

/**
 * @brief Stateless analyzer for MD thermodynamic trajectories (LAMMPS log / CASTEP .md).
 */
class ThermoAnalyzer {
public:
  /**
   * @brief Detects the end of the initial burn-in transient using the Marginal Standard
   *        Error Rule (MSER, White 1997).
   * @param[in] series Time-ordered scalar observations.
   * @param[in] max_discard_fraction Maximum fraction of samples allowed to be discarded (default 0.75).
   * @return Starting index of the equilibrated production region.
   */
  [[nodiscard]] static size_t detectEquilibration(std::span<const double> series,
                                                  double max_discard_fraction = 0.75);

  /**
   * @brief Computes Flyvbjerg-Petersen iterative block-averaging statistics on a 1D series.
   * @param[in] series Equilibrated scalar time series (length >= 2).
   * @param[in] name Optional label for the series.
   * @return ThermoColumnStats or an error string if the series has fewer than 2 samples.
   */
  [[nodiscard]] static std::expected<ThermoColumnStats, std::string>
  analyzeColumn(std::span<const double> series, std::string name = {},
                bool auto_equilibrate = false);

  /**
   * @brief Analyzes all columns of a parsed results::ThermoSeries.
   * @param[in] thermo Tabular thermo run from LammpsLogParser or CASTEP .md.
   * @param[in] auto_equilibrate If true, applies MSER equilibration detection per column.
   * @return Vector of ThermoColumnStats in column order, or an error string if empty.
   */
  [[nodiscard]] static std::expected<std::vector<ThermoColumnStats>, std::string>
  analyzeSeries(const results::ThermoSeries &thermo, bool auto_equilibrate = true);
};

} // namespace correlation::analysis::thermo
