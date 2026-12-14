/**
 * @file TargetCurveLoader.hpp
 * @brief Utilities for loading and resampling RMC target curves from Histograms or CSV/XY files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "inverse/InverseError.hpp"
#include "inverse/observables/IObservable.hpp"

#include <expected>
#include <filesystem>
#include <span>
#include <string>
#include <vector>

namespace correlation::inverse {

/**
 * @brief Converts a Correlation analysis::Histogram into one or more RMC TargetCurve objects.
 *
 * @param histogram Source Histogram (e.g. from RDFCalculator or PADCalculator).
 * @param selected_labels Optional list of partial keys to extract (empty => all partials in map).
 * @param weight Uniform chi^2 weight assigned to each extracted curve.
 * @param prefer_smoothed When true, uses histogram.smoothed_partials if available (falls back to
 *        raw partials otherwise).
 * @return Vector of TargetCurve on success, or InverseError if histogram is empty or key missing.
 */
[[nodiscard]] std::expected<std::vector<TargetCurve>, InverseError>
loadTargetsFromHistogram(const analysis::Histogram &histogram,
                         std::span<const std::string> selected_labels = {}, double weight = 1.0,
                         bool prefer_smoothed = false);

/**
 * @brief Loads a 2-column (x, y) or 3-column (x, y, sigma) CSV or whitespace-delimited curve.
 *
 * Skips blank lines, '#' comment lines, and non-numeric header rows automatically.
 */
[[nodiscard]] std::expected<TargetCurve, InverseError>
loadTargetFromFile(const std::filesystem::path &file_path, const std::string &label = "Total",
                   double weight = 1.0);

/**
 * @brief Linearly resamples a TargetCurve onto @p target_bins (sorted ascending).
 */
[[nodiscard]] std::expected<TargetCurve, InverseError>
resampleTargetCurve(const TargetCurve &curve, std::span<const double> target_bins);

} // namespace correlation::inverse
