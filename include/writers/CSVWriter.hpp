/**
 * @file CSVWriter.hpp
 * @brief Writer for CSV tabular output format.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "BaseWriter.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "core/Cell.hpp"

#include <string>
#include <vector>

namespace correlation::writers {

/**
 * @class CSVWriter
 * @brief Manages the writing of distribution function data to CSV files.
 *
 * This class takes a DistributionFunctions object and provides methods to
 * write the calculated histograms (both raw and smoothed) to disk in a
 * well-formatted, data-driven way.
 */
class CSVWriter : public BaseWriter {
public:
  CSVWriter() = default;

  std::string getName() const override { return "CSV"; }
  std::vector<std::string> getExtensions() const override { return {".csv"}; }

  void write(const std::string &base_path,
             const correlation::analysis::DistributionFunctions &dists,
             bool smoothing) const override {
    writeAllCSVs(base_path, dists, smoothing);
  }

  /**
   * @brief Writes all available histograms to appropriately named CSV files.
   *
   * For each histogram in the DistributionFunctions object (e.g., "g(r)"),
   * this method will create a corresponding CSV file (e.g., "base_path_g.csv").
   *
   * @param base_path The base name for the output files (e.g.,
   * "output/my_sample").
   * @param dists The DistributionFunctions object containing the data.
   * @param write_smoothed If true, also writes smoothed data to separate files
   * (e.g., "base_path_g_smoothed.csv").
   */
  static void writeAllCSVs(const std::string &base_path,
                           const correlation::analysis::DistributionFunctions &dists,
                           bool write_smoothed = false);

  /**
   * @brief Writes a single histogram and its smoothed companion to an output stream (CSV format).
   * @param out_stream Output stream.
   * @param hist The Histogram data structure.
   * @param raw_companion Optional raw companion histogram.
   */
  static void
  writeHistogramToStream(std::ostream &out_stream, const correlation::analysis::Histogram &hist,
                         const correlation::analysis::Histogram *raw_companion = nullptr);

  /**
   * @brief Writes per-atom coordinates and all PropertyTable columns of a Cell to a CSV stream.
   * @param[in,out] out_stream Destination output stream.
   * @param[in] cell Simulation cell containing atoms and optional PropertyTable columns.
   */
  static void writePropertiesToStream(std::ostream &out_stream,
                                      const correlation::core::Cell &cell);

  /**
   * @brief Writes per-atom coordinates and all PropertyTable columns of a Cell to a CSV file.
   * @param[in] filename Destination CSV file path.
   * @param[in] cell Simulation cell containing atoms and optional PropertyTable columns.
   */
  static void writePropertiesToCSV(const std::string &filename,
                                   const correlation::core::Cell &cell);

private:
  /**
   * @brief The core implementation for writing a single histogram
   * and it's smoothed histograms to a single CSV file.
   * @param filename The full path of the file to write.
   * @param hist The Histogram data structure to write.
   * @param raw_companion Optional pointer to a raw-count companion histogram
   *        (e.g. PAD_raw for PAD). When non-null, its partials are prepended
   *        as `{key}_raw` columns before the normalized data.
   */
  static void writeHistogramToCSV(const std::string &filename,
                                  const correlation::analysis::Histogram &hist,
                                  const correlation::analysis::Histogram *raw_companion = nullptr);
};

} // namespace correlation::writers
