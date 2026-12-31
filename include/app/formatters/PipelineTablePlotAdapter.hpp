/**
 * @file PipelineTablePlotAdapter.hpp
 * @brief Converts pipeline::DataTable outputs (Histogram, SpatialBinning, TimeSeries, Voronoi,
 *        Cluster Analysis) into analysis::Histogram objects for unified 2D plotting and export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "pipeline/PipelineState.hpp"

#include <expected>
#include <string>
#include <string_view>

namespace correlation::app {

/**
 * @class PipelineTablePlotAdapter
 * @brief Stateless converter from pipeline::DataTable to analysis::Histogram.
 */
class PipelineTablePlotAdapter {
public:
  /**
   * @brief Adapts a pipeline::DataTable into an analysis::Histogram.
   *        Uses the first column as x-axis bins and all remaining columns as y-series partials.
   */
  [[nodiscard]] static std::expected<analysis::Histogram, std::string>
  fromDataTable(const pipeline::DataTable &table, std::string_view file_suffix = "pipeline_table");
};

} // namespace correlation::app
