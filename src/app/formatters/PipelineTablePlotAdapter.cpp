/**
 * @file PipelineTablePlotAdapter.cpp
 * @brief Implementation of PipelineTablePlotAdapter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/formatters/PipelineTablePlotAdapter.hpp"

#include <string>
#include <vector>

namespace correlation::app {

std::expected<analysis::Histogram, std::string>
PipelineTablePlotAdapter::fromDataTable(const pipeline::DataTable &table,
                                        std::string_view file_suffix) {
  if (table.column_names.size() < 2U || table.rowCount() == 0U) {
    return std::unexpected(
        "PipelineTablePlotAdapter: DataTable requires at least 2 columns and 1 row.");
  }

  const auto x_it = table.columns.find(table.column_names.front());
  if (x_it == table.columns.end() || x_it->second.empty()) {
    return std::unexpected("PipelineTablePlotAdapter: x-axis column missing or empty.");
  }

  analysis::Histogram hist{};
  hist.title = table.title.empty() ? "Pipeline Table" : table.title;
  hist.x_label = table.x_label.empty() ? table.column_names.front() : table.x_label;
  hist.y_label = table.y_label.empty() ? table.column_names[1] : table.y_label;
  hist.file_suffix = std::string(file_suffix);

  const size_t nrows = x_it->second.size();
  hist.bins.reserve(nrows);
  for (const double x : x_it->second) {
    hist.bins.push_back(static_cast<real_t>(x));
  }

  for (size_t col_idx = 1U; col_idx < table.column_names.size(); ++col_idx) {
    const std::string &col_name = table.column_names[col_idx];
    const auto y_it = table.columns.find(col_name);
    if (y_it == table.columns.end() || y_it->second.size() != nrows) {
      continue;
    }
    std::vector<real_t> vals;
    vals.reserve(nrows);
    for (const double y : y_it->second) {
      vals.push_back(static_cast<real_t>(y));
    }
    hist.partials[col_name] = std::move(vals);
  }

  if (hist.partials.empty()) {
    return std::unexpected("PipelineTablePlotAdapter: no valid y-series columns matched x length.");
  }
  return hist;
}

} // namespace correlation::app
