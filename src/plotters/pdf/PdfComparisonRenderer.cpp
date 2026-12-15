/**
 * @file PdfComparisonRenderer.cpp
 * @brief Multi-dataset comparison PDF rendering implementation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/DistributionFunctions.hpp"
#include "math/Precision.hpp"
#include "plotters/PdfPlotter.hpp"
#include "plotters/PlotTypes.hpp"
#include "plotters/SvgPlotter.hpp"
#include "plotters/pdf/PdfInternalHelpers.hpp"
#include "plotters/pdfgen.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <map>
#include <ranges>
#include <string>
#include <utility>
#include <vector>

namespace correlation::plotters {

using namespace pdf_detail;

namespace {

struct PdfComparisonRenderer {
  const std::vector<LabeledHistogram> *datasets;
  const std::string *query_key;
  const PlotConfig *config;
  pdf_doc *pdf;
  struct pdf_object *page;

  real_t canvas_width = static_cast<real_t>(0.0);
  real_t canvas_height = static_cast<real_t>(0.0);
  real_t px0 = static_cast<real_t>(0.0);
  real_t px1 = static_cast<real_t>(0.0);
  real_t py0 = static_cast<real_t>(0.0);
  real_t py1 = static_cast<real_t>(0.0);

  uint32_t bg_col = 0;
  uint32_t axis_col = 0;
  uint32_t grid_col = 0;
  uint32_t text_col = 0;

  real_t raw_x_min = static_cast<real_t>(1e30);
  real_t raw_x_max = static_cast<real_t>(-1e30);
  real_t raw_y_min = static_cast<real_t>(0.0);
  real_t raw_y_max = static_cast<real_t>(-1e30);

  detail::NiceScale xScale;
  detail::NiceScale yScale;
  std::vector<std::pair<std::string, uint32_t>> legend_items;

  PdfComparisonRenderer(const std::vector<LabeledHistogram> &datasets_ref, const std::string &key,
                        const PlotConfig &cfg, pdf_doc *pdf_doc_ptr, struct pdf_object *pdf_page)
      : datasets(&datasets_ref), query_key(&key), config(&cfg), pdf(pdf_doc_ptr), page(pdf_page),
        canvas_width(cfg.effectiveWidth()), canvas_height(cfg.effectiveHeight()),
        px0(static_cast<real_t>(100.0)), px1(cfg.effectiveWidth() - static_cast<real_t>(40.0)),
        py0(static_cast<real_t>(50.0)), py1(cfg.effectiveHeight() - static_cast<real_t>(90.0)),
        bg_col(parseHexColor(cfg.bgColor())), axis_col(parseHexColor(cfg.axisColor())),
        grid_col(parseHexColor(cfg.gridColor())), text_col(parseHexColor(cfg.textColor())) {}

  [[nodiscard]] real_t toPdfY(real_t y_svg) const { return canvas_height - y_svg; }

  bool prepareData() {
    for (const auto &dataset : *datasets) {
      const auto &partials = dataset.hist->smoothed_partials.empty()
                                 ? dataset.hist->partials
                                 : dataset.hist->smoothed_partials;
      auto const iterator = partials.find(*query_key);
      if (iterator == partials.end()) {
        continue;
      }
      const auto &x_values = dataset.hist->bins;
      const auto &y_values = iterator->second;
      if (!x_values.empty()) {
        raw_x_min = std::min(raw_x_min, x_values.front());
        raw_x_max = std::max(raw_x_max, x_values.back());
      }
      for (real_t const y_value : y_values) {
        raw_y_max = std::max(raw_y_max, y_value);
        raw_y_min = std::min(raw_y_min, y_value);
      }
    }

    if (raw_x_max <= raw_x_min || raw_y_max <= raw_y_min) {
      return false;
    }

    real_t const y_padding = (raw_y_max - raw_y_min) * static_cast<real_t>(0.05);
    raw_y_max += y_padding;

    xScale = detail::NiceScale(
        detail::DataRange{
            .min = raw_x_min,
            .max = raw_x_max,
        },
        11);
    yScale = detail::NiceScale(
        detail::DataRange{
            .min = raw_y_min,
            .max = raw_y_max,
        },
        8);
    detail::collapseWideYTicksToMinMax(yScale, config->manual_ticks, config->y_log_scale);
    return true;
  }

  void drawGridAndTicks() const {
    for (real_t const y_val : yScale.ticks) {
      real_t const spy = detail::mapValue(y_val, yScale.min, yScale.max, py1, py0);
      real_t const pdf_y = toPdfY(spy);
      if (config->show_grid) {
        pdf_add_line(pdf, page, static_cast<float>(px0), static_cast<float>(pdf_y),
                     static_cast<float>(px1), static_cast<float>(pdf_y), 0.8F, grid_col);
      }
      pdf_add_line(pdf, page, static_cast<float>(px0 - static_cast<real_t>(8.0)),
                   static_cast<float>(pdf_y), static_cast<float>(px0), static_cast<float>(pdf_y),
                   1.5F, axis_col);
      drawPdfText(pdf, page, fmtScientificPdf(y_val),
                  {
                      .x = px0 - static_cast<real_t>(15.0),
                      .y = pdf_y - static_cast<real_t>(5.0) * config->font_scale,
                  },
                  static_cast<real_t>(20.0) * config->font_scale, TextAnchor::End, text_col);
    }

    for (real_t const x_val : xScale.ticks) {
      real_t const spx = detail::mapValue(x_val, xScale.min, xScale.max, px0, px1);
      real_t const pdf_y = toPdfY(py1);
      if (config->show_grid) {
        pdf_add_line(pdf, page, static_cast<float>(spx), static_cast<float>(toPdfY(py0)),
                     static_cast<float>(spx), static_cast<float>(pdf_y), 0.8F, grid_col);
      }
      pdf_add_line(pdf, page, static_cast<float>(spx),
                   static_cast<float>(pdf_y - static_cast<real_t>(8.0)), static_cast<float>(spx),
                   static_cast<float>(pdf_y), 1.5F, axis_col);
      drawPdfText(pdf, page, fmtScientificPdf(x_val),
                  {.x = spx, .y = pdf_y - static_cast<real_t>(25.0) * config->font_scale},
                  static_cast<real_t>(20.0) * config->font_scale, TextAnchor::Middle, text_col);
    }

    pdf_add_rectangle(pdf, page, static_cast<float>(px0), static_cast<float>(toPdfY(py1)),
                      static_cast<float>(px1 - px0), static_cast<float>(py1 - py0), 1.5F, axis_col);
  }

  void drawAreaFills() const {
    if (config->fill_area) {
      std::size_t fill_ci = 0;
      for (const auto &dataset : *datasets) {
        const auto &partials = dataset.hist->smoothed_partials.empty()
                                   ? dataset.hist->partials
                                   : dataset.hist->smoothed_partials;
        auto const iterator = partials.find(*query_key);
        if (iterator != partials.end()) {
          const auto &x_values = dataset.hist->bins;
          const auto &y_values = iterator->second;
          uint32_t const col = parseHexColor(detail::color(fill_ci, config->palette));
          uint32_t const shade_col = blendColor(
              {
                  .fg = col,
                  .bg = bg_col,
              },
              static_cast<real_t>(0.20));
          std::size_t const n_points = std::min(x_values.size(), y_values.size());
          if (n_points > 1) {
            std::vector<float> x_coords;
            std::vector<float> y_coords;
            x_coords.reserve(n_points + 2);
            y_coords.reserve(n_points + 2);

            real_t const sx_start = detail::mapValue(x_values[0], xScale.min, xScale.max, px0, px1);
            x_coords.push_back(static_cast<float>(sx_start));
            y_coords.push_back(static_cast<float>(toPdfY(py1)));

            for (std::size_t i = 0; i < n_points; ++i) {
              real_t const sp_x = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
              real_t const sp_y = detail::mapValue(y_values[i], yScale.min, yScale.max, py1, py0);
              real_t const sp_y_clamped = std::min(sp_y, py1);

              x_coords.push_back(static_cast<float>(sp_x));
              y_coords.push_back(static_cast<float>(toPdfY(sp_y_clamped)));
            }

            real_t const sx_end =
                detail::mapValue(x_values[n_points - 1], xScale.min, xScale.max, px0, px1);
            x_coords.push_back(static_cast<float>(sx_end));
            y_coords.push_back(static_cast<float>(toPdfY(py1)));

            pdf_add_filled_polygon(pdf, page, x_coords.data(), y_coords.data(),
                                   static_cast<int>(x_coords.size()), 0.0F, shade_col);
          }
        }
        fill_ci++;
      }
    }
  }

  void drawPolylines() {
    std::size_t color_idx = 0;
    for (const auto &dataset : *datasets) {
      const auto &partials = dataset.hist->smoothed_partials.empty()
                                 ? dataset.hist->partials
                                 : dataset.hist->smoothed_partials;
      auto const partial_iter = partials.find(*query_key);
      if (partial_iter == partials.end()) {
        continue;
      }

      const auto &x_values = dataset.hist->bins;
      const auto &y_values = partial_iter->second;
      uint32_t const col = parseHexColor(detail::color(color_idx++, config->palette));
      legend_items.emplace_back(dataset.label, col);

      std::size_t const n_points = std::min(x_values.size(), y_values.size());
      for (size_t i = 1; i < n_points; ++i) {
        real_t const x_1 = detail::mapValue(x_values[i - 1], xScale.min, xScale.max, px0, px1);
        real_t const y_1 = detail::mapValue(y_values[i - 1], yScale.min, yScale.max, py1, py0);
        real_t const x_2 = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
        real_t const y_2 = detail::mapValue(y_values[i], yScale.min, yScale.max, py1, py0);

        pdf_add_line(pdf, page, static_cast<float>(x_1), static_cast<float>(toPdfY(y_1)),
                     static_cast<float>(x_2), static_cast<float>(toPdfY(y_2)),
                     static_cast<float>(config->line_width), col);
      }
    }
  }

  void drawMarkers() const {
    if (config->show_markers) {
      std::size_t marker_color_idx = 0;
      for (const auto &dataset : *datasets) {
        const auto &partials = dataset.hist->smoothed_partials.empty()
                                   ? dataset.hist->partials
                                   : dataset.hist->smoothed_partials;
        auto const partial_iter = partials.find(*query_key);
        if (partial_iter != partials.end()) {
          const auto &x_values = dataset.hist->bins;
          const auto &y_values = partial_iter->second;
          uint32_t const col = parseHexColor(detail::color(marker_color_idx++, config->palette));
          std::size_t const n_points = std::min(x_values.size(), y_values.size());
          for (std::size_t i = 0; i < n_points; ++i) {
            real_t const sp_x = detail::mapValue(x_values[i], xScale.min, xScale.max, px0, px1);
            real_t const sp_y = detail::mapValue(y_values[i], yScale.min, yScale.max, py1, py0);
            pdf_add_circle(pdf, page, static_cast<float>(sp_x), static_cast<float>(toPdfY(sp_y)),
                           static_cast<float>(config->marker_size), 0.0F, col, col);
          }
        } else {
          marker_color_idx++;
        }
      }
    }
  }

  void drawLegend() const {
    if (config->show_legend) {
      real_t const legend_x = px1 - static_cast<real_t>(15.0);
      real_t legend_y = py0 + static_cast<real_t>(25.0);
      for (const auto &[label, col] : std::views::reverse(legend_items)) {
        real_t const pdf_y = toPdfY(legend_y);
        pdf_add_line(pdf, page, static_cast<float>(legend_x - static_cast<real_t>(40.0)),
                     static_cast<float>(pdf_y),
                     static_cast<float>(legend_x - static_cast<real_t>(10.0)),
                     static_cast<float>(pdf_y), 4.0F, col);
        drawPdfText(pdf, page, label,
                    {
                        .x = legend_x - static_cast<real_t>(45.0),
                        .y = pdf_y - static_cast<real_t>(5.0) * config->font_scale,
                    },
                    static_cast<real_t>(18.0) * config->font_scale, TextAnchor::End, text_col);
        legend_y += static_cast<real_t>(28.0);
      }
    }
  }

  void drawTitlesAndLabels() const {
    const auto &ref = *datasets->front().hist;
    std::string const title_txt = *query_key + " Comparison";
    std::string x_label = ref.x_label.empty() ? "x" : ref.x_label;
    std::string y_label = ref.y_label.empty() ? "y" : ref.y_label;

    if (!ref.x_unit.empty()) {
      x_label += " (" + ref.x_unit + ")";
    }
    if (!ref.y_unit.empty() && ref.y_unit != y_label) {
      std::string y_unit = ref.y_unit;
      if (y_unit == "Å^-1") {
        y_unit = "Å⁻¹";
      }
      y_label += " (" + y_unit + ")";
    }

    drawPdfText(
        pdf, page, title_txt,
        {.x = canvas_width / static_cast<real_t>(2.0), .y = toPdfY(static_cast<real_t>(30.0))},
        static_cast<real_t>(24.0) * config->font_scale, TextAnchor::Middle, text_col);
    drawPdfText(
        pdf, page, x_label,
        {.x = (px0 + px1) / static_cast<real_t>(2.0), .y = toPdfY(py1 + static_cast<real_t>(75.0))},
        static_cast<real_t>(28.0) * config->font_scale, TextAnchor::Middle, text_col);
    drawPdfText(
        pdf, page, y_label,
        {.x = static_cast<real_t>(40.0), .y = toPdfY((py0 + py1) / static_cast<real_t>(2.0))},
        static_cast<real_t>(28.0) * config->font_scale, TextAnchor::Middle, text_col,
        PI / static_cast<real_t>(2.0));
  }
};

} // namespace

void renderComparisonPdf(const std::vector<LabeledHistogram> &datasets,
                         const ComparisonQuery &query, const PlotConfig &config) {
  if (datasets.empty()) {
    return;
  }

  real_t const canvas_width = config.effectiveWidth();
  real_t const canvas_height = config.effectiveHeight();

  pdf_info const info = {};
  pdf_doc *pdf =
      pdf_create(static_cast<float>(canvas_width), static_cast<float>(canvas_height), &info);
  struct pdf_object *page = pdf_append_page(pdf);

  uint32_t const bg_col = parseHexColor(config.bgColor());
  uint32_t const text_col = parseHexColor(config.textColor());

  // Background
  pdf_add_filled_rectangle(pdf, page, 0.0F, 0.0F, static_cast<float>(canvas_width),
                           static_cast<float>(canvas_height), 0.0F, bg_col, PDF_TRANSPARENT_COLOR);

  pdf_set_font(pdf, "Helvetica");

  const auto to_pdf_y = [&](real_t y_svg) { return canvas_height - y_svg; };

  PdfComparisonRenderer renderer(datasets, query.key, config, pdf, page);
  if (renderer.prepareData()) {
    renderer.drawGridAndTicks();
    renderer.drawAreaFills();
    renderer.drawPolylines();
    renderer.drawMarkers();
    renderer.drawLegend();
    renderer.drawTitlesAndLabels();
  } else {
    drawPdfText(pdf, page, "No comparison data",
                {
                    .x = canvas_width / static_cast<real_t>(2.0),
                    .y = to_pdf_y(canvas_height / static_cast<real_t>(2.0)),
                },
                static_cast<real_t>(24.0) * config.font_scale, TextAnchor::Middle, text_col);
  }

  pdf_save(pdf, query.filepath.c_str());
  pdf_destroy(pdf);
}

} // namespace correlation::plotters
