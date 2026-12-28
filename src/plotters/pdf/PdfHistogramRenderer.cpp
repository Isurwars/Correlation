/**
 * @file PdfHistogramRenderer.cpp
 * @brief Single-histogram PDF rendering implementation.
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
#include <pdfgen.h>

#include <algorithm>
#include <cmath>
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

struct PdfHistogramRenderer {
  const correlation::analysis::Histogram *hist;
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

  real_t min_x = static_cast<real_t>(0.0);
  real_t max_x = static_cast<real_t>(0.0);
  real_t min_y = static_cast<real_t>(0.0);
  real_t max_y = static_cast<real_t>(0.0);

  detail::NiceScale xScale;
  detail::NiceScale yScale;
  std::map<std::string, std::vector<real_t>> partials;
  std::map<std::string, std::vector<real_t>> lower_bands;
  std::map<std::string, std::vector<real_t>> upper_bands;

  PdfHistogramRenderer(const correlation::analysis::Histogram &histogram, const PlotConfig &cfg,
                       pdf_doc *pdf_doc_ptr, struct pdf_object *pdf_page)
      : hist(&histogram), config(&cfg), pdf(pdf_doc_ptr), page(pdf_page),
        canvas_width(cfg.effectiveWidth()), canvas_height(cfg.effectiveHeight()),
        px0(static_cast<real_t>(100.0)), px1(cfg.effectiveWidth() - static_cast<real_t>(40.0)),
        py0(static_cast<real_t>(50.0)), py1(cfg.effectiveHeight() - static_cast<real_t>(90.0)),
        bg_col(parseHexColor(cfg.bgColor())), axis_col(parseHexColor(cfg.axisColor())),
        grid_col(parseHexColor(cfg.gridColor())), text_col(parseHexColor(cfg.textColor())) {}

  [[nodiscard]] real_t toPdfY(real_t y_svg) const { return canvas_height - y_svg; }

  void populateStdDevs() {
    const bool use_smoothed = !hist->smoothed_partials.empty();
    const auto &p_low_map = (use_smoothed && !hist->smoothed_percentiles_low.empty())
                                ? hist->smoothed_percentiles_low
                                : hist->percentiles_low;
    const auto &p_high_map = (use_smoothed && !hist->smoothed_percentiles_high.empty())
                                 ? hist->smoothed_percentiles_high
                                 : hist->percentiles_high;
    const auto &var_map = (use_smoothed && !hist->smoothed_variances.empty())
                              ? hist->smoothed_variances
                              : hist->variances;

    lower_bands.clear();
    upper_bands.clear();
    for (const auto &[key, vals] : partials) {
      const auto low_it = p_low_map.find(key);
      const auto high_it = p_high_map.find(key);
      if (low_it != p_low_map.end() && high_it != p_high_map.end() && !low_it->second.empty() &&
          !high_it->second.empty()) {
        lower_bands.emplace(key, low_it->second);
        upper_bands.emplace(key, high_it->second);
        continue;
      }
      const auto var_it = var_map.find(key);
      if (var_it == var_map.end()) {
        continue;
      }
      const bool non_negative =
          std::ranges::all_of(vals, [](real_t val) { return val >= static_cast<real_t>(0.0); });
      const std::size_t count = std::min(vals.size(), var_it->second.size());
      std::vector<real_t> lo_vec(count);
      std::vector<real_t> hi_vec(count);
      for (std::size_t i = 0; i < count; ++i) {
        const real_t sig = std::sqrt(std::max(static_cast<real_t>(0.0), var_it->second[i]));
        const real_t lower = vals[i] - sig;
        lo_vec[i] = non_negative ? std::max(static_cast<real_t>(0.0), lower) : lower;
        hi_vec[i] = vals[i] + sig;
      }
      lower_bands.emplace(key, std::move(lo_vec));
      upper_bands.emplace(key, std::move(hi_vec));
    }
  }

  void computeYBounds() {
    const bool has_ensemble_mean = partials.contains("Ensemble Mean");
    for (const auto &[key, vals] : partials) {
      if (has_ensemble_mean && (key.starts_with("Frame ") || key == "Frame" || key == "RMC")) {
        continue;
      }
      const auto lo_it = config->show_variance_band ? lower_bands.find(key) : lower_bands.end();
      const auto hi_it = config->show_variance_band ? upper_bands.find(key) : upper_bands.end();
      const auto *lo_vec = (lo_it != lower_bands.end()) ? &lo_it->second : nullptr;
      const auto *hi_vec = (hi_it != upper_bands.end()) ? &hi_it->second : nullptr;
      for (std::size_t i = 0; i < vals.size(); ++i) {
        const real_t val = vals[i];
        const real_t upper =
            (hi_vec != nullptr && i < hi_vec->size()) ? std::max(val, (*hi_vec)[i]) : val;
        const real_t lower =
            (lo_vec != nullptr && i < lo_vec->size()) ? std::min(val, (*lo_vec)[i]) : val;
        max_y = std::max(max_y, upper);
        min_y = std::min(min_y, lower);
      }
    }
  }

  bool prepareData() {
    min_x = hist->bins.front();
    max_x = hist->bins.back();
    min_y = static_cast<real_t>(0.0);
    max_y = static_cast<real_t>(0.0);

    partials = hist->smoothed_partials.empty() ? hist->partials : hist->smoothed_partials;
    if (partials.contains("Total")) {
      std::size_t non_total_count = 0;
      for (const auto &[key, vals] : partials) {
        if (key != "Total" && !key.starts_with("Frequency_")) {
          ++non_total_count;
        }
      }
      if (non_total_count == 1) {
        std::erase_if(partials, [](const auto &item) {
          return item.first != "Total" && !item.first.starts_with("Frequency_");
        });
      }
    }

    populateStdDevs();
    computeYBounds();

    const bool is_vdos =
        hist->file_suffix == "_VDOS" || hist->title == "Vibrational Density of States";
    if (is_vdos) {
      min_y = static_cast<real_t>(0.0);
    }

    if (max_y == min_y) {
      max_y += static_cast<real_t>(1.0);
    }
    if (max_x == min_x) {
      max_x += static_cast<real_t>(1.0);
    }

    real_t const y_padding = (max_y - min_y) * static_cast<real_t>(0.05);
    max_y += y_padding;

    xScale = detail::NiceScale(
        detail::DataRange{
            .min = min_x,
            .max = max_x,
        },
        11);
    yScale = detail::NiceScale(
        detail::DataRange{
            .min = min_y,
            .max = max_y,
        },
        8);
    if (is_vdos) {
      yScale.min = static_cast<real_t>(0.0);
      yScale.ticks = {yScale.min, yScale.max};
    }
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

  void drawEmphasisLines() const {
    std::vector<real_t> emphasis_values;
    std::string const title_str = hist->title;
    if (title_str.contains("g(r)")) {
      emphasis_values.push_back(static_cast<real_t>(1.0));
    } else if (title_str.contains("G(r)")) {
      emphasis_values.push_back(static_cast<real_t>(0.0));
    } else if (title_str.contains("S(Q)") || title_str.contains("S(q)")) {
      emphasis_values.push_back(static_cast<real_t>(0.0));
      emphasis_values.push_back(static_cast<real_t>(1.0));
    }

    for (real_t const focus_y : emphasis_values) {
      if (focus_y >= yScale.min && focus_y <= yScale.max) {
        real_t const spy = detail::mapValue(focus_y, yScale.min, yScale.max, py1, py0);
        real_t const pdf_y = toPdfY(spy);
        pdf_add_line(pdf, page, static_cast<float>(px0), static_cast<float>(pdf_y),
                     static_cast<float>(px1), static_cast<float>(pdf_y), 1.8F, axis_col);
      }
    }
  }

  void drawVarianceBands() const {
    if (!config->show_variance_band || lower_bands.empty() || upper_bands.empty()) {
      return;
    }
    std::size_t band_ci = 0;
    for (const auto &[key, vals] : partials) {
      uint32_t const col = parseHexColor(detail::color(band_ci++, config->palette));
      const auto lo_it = lower_bands.find(key);
      const auto hi_it = upper_bands.find(key);
      if (lo_it == lower_bands.end() || hi_it == upper_bands.end()) {
        continue;
      }
      const std::size_t num_points =
          std::min({hist->bins.size(), lo_it->second.size(), hi_it->second.size()});
      if (num_points <= 1) {
        continue;
      }
      uint32_t const shade_col = blendColor(
          {
              .fg = col,
              .bg = bg_col,
          },
          static_cast<real_t>(0.22));
      std::vector<float> x_coords;
      std::vector<float> y_coords;
      x_coords.reserve(num_points * 2);
      y_coords.reserve(num_points * 2);

      for (std::size_t i = 0; i < num_points; ++i) {
        const real_t screen_x = detail::mapValue(hist->bins[i], xScale.min, xScale.max, px0, px1);
        const real_t upper_y = std::clamp(
            detail::mapValue(hi_it->second[i], yScale.min, yScale.max, py1, py0), py0, py1);
        x_coords.push_back(static_cast<float>(screen_x));
        y_coords.push_back(static_cast<float>(toPdfY(upper_y)));
      }
      for (std::size_t idx = num_points; idx > 0; --idx) {
        const std::size_t pt_idx = idx - 1;
        const real_t screen_x =
            detail::mapValue(hist->bins[pt_idx], xScale.min, xScale.max, px0, px1);
        const real_t lower_y = std::clamp(
            detail::mapValue(lo_it->second[pt_idx], yScale.min, yScale.max, py1, py0), py0, py1);
        x_coords.push_back(static_cast<float>(screen_x));
        y_coords.push_back(static_cast<float>(toPdfY(lower_y)));
      }
      pdf_add_filled_polygon(pdf, page, x_coords.data(), y_coords.data(),
                             static_cast<int>(x_coords.size()), 0.0F, shade_col);
    }
  }

  void drawAreaFills() const {
    if (config->fill_area) {
      std::size_t fill_ci = 0;
      for (const auto &[key, vals] : partials) {
        uint32_t const col = parseHexColor(detail::color(fill_ci++, config->palette));
        uint32_t const shade_col = blendColor(
            {
                .fg = col,
                .bg = bg_col,
            },
            static_cast<real_t>(0.20));
        std::size_t const num_points = std::min(hist->bins.size(), vals.size());
        if (num_points > 1) {
          std::vector<float> x_coords;
          std::vector<float> y_coords;
          x_coords.reserve(num_points + 2);
          y_coords.reserve(num_points + 2);

          real_t const sx_start =
              detail::mapValue(hist->bins.front(), xScale.min, xScale.max, px0, px1);
          x_coords.push_back(static_cast<float>(sx_start));
          y_coords.push_back(static_cast<float>(toPdfY(py1)));

          for (std::size_t i = 0; i < num_points; ++i) {
            real_t const screen_x =
                detail::mapValue(hist->bins[i], xScale.min, xScale.max, px0, px1);
            real_t const screen_y = detail::mapValue(vals[i], yScale.min, yScale.max, py1, py0);
            real_t const sy_clamped = std::min(screen_y, py1);

            x_coords.push_back(static_cast<float>(screen_x));
            y_coords.push_back(static_cast<float>(toPdfY(sy_clamped)));
          }

          real_t const sx_end =
              detail::mapValue(hist->bins[num_points - 1], xScale.min, xScale.max, px0, px1);
          x_coords.push_back(static_cast<float>(sx_end));
          y_coords.push_back(static_cast<float>(toPdfY(py1)));

          pdf_add_filled_polygon(pdf, page, x_coords.data(), y_coords.data(),
                                 static_cast<int>(x_coords.size()), 0.0F, shade_col);
        }
      }
    }
  }

  [[nodiscard]] std::vector<std::pair<std::string, uint32_t>> drawPolylines() const {
    std::vector<std::pair<std::string, uint32_t>> legend_items;
    std::size_t color_idx = 0;
    for (const auto &[key, vals] : partials) {
      uint32_t const col = parseHexColor(detail::color(color_idx++, config->palette));
      legend_items.emplace_back(key, col);

      std::size_t const num_points = std::min(hist->bins.size(), vals.size());
      for (size_t i = 1; i < num_points; ++i) {
        real_t const x_1 = detail::mapValue(hist->bins[i - 1], xScale.min, xScale.max, px0, px1);
        real_t const y_1 = detail::mapValue(vals[i - 1], yScale.min, yScale.max, py1, py0);
        real_t const x_2 = detail::mapValue(hist->bins[i], xScale.min, xScale.max, px0, px1);
        real_t const y_2 = detail::mapValue(vals[i], yScale.min, yScale.max, py1, py0);

        pdf_add_line(pdf, page, static_cast<float>(x_1), static_cast<float>(toPdfY(y_1)),
                     static_cast<float>(x_2), static_cast<float>(toPdfY(y_2)),
                     static_cast<float>(config->line_width), col);
      }
    }
    return legend_items;
  }

  void drawMarkers() const {
    if (config->show_markers) {
      std::size_t marker_ci = 0;
      for (const auto &[key, vals] : partials) {
        uint32_t const col = parseHexColor(detail::color(marker_ci++, config->palette));
        std::size_t const num_points = std::min(hist->bins.size(), vals.size());
        for (std::size_t i = 0; i < num_points; ++i) {
          real_t const screen_x = detail::mapValue(hist->bins[i], xScale.min, xScale.max, px0, px1);
          real_t const screen_y = detail::mapValue(vals[i], yScale.min, yScale.max, py1, py0);
          pdf_add_circle(pdf, page, static_cast<float>(screen_x),
                         static_cast<float>(toPdfY(screen_y)),
                         static_cast<float>(config->marker_size), 0.0F, col, col);
        }
      }
    }
  }

  void drawLegend(const std::vector<std::pair<std::string, uint32_t>> &legend_items) const {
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
    std::string const title_txt = hist->title.empty() ? "Histogram" : hist->title;
    std::string x_label = hist->x_label.empty() ? "x" : hist->x_label;
    std::string y_label = hist->y_label.empty() ? "y" : hist->y_label;

    if (!hist->x_unit.empty()) {
      x_label += " (" + hist->x_unit + ")";
    }
    if (!hist->y_unit.empty() && hist->y_unit != y_label) {
      std::string y_unit = hist->y_unit;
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

void renderHistogramAsPdf(const correlation::analysis::Histogram &hist, const std::string &filepath,
                          const PlotConfig &config) {
  real_t const canvas_width = config.effectiveWidth();
  real_t const canvas_height = config.effectiveHeight();

  // Setup pdfgen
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

  if (hist.bins.empty() || (hist.smoothed_partials.empty() && hist.partials.empty())) {
    drawPdfText(pdf, page, "No data available",
                {
                    .x = canvas_width / static_cast<real_t>(2.0),
                    .y = to_pdf_y(canvas_height / static_cast<real_t>(2.0)),
                },
                static_cast<real_t>(24.0) * config.font_scale, TextAnchor::Middle, text_col);
    pdf_save(pdf, filepath.c_str());
    pdf_destroy(pdf);
    return;
  }

  PdfHistogramRenderer renderer(hist, config, pdf, page);
  if (renderer.prepareData()) {
    renderer.drawGridAndTicks();
    renderer.drawEmphasisLines();
    renderer.drawVarianceBands();
    renderer.drawAreaFills();
    auto const legend_items = renderer.drawPolylines();
    renderer.drawMarkers();
    renderer.drawLegend(legend_items);
    renderer.drawTitlesAndLabels();
  }

  pdf_save(pdf, filepath.c_str());
  pdf_destroy(pdf);
}

} // namespace correlation::plotters
