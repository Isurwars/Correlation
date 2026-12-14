// Correlation - Liquid and Amorphous Solid Analysis Tool
// Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
// SPDX-License-Identifier: AGPL-3.0-only
// Full license: https://github.com/Isurwars/Correlation/blob/main/LICENSE

#include "analysis/DistributionFunctions.hpp"
#include "plotters/SvgPlotter.hpp"

#include <gtest/gtest.h>
#include <string>
#include <vector>

namespace correlation::testing {

using namespace correlation::plotters;
using namespace correlation::analysis;
using correlation::real_t;

TEST(SvgPlotterTests, RendersEmptyHistogramGracefully) {
  Histogram empty_hist;
  empty_hist.title = "Empty Plot";
  empty_hist.x_label = "Distance";
  empty_hist.y_label = "g(r)";

  PlotConfig config;
  config.use_native_text = true;
  std::string const svg = renderHistogramAsSvg(empty_hist, config);
  EXPECT_FALSE(svg.empty());
  EXPECT_NE(svg.find("<svg"), std::string::npos);
  EXPECT_NE(svg.find("<text"), std::string::npos);
  EXPECT_NE(svg.find("No data available"), std::string::npos);
  EXPECT_EQ(svg.find("<polyline"), std::string::npos);
}

TEST(SvgPlotterTests, RendersValidHistogramCorrectly) {
  Histogram hist;
  hist.title = "Radial Distribution Function g(r)";
  hist.x_label = "r";
  hist.y_label = "g";
  hist.x_unit = "A";
  hist.y_unit = "A^-1";

  // 5 bins
  hist.bins = {1.0, 2.0, 3.0, 4.0, 5.0};
  hist.partials["Total"] = {
      static_cast<real_t>(0.1), 0.5, static_cast<real_t>(1.2), static_cast<real_t>(0.8),
      static_cast<real_t>(0.2),
  };
  hist.partials["Si-O"] = {
      0.0,
      static_cast<real_t>(0.3),
      static_cast<real_t>(0.9),
      static_cast<real_t>(0.4),
      static_cast<real_t>(0.1),
  };
  hist.partials["O-O"] = {
      static_cast<real_t>(0.1), static_cast<real_t>(0.4), static_cast<real_t>(0.8), 0.5,
      static_cast<real_t>(0.1),
  };

  // Act
  PlotConfig config;
  config.theme = PlotConfig::Theme::Light;
  config.show_grid = true;
  config.use_native_text = true;
  std::string const svg = renderHistogramAsSvg(hist, config);

  // Assert
  EXPECT_FALSE(svg.empty());
  EXPECT_NE(svg.find("<svg"), std::string::npos);
  EXPECT_NE(svg.find("</svg>"), std::string::npos);

  // Verify labels are in the SVG output
  EXPECT_NE(svg.find("<text"), std::string::npos);
  EXPECT_NE(svg.find("r (A)"), std::string::npos);
  EXPECT_NE(svg.find("g (A^-1)"), std::string::npos);

  // Verify that the structure draws polylines/lines
  EXPECT_NE(svg.find("<polyline"), std::string::npos);
  EXPECT_NE(svg.find("stroke=\"#000000\""), std::string::npos); // Total neutral in light mode
  EXPECT_NE(svg.find("stroke=\"#E69F00\""), std::string::npos); // First partial Orange
}

TEST(SvgPlotterTests, RendersDarkThemeCorrectly) {
  Histogram hist;
  hist.title = "Dark Theme Plot";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {1.0, 2.0, 3.0};

  PlotConfig config;
  config.theme = PlotConfig::Theme::Dark;
  std::string const svg = renderHistogramAsSvg(hist, config);

  // Dark theme bg is #1e1e2e
  EXPECT_NE(svg.find("fill=\"#1e1e2e\""), std::string::npos);
}

TEST(SvgPlotterTests, RendersComparisonOverlayCorrectly) {
  Histogram hist1;
  hist1.title = "Comparison";
  hist1.bins = {1.0, 2.0, 3.0};
  hist1.partials["Total"] = {0.5, 1.0, 1.5};

  Histogram hist2;
  hist2.title = "Comparison";
  hist2.bins = {1.0, 2.0, 3.0};
  hist2.partials["Total"] = {
      static_cast<real_t>(0.6),
      static_cast<real_t>(1.1),
      static_cast<real_t>(1.6),
  };

  const std::vector<LabeledHistogram> datasets = {
      {.label = "Run A", .hist = &hist1},
      {.label = "Run B", .hist = &hist2},
  };

  // Act
  std::string const svg = renderComparisonSvg(datasets, "Total");

  // Assert
  EXPECT_FALSE(svg.empty());
  EXPECT_NE(svg.find("<svg"), std::string::npos);
  EXPECT_NE(svg.find("<polyline"), std::string::npos);
}

TEST(SvgPlotterTests, RendersWithHoverActive) {
  Histogram hist;
  hist.title = "Hover Plot";
  hist.x_label = "r";
  hist.y_label = "g";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {0.5, 1.0, 1.5};

  PlotConfig config;
  config.use_native_text = true;
  HoverInfo hover;
  hover.active = true;
  hover.mouse_x = 200.0;
  hover.mouse_y = 150.0;
  hover.widget_width = 800.0;
  hover.widget_height = 600.0;

  std::string const svg = renderHistogramAsSvg(hist, config, hover);
  EXPECT_FALSE(svg.empty());
  // Should draw the dashed guide line
  EXPECT_NE(svg.find("stroke-dasharray=\"4,4\""), std::string::npos);
  // Should draw a bullet marker circle
  EXPECT_NE(svg.find("<circle"), std::string::npos);
  // Should render tooltip text
  EXPECT_NE(svg.find("<text"), std::string::npos);
}

TEST(SvgPlotterTests, RendersWithHover2DNearestSnapping) {
  Histogram hist;
  hist.title = "Hover Plot 2D";
  hist.x_label = "r";
  hist.y_label = "g";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {10.0, 10.0, 10.0};
  hist.partials["Si-O"] = {1.0, 1.0, 1.0};
  hist.partials["O-O"] = {5.0, 5.0, 5.0};

  PlotConfig config;
  config.use_native_text = true;

  // xScale maps [1.0, 3.0] to [100.0, 1160.0] (x=2.0 -> 630.0)
  // yScale maps [0.0, 10.5] to [810.0, 50.0] (y=1.0 -> 737.6)
  HoverInfo hover;
  hover.active = true;
  hover.mouse_x = 630.0;
  hover.mouse_y = static_cast<real_t>(737.6);
  hover.widget_width = 1200.0;
  hover.widget_height = 900.0;

  std::string const svg = renderHistogramAsSvg(hist, config, hover);
  EXPECT_FALSE(svg.empty());

  // Verify that "Si-O" (y=1.0 -> sy=746.7) is identified and snapped to as nearest curve
  EXPECT_NE(svg.find("y1=\"746.7\""), std::string::npos);
  EXPECT_NE(svg.find("y2=\"746.7\""), std::string::npos);
}

TEST(SvgPlotterTests, RendersShadedCurveCorrectly) {
  Histogram hist;
  hist.title = "Shaded Plot";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {1.0, 2.0, 1.5};

  PlotConfig config;
  config.fill_area = true;
  config.use_native_text = true;

  std::string const svg = renderHistogramAsSvg(hist, config);
  EXPECT_FALSE(svg.empty());

  // Verify that linearGradient and polygon elements are in the SVG output
  EXPECT_NE(svg.find("<linearGradient id=\"area-grad-0\""), std::string::npos);
  EXPECT_NE(svg.find("<polygon fill=\"url(#area-grad-0)\""), std::string::npos);
}

TEST(SvgPlotterTests, RendersContinuousColormapsAndCustomColors) {
  Histogram hist;
  hist.title = "Colormap Test";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {1.0, 2.0, 1.5};
  hist.partials["O-O"] = {0.5, static_cast<real_t>(0.8), 1.0};
  hist.partials["Si-O"] = {
      static_cast<real_t>(0.2),
      static_cast<real_t>(0.4),
      static_cast<real_t>(0.6),
  };

  // Test Magma continuous palette
  PlotConfig magma_config;
  magma_config.palette = PlotConfig::Palette::Magma;
  std::string const magma_svg = renderHistogramAsSvg(hist, magma_config);
  EXPECT_FALSE(magma_svg.empty());
  EXPECT_NE(magma_svg.find("stroke=\"#"), std::string::npos);

  // Test custom curve color override
  const PlotConfig custom_config;
  const std::map<std::string, std::string> custom_colors = {{"Total", "#FF00FF"}};
  std::string const custom_svg =
      renderHistogramAsSvg(hist, custom_config, HoverInfo(), {}, {}, custom_colors);
  EXPECT_NE(custom_svg.find("stroke=\"#FF00FF\""), std::string::npos);
}

TEST(SvgPlotterTests, RendersCustomMarkerSizeCorrectly) {
  Histogram hist;
  hist.title = "Marker Test";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {1.0, 2.0, 1.5};

  PlotConfig config;
  config.show_markers = true;
  config.marker_size = static_cast<real_t>(5.2);

  std::string const svg = renderHistogramAsSvg(hist, config);
  EXPECT_FALSE(svg.empty());
  EXPECT_NE(svg.find("r=\"5.2\""), std::string::npos);
}

TEST(SvgPlotterTests, AppliesManualZoomBoundsAndClipping) {
  Histogram hist;
  hist.title = "Zoom Test";
  hist.bins = {0.0, 1.0, 2.0, 3.0, 4.0, 5.0};
  hist.partials["Total"] = {0.0, 1.0, 2.5, 3.0, 1.5, static_cast<real_t>(0.2)};

  PlotConfig config;
  config.manual_x_min = static_cast<real_t>(1.5);
  config.manual_x_max = static_cast<real_t>(3.5);
  config.manual_y_min = static_cast<real_t>(0.5);
  config.manual_y_max = static_cast<real_t>(2.8);

  std::string const svg = renderHistogramAsSvg(hist, config);
  EXPECT_FALSE(svg.empty());
  EXPECT_NE(svg.find("id=\"plot-area-clip\""), std::string::npos);
  EXPECT_NE(svg.find("clip-path=\"url(#plot-area-clip)\""), std::string::npos);
}

TEST(SvgPlotterTests, RendersReferenceLinesWithLabels) {
  Histogram hist;
  hist.title = "Marker Lines Test";
  hist.bins = {1.0, 2.0, 3.0, 4.0};
  hist.partials["Total"] = {0.5, 1.0, 1.5, 2.0};

  PlotConfig config;
  config.use_native_text = true;
  config.reference_lines.push_back(ReferenceLine{
      .value = 2.5,
      .is_vertical = true,
      .label = "X: 2.500",
      .color_hex = "#0284C7",
  });
  config.reference_lines.push_back(ReferenceLine{
      .value = static_cast<real_t>(1.2),
      .is_vertical = false,
      .label = "Y: 1.200",
      .color_hex = "#E11D48",
  });

  std::string const svg = renderHistogramAsSvg(hist, config);
  EXPECT_FALSE(svg.empty());
  EXPECT_NE(svg.find("stroke=\"#0284C7\""), std::string::npos);
  EXPECT_NE(svg.find("stroke=\"#E11D48\""), std::string::npos);
  EXPECT_NE(svg.find("stroke-dasharray=\"4,4\""), std::string::npos);
  EXPECT_NE(svg.find("X: 2.500"), std::string::npos);
  EXPECT_NE(svg.find("Y: 1.200"), std::string::npos);
}

TEST(SvgPlotterTests, ScreenToDataGeometryTransformsAccurately) {
  PlotConfig config;
  config.width = 1000.0;
  config.height = 600.0;

  const auto geom = detail::getViewportGeometry(config);
  EXPECT_DOUBLE_EQ(geom.kw, 1000.0);
  EXPECT_DOUBLE_EQ(geom.kh, 600.0);
  EXPECT_DOUBLE_EQ(geom.px0, 100.0);
  EXPECT_DOUBLE_EQ(geom.px1, 960.0);
  EXPECT_DOUBLE_EQ(geom.py0, 50.0);
  EXPECT_DOUBLE_EQ(geom.py1, 510.0);

  const detail::NiceScale x_scale(detail::DataRange{.min = 0.0, .max = 10.0}, 10, true);
  const detail::NiceScale y_scale(detail::DataRange{.min = 0.0, .max = 5.0}, 5, true);

  // Screen matches SVG 1:1 when widget is 1000x600
  const auto [data_x, data_y] =
      detail::screenToData(100.0, 510.0, 1000.0, 600.0, config, x_scale, y_scale);
  EXPECT_NEAR(data_x, 0.0, 1e-4);
  EXPECT_NEAR(data_y, 0.0, 1e-4);

  const auto [top_x, top_y] =
      detail::screenToData(960.0, 50.0, 1000.0, 600.0, config, x_scale, y_scale);
  EXPECT_NEAR(top_x, 10.0, 1e-4);
  EXPECT_NEAR(top_y, 5.0, 1e-4);

  // Inversion round-trip tests: dataToScreen -> screenToData
  const auto [s_origin_x, s_origin_y] =
      detail::dataToScreen(0.0, 0.0, 1000.0, 600.0, config, x_scale, y_scale);
  EXPECT_NEAR(s_origin_x, 100.0, 1e-4);
  EXPECT_NEAR(s_origin_y, 510.0, 1e-4);

  const auto [s_top_x, s_top_y] =
      detail::dataToScreen(10.0, 5.0, 1000.0, 600.0, config, x_scale, y_scale);
  EXPECT_NEAR(s_top_x, 960.0, 1e-4);
  EXPECT_NEAR(s_top_y, 50.0, 1e-4);

  const real_t test_x = 3.75;
  const auto test_y = static_cast<real_t>(2.15);
  const auto [s_mid_x, s_mid_y] =
      detail::dataToScreen(test_x, test_y, 1000.0, 600.0, config, x_scale, y_scale);
  const auto [rec_x, rec_y] =
      detail::screenToData(s_mid_x, s_mid_y, 1000.0, 600.0, config, x_scale, y_scale);
  EXPECT_NEAR(rec_x, test_x, 1e-4);
  EXPECT_NEAR(rec_y, test_y, 1e-4);
}

TEST(SvgPlotterTests, SinglePartialRendersOnlyTotal) {
  Histogram hist;
  hist.title = "Monoatomic pure silicon";
  hist.bins = {1.0, 2.0, 3.0};
  hist.partials["Total"] = {static_cast<real_t>(0.1), 0.5, static_cast<real_t>(1.2)};
  hist.partials["Si-Si"] = {static_cast<real_t>(0.1), 0.5, static_cast<real_t>(1.2)};

  PlotConfig config;
  config.theme = PlotConfig::Theme::Light;
  config.use_native_text = true;
  std::string const svg = renderHistogramAsSvg(hist, config);

  EXPECT_FALSE(svg.empty());
  // Total is drawn (neutral color in light mode)
  EXPECT_NE(svg.find("stroke=\"#000000\""), std::string::npos);
  // Redundant single partial is omitted from plot (no OkabeIto first-partial orange #E69F00)
  EXPECT_EQ(svg.find("stroke=\"#E69F00\""), std::string::npos);
}

TEST(SvgPlotterTests, DetectsMainPeakOnNormalizedDistribution) {
  Histogram hist;
  hist.title = "Plane Angle Distribution";
  hist.x_label = "θ";
  hist.y_label = "P(θ)";
  hist.bins = {10.0, 20.0, 30.0, 40.0, 50.0, 60.0};
  // Small normalized values well below the old 0.5 threshold
  hist.partials["Total"] = {
      static_cast<real_t>(0.005), static_cast<real_t>(0.012), static_cast<real_t>(0.038),
      static_cast<real_t>(0.021), static_cast<real_t>(0.009), static_cast<real_t>(0.002),
  };

  PlotConfig config;
  config.use_native_text = true;
  config.show_peak_callouts = true;
  std::string const svg = renderHistogramAsSvg(hist, config);

  EXPECT_FALSE(svg.empty());
  // Peak indicator polygon and callout line should be present
  EXPECT_NE(svg.find("<polygon points="), std::string::npos);
  // Label for non-"r" axis should be "Peak", identifying the main peak at 30.00
  EXPECT_NE(svg.find("Peak 30.00"), std::string::npos);
  // No secondary peak callouts should be present
  EXPECT_EQ(svg.find("r₂"), std::string::npos);
}

TEST(SvgPlotterTests, DetectsMainPeakForRadialHistogram) {
  Histogram hist;
  hist.title = "Radial Distribution Function";
  hist.x_label = "r";
  hist.y_label = "g(r)";
  hist.bins = {1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0};
  hist.partials["Total"] = {
      0.0, static_cast<real_t>(0.2), static_cast<real_t>(2.8),
      0.5, static_cast<real_t>(1.2), static_cast<real_t>(0.8),
      1.0,
  };

  PlotConfig config;
  config.use_native_text = true;
  config.show_peak_callouts = true;
  std::string const svg = renderHistogramAsSvg(hist, config);

  EXPECT_FALSE(svg.empty());
  // Radial histogram uses "r₁" for main peak at 2.00
  EXPECT_NE(svg.find("r₁ 2.00"), std::string::npos);
  // No secondary peak callout
  EXPECT_EQ(svg.find("r₂"), std::string::npos);
}

TEST(SvgPlotterTests, DualViewScalesBasedOnlyOnEnsembleMean) {
  Histogram hist;
  hist.title = "Dual View RDF";
  hist.bins = {1.0, 2.0, 3.0, 4.0};
  hist.partials["Ensemble Mean"] = {
      0.5,
      static_cast<real_t>(1.2),
      static_cast<real_t>(0.8),
      static_cast<real_t>(0.2),
  };
  hist.partials["Frame 12"] = {5.0, 30.0, 20.0, 1.0};

  PlotConfig config;
  config.use_native_text = true;

  std::string const svg = renderHistogramAsSvg(hist, config);
  EXPECT_FALSE(svg.empty());
  EXPECT_EQ(svg.find(">30.0<"), std::string::npos);
  EXPECT_EQ(svg.find(">25.0<"), std::string::npos);
}

TEST(SvgPlotterTests, DualViewPreservesStableColorsInSvgOutput) {
  Histogram hist1;
  hist1.bins = {1.0, 2.0, 3.0};
  hist1.partials["Ensemble Mean"] = {1.0, 2.0, 1.5};
  hist1.partials["Frame 1"] = {100.0, 200.0, 150.0};

  PlotConfig config;
  config.palette = PlotConfig::Palette::OkabeIto;
  const std::string mean_col = detail::color(0, 2, config.palette);
  const std::string frame_col = detail::color(1, 2, config.palette);

  const std::string svg1 = renderHistogramAsSvg(hist1, config);
  EXPECT_NE(svg1.find(mean_col), std::string::npos);
  EXPECT_NE(svg1.find(frame_col), std::string::npos);

  // Even when Frame 2 has much lower score than Ensemble Mean, colors remain identical
  Histogram hist2;
  hist2.bins = {1.0, 2.0, 3.0};
  hist2.partials["Ensemble Mean"] = {1.0, 2.0, 1.5};
  hist2.partials["Frame 2"] = {
      static_cast<real_t>(0.001),
      static_cast<real_t>(0.002),
      static_cast<real_t>(0.001),
  };

  const std::string svg2 = renderHistogramAsSvg(hist2, config);
  EXPECT_NE(svg2.find(mean_col), std::string::npos);
  EXPECT_NE(svg2.find(frame_col), std::string::npos);

  // Custom color for Frame persists via custom_colors map with key "Frame"
  std::map<std::string, std::string> custom_cols;
  custom_cols["Frame"] = "#123456";
  const std::string svg3 = renderHistogramAsSvg(hist2, config, HoverInfo(), {}, {}, custom_cols);
  EXPECT_NE(svg3.find("#123456"), std::string::npos);
}

TEST(SvgPlotterTests, FmtScientificUsesScientificNotationBelowOneHundredth) {
  EXPECT_EQ(detail::fmtScientific(static_cast<real_t>(0.0)), "0");
  EXPECT_EQ(detail::fmtScientific(static_cast<real_t>(0.002)), "2.0×10⁻³");
  EXPECT_EQ(detail::fmtScientific(static_cast<real_t>(0.0045)), "4.5×10⁻³");
  EXPECT_EQ(detail::fmtScientific(static_cast<real_t>(0.05)), "0.05");
  EXPECT_EQ(detail::fmtScientific(static_cast<real_t>(1.5)), "1.5");
}

TEST(SvgPlotterTests, VdosPlotClampsYMinToZeroAndEmitsTwoYTicks) {
  Histogram vdos;
  vdos.title = "Vibrational Density of States";
  vdos.file_suffix = "_VDOS";
  vdos.x_label = "ν";
  vdos.y_label = "f(ω)";
  vdos.bins = {0.0, 10.0, 20.0, 30.0, 40.0, 50.0};
  // Include a slight negative value (numerical FFT artifact) and small positive peak
  vdos.partials["Total"] = {static_cast<real_t>(-0.0005), static_cast<real_t>(0.001),
                            static_cast<real_t>(0.004),   static_cast<real_t>(0.002),
                            static_cast<real_t>(0.001),   static_cast<real_t>(0.0)};

  PlotConfig config;
  config.use_native_text = true;
  config.show_grid = false;

  const std::string svg = renderHistogramAsSvg(vdos, config);
  EXPECT_FALSE(svg.empty());

  // Y-axis should have native text "0" at bottom and non-zero scientific max label at top
  EXPECT_NE(svg.find(">0</text>"), std::string::npos);
  EXPECT_NE(svg.find("×10⁻³</text>"), std::string::npos);

  // Verify there are no intermediate Y-axis ticks (only 2 Y-tick lines at x1="92.0" x2="100.0")
  size_t y_tick_count = 0;
  size_t pos = 0;
  const std::string y_tick_prefix = "<line x1=\"92.0\"";
  while ((pos = svg.find(y_tick_prefix, pos)) != std::string::npos) {
    ++y_tick_count;
    pos += y_tick_prefix.size();
  }
  EXPECT_EQ(y_tick_count, 2U);
}

TEST(SvgPlotterTests, RendersVarianceBandWhenEnabledAndOmitsWhenDisabled) {
  Histogram hist;
  hist.title = "Trajectory Mean g(r)";
  hist.bins = {1.0, 2.0, 3.0, 4.0};
  hist.partials["Total"] = {static_cast<real_t>(0.5), static_cast<real_t>(1.5),
                            static_cast<real_t>(1.0), static_cast<real_t>(0.8)};
  hist.variances["Total"] = {static_cast<real_t>(0.04), static_cast<real_t>(0.25),
                             static_cast<real_t>(0.09), static_cast<real_t>(0.01)};
  hist.compute_count = 5;

  PlotConfig config;
  config.show_variance_band = true;
  const std::string svg_with_band = renderHistogramAsSvg(hist, config);
  EXPECT_NE(svg_with_band.find("fill-opacity=\"0.22\""), std::string::npos);

  config.show_variance_band = false;
  const std::string svg_without_band = renderHistogramAsSvg(hist, config);
  EXPECT_EQ(svg_without_band.find("fill-opacity=\"0.22\""), std::string::npos);

  // Single-frame histogram (no variances) should never emit variance band polygon
  hist.variances.clear();
  config.show_variance_band = true;
  const std::string svg_no_var = renderHistogramAsSvg(hist, config);
  EXPECT_EQ(svg_no_var.find("fill-opacity=\"0.22\""), std::string::npos);
}

TEST(SvgPlotterTests, CollapsesWideYLabelsToTwoTicksAndKeepsCompactTicks) {
  const auto count_y_ticks = [](const std::string &svg) -> std::size_t {
    std::size_t count = 0;
    std::size_t pos = 0;
    const std::string prefix = "<line x1=\"92.0\"";
    while ((pos = svg.find(prefix, pos)) != std::string::npos) {
      ++count;
      pos += prefix.size();
    }
    return count;
  };

  PlotConfig config;
  config.use_native_text = true;

  // 4-char Y labels (e.g. PAD 0.01..0.04 or XRD 1000..4000) collapse to 2 ticks {min, max}
  Histogram pad_hist;
  pad_hist.title = "PAD";
  pad_hist.bins = {30.0, 60.0, 90.0, 120.0};
  pad_hist.partials["Total"] = {static_cast<real_t>(0.0), static_cast<real_t>(0.02),
                                static_cast<real_t>(0.04), static_cast<real_t>(0.01)};
  EXPECT_EQ(count_y_ticks(renderHistogramAsSvg(pad_hist, config)), 2U);

  Histogram xrd_hist;
  xrd_hist.title = "XRD Pattern";
  xrd_hist.bins = {20.0, 40.0, 60.0, 80.0};
  xrd_hist.partials["Total"] = {static_cast<real_t>(0.0), static_cast<real_t>(4000.0),
                                static_cast<real_t>(1500.0), static_cast<real_t>(500.0)};
  EXPECT_EQ(count_y_ticks(renderHistogramAsSvg(xrd_hist, config)), 2U);

  // Compact <=3-char Y labels (e.g. g(r) 0..2.5) keep full multi-tick axis
  Histogram gr_hist;
  gr_hist.title = "g(r)";
  gr_hist.bins = {1.0, 2.0, 3.0, 4.0};
  gr_hist.partials["Total"] = {static_cast<real_t>(0.0), static_cast<real_t>(2.5),
                               static_cast<real_t>(1.0), static_cast<real_t>(1.0)};
  EXPECT_GT(count_y_ticks(renderHistogramAsSvg(gr_hist, config)), 2U);
}

} // namespace correlation::testing
