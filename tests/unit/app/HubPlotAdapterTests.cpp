/**
 * @file HubPlotAdapterTests.cpp
 * @brief Unit tests for HubPlotAdapter and PipelineTablePlotAdapter + SVG rendering verification.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/formatters/HubPlotAdapter.hpp"
#include "app/formatters/PipelineTablePlotAdapter.hpp"
#include "plotters/SvgPlotter.hpp"

#include <gtest/gtest.h>

namespace correlation::app {
namespace {

TEST(HubPlotAdapterTests, AdaptsDosAndRendersValidSvg) {
  results::DosData dos{};
  dos.num_spins = 2;
  dos.fermi_energy_ev = 5.0;
  dos.energies_ev = {3.0, 4.0, 5.0, 6.0};
  dos.total_dos = {{0.5, 1.2, 2.0, 0.8}, {0.4, 1.0, 1.8, 0.6}};

  const auto hist = HubPlotAdapter::fromDosData(dos, true);
  ASSERT_TRUE(hist.has_value()) << hist.error();
  ASSERT_EQ(hist->bins.size(), 4U);
  EXPECT_NEAR(hist->bins[2], 0.0F, 1e-5F);
  EXPECT_TRUE(hist->partials.contains("Spin Up"));
  EXPECT_TRUE(hist->partials.contains("Spin Down"));
  EXPECT_LT(hist->partials.at("Spin Down")[2], 0.0F);

  const std::string svg = plotters::renderHistogramAsSvg(*hist);
  EXPECT_NE(svg.find("<svg"), std::string::npos);
}

TEST(HubPlotAdapterTests, AdaptsOpticalWorkFunctionAndEosCurves) {
  calculators::electronic::OpticalPropertiesResult opt{};
  opt.energies_ev = {0.5, 1.0, 2.0, 3.0};
  opt.epsilon1 = {4.0, 4.2, 3.5, 2.0};
  opt.epsilon2 = {0.0, 0.5, 2.1, 1.0};
  opt.refractive_index = {2.0, 2.05, 1.9, 1.5};
  opt.eels_loss = {0.0, 0.03, 0.12, 0.2};

  const auto opt_hist = HubPlotAdapter::fromOpticalProperties(opt);
  ASSERT_TRUE(opt_hist.has_value()) << opt_hist.error();
  EXPECT_TRUE(opt_hist->partials.contains("Re(eps)"));
  EXPECT_TRUE(opt_hist->partials.contains("EELS"));

  calculators::volumetric::WorkFunctionResult wf{};
  wf.planar.positions_a = {0.0, 5.0, 10.0};
  wf.planar.planar_average = {-5.0, 4.5, -5.0};
  wf.planar.macroscopic_average = {-4.0, 4.5, -4.0};
  const auto wf_hist = HubPlotAdapter::fromWorkFunction(wf);
  ASSERT_TRUE(wf_hist.has_value()) << wf_hist.error();
  EXPECT_EQ(wf_hist->partials.size(), 2U);

  analysis::thermo::EosFitResult fit{};
  fit.e0_ev = -10.0;
  fit.v0_a3 = 20.0;
  fit.b0_gpa = 100.0;
  fit.b0_prime = 4.0;
  const std::vector<analysis::thermo::VolumeEnergyPoint> pts = {
      {18.0, -9.8}, {20.0, -10.0}, {22.0, -9.85}};
  const auto eos_hist = HubPlotAdapter::fromEosFit(fit, pts, 25U);
  ASSERT_TRUE(eos_hist.has_value()) << eos_hist.error();
  EXPECT_EQ(eos_hist->bins.size(), 25U);
  EXPECT_TRUE(eos_hist->partials.contains("EOS Fit"));
}

TEST(PipelineTablePlotAdapterTests, ConvertsDataTableToPlottableHistogram) {
  pipeline::DataTable tbl{};
  tbl.title = "Cluster Size Distribution";
  tbl.x_label = "Cluster ID";
  tbl.y_label = "Atoms";
  tbl.column_names = {"cluster_id", "size", "rg"};
  tbl.columns["cluster_id"] = {1.0, 2.0, 3.0};
  tbl.columns["size"] = {12.0, 5.0, 1.0};
  tbl.columns["rg"] = {2.4, 1.2, 0.0};

  const auto hist = PipelineTablePlotAdapter::fromDataTable(tbl, "clusters");
  ASSERT_TRUE(hist.has_value()) << hist.error();
  EXPECT_EQ(hist->bins.size(), 3U);
  EXPECT_TRUE(hist->partials.contains("size"));
  EXPECT_TRUE(hist->partials.contains("rg"));

  const std::string svg = plotters::renderHistogramAsSvg(*hist);
  EXPECT_NE(svg.find("<svg"), std::string::npos);
}

} // namespace
} // namespace correlation::app
