/**
 * @file PlotCatalogDiagnostics.cpp
 * @brief Plot catalog ordering, dual-view filtering, and physics diagnostic telemetry.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "AppWindow.h"
#include "app/viewmodel/PlotController.hpp"
#include "app/viewmodel/PlotRenderPipeline.hpp"
#include "app/viewmodel/plot/PlotInternalHelpers.hpp"
#include "calculators/order/HyperuniformityCalculator.hpp"

#include <algorithm>
#include <format>
#include <memory>
#include <span>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::app {

using plot_detail::histogramKeyToMetric;

namespace {

void sortPlotNames(std::vector<std::string> &names) {
  static const std::map<std::string, int> PRIORITY = {
      // Real-space pair & radial distributions
      {"g_r", 0},
      {"g_r_unweighted", 1},
      {"H_r", 2},
      {"G_r", 3},
      {"J_r", 4},
      {"SDF", 5},

      // Reciprocal-space & scattering
      {"S_q", 10},
      {"XRD", 11},

      // Angular & torsional distributions
      {"PAD", 20},
      {"PAD_raw", 21},
      {"BAD", 22},
      {"DAD", 23},
      {"DAD_raw", 24},

      // Coordination, topology & networks
      {"CN", 30},
      {"CNA", 31},
      {"voronoi_cn", 32},
      {"Voronoi Coordination Number", 32},
      {"voronoi_volume", 33},
      {"Voronoi Volume", 33},
      {"voronoi_sphericity", 34},
      {"Voronoi Sphericity", 34},
      {"voronoi_signatures", 35},
      {"Voronoi Signatures", 35},
      {"RD", 36},
      {"cluster_size", 37},
      {"Cluster Size", 37},
      {"HBond", 38},

      // Order parameters & local structure
      {"Q4", 40},
      {"Q6", 41},
      {"W4_hat", 42},
      {"W6_hat", 43},
      {"Q4_bar", 44},
      {"Q6_bar", 45},
      {"G6_r", 46},
      {"TWF_Nconn", 47},
      {"Q_tet", 48},
      {"COP", 49},
      {"LEF", 50},
      {"sigma2_N", 51},
      {"chi_H", 52},

      // Dynamics & temporal correlations
      {"MSD", 50},
      {"D_eff", 51},
      {"VACF", 52},
      {"vacf_normalized", 53},
      {"Normalized VACF", 53},
      {"VDOS", 54},
      {"VDOS_Translational", 55},

      // Electronic structure & MLIP projections
      {"TDOS", 60},
      {"tdos", 61},
      {"MotifProjectedTDOS_CNA", 62},
      {"MotifProjectedTDOS_Steinhardt", 63},
  };

  std::ranges::sort(names, [](const std::string &lhs, const std::string &rhs) {
    const auto it_a = PRIORITY.find(lhs);
    const auto it_b = PRIORITY.find(rhs);
    const int prio_a = (it_a != PRIORITY.end()) ? it_a->second : 100;
    const int prio_b = (it_b != PRIORITY.end()) ? it_b->second : 100;
    if (prio_a != prio_b) {
      return prio_a < prio_b;
    }
    return lhs < rhs;
  });
}

std::shared_ptr<slint::VectorModel<MenuItem>>
buildPlotMenuModel(std::span<const std::string> names, const AnalysisDispatcher &dispatcher) {
  auto menu_model = std::make_shared<slint::VectorModel<MenuItem>>();
  for (const auto &name : names) {
    MenuItem item;
    const correlation::analysis::Histogram *hist = dispatcher.getHistogram(name);
    const bool has_custom_title = (hist != nullptr) && (!hist->title.empty());
    const std::string display_text = has_custom_title ? hist->title : name;
    item.text = slint::SharedString(display_text);
    item.enabled = true;
    menu_model->push_back(item);
  }
  return menu_model;
}

void populateDeborahRegime(::PhysicsDiagnostics &out, real_t deb) {
  if (deb <= static_cast<real_t>(0.0)) {
    return;
  }
  out.deborah_number = slint::SharedString(std::format("{:.4f}", deb));
  if (deb < static_cast<real_t>(0.1)) {
    out.deborah_regime = "Liquid-like (De ≪ 1)";
    out.deborah_level = 0;
  } else if (deb <= static_cast<real_t>(10.0)) {
    out.deborah_regime = "Viscoelastic (De ~ 1)";
    out.deborah_level = 1;
  } else {
    out.deborah_regime = "Solid-like (De ≫ 1)";
    out.deborah_level = 2;
  }
}

void populateHyperuniformity(::PhysicsDiagnostics &out,
                             const correlation::analysis::HyperuniformityDiagnostics &diag) {
  if (!diag.has_real_space && !diag.has_reciprocal_space) {
    return;
  }
  if (diag.has_real_space) {
    out.hyper_beta = slint::SharedString(std::format("{:.3f}", diag.variance_exponent_beta));
    out.hyper_chi_h = slint::SharedString(std::format("{:.4f}", diag.asymptotic_chi_h));
  }
  if (diag.has_reciprocal_space) {
    out.hyper_h_index = (diag.torquato_h_index > static_cast<real_t>(0.0) &&
                         diag.torquato_h_index < static_cast<real_t>(0.01))
                            ? slint::SharedString(std::format("{:.2e}", diag.torquato_h_index))
                            : slint::SharedString(std::format("{:.4f}", diag.torquato_h_index));
    out.hyper_alpha = slint::SharedString(std::format("{:.3f}", diag.low_q_exponent_alpha));
  }
  const auto verdict =
      correlation::calculators::HyperuniformityCalculator::classifyHyperuniformity(diag);
  out.hyper_verdict = slint::SharedString(verdict.label);
  out.hyper_level = verdict.severity_level;
}

void populateElectronicDiagnostics(::PhysicsDiagnostics &out,
                                   const correlation::analysis::ElectronicDiagnostics &diag) {
  if (!diag.has_electronic_dos) {
    return;
  }
  out.electronic_fermi_dos =
      slint::SharedString(std::format("{:.4f} states/eV/atom", diag.fermi_dos_total));
  out.electronic_band_gap = slint::SharedString(std::format("{:.3f} eV", diag.band_gap));
  if (diag.is_metallic || diag.band_gap <= static_cast<real_t>(1e-4)) {
    out.electronic_regime = "Metallic";
    out.electronic_level = 1;
  } else if (diag.band_gap <= static_cast<real_t>(3.5)) {
    out.electronic_regime = "Semiconducting";
    out.electronic_level = 2;
  } else {
    out.electronic_regime = "Insulating";
    out.electronic_level = 0;
  }
}

void populateSuperconductingDiagnostics(
    ::PhysicsDiagnostics &out, const correlation::analysis::SuperconductingDiagnostics &diag) {
  if (!diag.has_eliashberg) {
    return;
  }
  out.eliashberg_lambda =
      (diag.lambda > static_cast<real_t>(0.0) && diag.lambda < static_cast<real_t>(0.001))
          ? slint::SharedString(std::format("{:.2e}", diag.lambda))
          : slint::SharedString(std::format("{:.3f}", diag.lambda));
  out.eliashberg_omega_log = slint::SharedString(
      std::format("{:.2f} meV ({:.1f} K)", diag.omega_log_mev, diag.omega_log_k));
  out.eliashberg_tc = slint::SharedString(std::format("{:.2f} K", diag.tc_allen_dynes_k));
  if (diag.lambda < static_cast<real_t>(0.5)) {
    out.eliashberg_regime = "Weak Coupling";
    out.eliashberg_level = 0;
  } else if (diag.lambda <= static_cast<real_t>(1.2)) {
    out.eliashberg_regime = "Intermediate Coupling";
    out.eliashberg_level = 1;
  } else {
    out.eliashberg_regime = "Strong Coupling";
    out.eliashberg_level = 2;
  }
}

void updateDynamicProperties(
    const ::AppWindow &window,
    const correlation::analysis::DistributionFunctions *distribution_functions) {
  ::PhysicsDiagnostics out{};
  out.deborah_level = -1;
  out.hyper_level = -1;
  out.electronic_level = -1;
  out.eliashberg_level = -1;

  if (distribution_functions == nullptr) {
    window.global<AnalysisPanelState>().set_physics_diagnostics(out);
    return;
  }

  const real_t msd = distribution_functions->getDiffusionCoefficientMSD();
  if (msd > static_cast<real_t>(0.0)) {
    out.diff_msd = slint::SharedString(std::format("{:.6f} Å²/fs", msd));
  }

  const real_t vacf = distribution_functions->getDiffusionCoefficientVACF();
  if (vacf > static_cast<real_t>(0.0)) {
    out.diff_vacf = slint::SharedString(std::format("{:.6f} Å²/fs", vacf));
  }

  const real_t tau = distribution_functions->getRelaxationTime();
  if (tau > static_cast<real_t>(0.0)) {
    out.relaxation_time = slint::SharedString(std::format("{:.4f} fs", tau));
  }

  populateDeborahRegime(out, distribution_functions->getDeborahNumber());
  populateHyperuniformity(out, distribution_functions->getHyperuniformityDiagnostics());
  populateElectronicDiagnostics(out, distribution_functions->getElectronicDiagnostics());
  populateSuperconductingDiagnostics(out, distribution_functions->getSuperconductingDiagnostics());

  window.global<AnalysisPanelState>().set_physics_diagnostics(out);
}

std::vector<std::string> filterDualViewPlotNames(std::span<const std::string> all_names) {
  std::vector<std::string> dual_names;
  bool has_gr = false;
  bool has_sq = false;
  bool has_pad = false;
  bool has_xrd = false;

  for (const auto &name : all_names) {
    const auto metric_opt = histogramKeyToMetric(name);
    if (!metric_opt.has_value()) {
      continue;
    }
    if (*metric_opt == correlation::analysis::DistributionMetric::RDF && !has_gr) {
      dual_names.push_back(name);
      has_gr = true;
    } else if (*metric_opt == correlation::analysis::DistributionMetric::SQ && !has_sq) {
      dual_names.push_back(name);
      has_sq = true;
    } else if (*metric_opt == correlation::analysis::DistributionMetric::PAD && !has_pad) {
      dual_names.push_back(name);
      has_pad = true;
    } else if (*metric_opt == correlation::analysis::DistributionMetric::XRD && !has_xrd) {
      dual_names.push_back(name);
      has_xrd = true;
    }
  }
  dual_names.emplace_back("2D Phase Heatmap");
  return dual_names;
}

std::shared_ptr<slint::VectorModel<MenuItem>>
buildDualPlotMenuModel(std::span<const std::string> dual_names,
                       const AnalysisDispatcher &dispatcher) {
  auto menu_model = std::make_shared<slint::VectorModel<MenuItem>>();
  for (const auto &name : dual_names) {
    MenuItem item;
    item.enabled = true;
    if (name == "2D Phase Heatmap") {
      item.text = slint::SharedString("2D Phase Heatmap");
    } else {
      const correlation::analysis::Histogram *hist = dispatcher.getHistogram(name);
      item.text = (hist != nullptr && !hist->title.empty()) ? slint::SharedString(hist->title)
                                                            : slint::SharedString(name);
    }
    menu_model->push_back(item);
  }
  return menu_model;
}

} // namespace

void PlotController::syncPlotListForActiveTab(int tab) {
  pipeline_.invalidateCache();
  auto all_names = dispatcher_.getAvailableHistogramNames();
  sortPlotNames(all_names);

  if (tab == 2) {
    available_plot_keys_ = filterDualViewPlotNames(all_names);
    window_.global<Plot2DState>().set_plot_items(
        buildDualPlotMenuModel(available_plot_keys_, dispatcher_));
  } else {
    available_plot_keys_ = all_names;
    window_.global<Plot2DState>().set_plot_items(buildPlotMenuModel(all_names, dispatcher_));
  }

  const int current = window_.global<Plot2DState>().get_selected_plot_index();
  if (current < 0 || std::cmp_greater_equal(current, available_plot_keys_.size())) {
    window_.global<Plot2DState>().set_selected_plot_index(available_plot_keys_.empty() ? -1 : 0);
  }
}

void PlotController::populatePlotList() {
  syncPlotListForActiveTab(window_.get_preview_active_tab());
  updateDynamicProperties(window_, dispatcher_.getDistributionFunctions());

  if (!available_plot_keys_.empty()) {
    requestPlotUpdate(0, true);
  } else {
    window_.global<Plot2DState>().set_is_radial_plot_active(false);
  }
}

} // namespace correlation::app
