/**
 * @file PlotController.cpp
 * @brief Implementation of PlotController.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PlotController.hpp"
#include "AppWindow.h"
#include "analysis/PeakIntegrationService.hpp"
#include "app/formatters/PlotExportService.hpp"
#include "app/formatters/PlotTableFormatter.hpp"
#include "app/services/TrajectoryLoader.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include "calculators/order/HyperuniformityCalculator.hpp"
#include "plotters/SvgPlotter.hpp"

#include <algorithm>
#include <format>
#include <fstream>
#include <map>
#include <span>
#include <utility>

namespace correlation::app {

namespace {
template <typename T> T safeParse(const slint::SharedString &str, T default_value) {
  const std::string_view raw_str_view(
      str.data(), str.data() != nullptr ? std::char_traits<char>::length(str.data()) : 0);
  if (raw_str_view.empty()) {
    return default_value;
  }
  try {
    if constexpr (std::is_floating_point_v<T>) {
      return static_cast<T>(std::stod(std::string(raw_str_view)));
    } else if constexpr (std::is_integral_v<T>) {
      return static_cast<T>(std::stoi(std::string(raw_str_view)));
    } else {
      return default_value;
    }
  } catch (...) {
    return default_value;
  }
}

correlation::plotters::detail::NiceScale
computeXScale(const correlation::analysis::Histogram &hist,
              const correlation::plotters::PlotConfig &config) {
  return PlotViewportNavigator::computeXScale(hist, config);
}

correlation::plotters::detail::NiceScale
computeYScale(const correlation::analysis::Histogram &hist,
              const correlation::plotters::PlotConfig &config) {
  return PlotViewportNavigator::computeYScale(hist, config);
}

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

[[nodiscard]] std::optional<correlation::analysis::DistributionMetric>
histogramKeyToMetric(std::string_view name) noexcept {
  if (name == "g_r" || name == "RDF" || name == "g(r)" || name == "Radial Distribution Function" ||
      name == "J_r" || name == "G_r") {
    return correlation::analysis::DistributionMetric::RDF;
  }
  if (name == "PAD" || name == "Plane Angle Distribution" || name == "Planar Angle Distribution" ||
      name == "theta") {
    return correlation::analysis::DistributionMetric::PAD;
  }
  if (name == "S_q" || name == "SQ" || name == "S(Q)" || name == "Static Structure Factor") {
    return correlation::analysis::DistributionMetric::SQ;
  }
  if (name == "XRD" || name.starts_with("XRD_") || name == "X-Ray Diffraction" ||
      name == "X-Ray Diffraction Pattern") {
    return correlation::analysis::DistributionMetric::XRD;
  }
  return std::nullopt;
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
  out.eliashberg_lambda = slint::SharedString(std::format("{:.3f}", diag.lambda));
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

[[nodiscard]] std::pair<std::string, std::span<const real_t>>
getActiveCurveData(const correlation::analysis::Histogram &hist) {
  if (hist.partials.contains("Total")) {
    return {"Total", hist.partials.at("Total")};
  }
  if (hist.partials.contains("total")) {
    return {"Total", hist.partials.at("total")};
  }
  if (!hist.partials.empty()) {
    const auto &first = *hist.partials.begin();
    return {first.first, first.second};
  }
  return {"", {}};
}

[[nodiscard]] std::optional<real_t> getNumberDensity(const TrajectoryLoader *loader,
                                                     const correlation::analysis::Histogram &hist,
                                                     std::string_view name) {
  const bool is_radial = (hist.x_label == "r" || hist.x_unit == "Å" || name.starts_with("g_") ||
                          name.starts_with("H_"));
  if (!is_radial || loader == nullptr || loader->cell() == nullptr) {
    return std::nullopt;
  }
  const auto &cell = *loader->cell();
  if (cell.volume() <= static_cast<real_t>(1e-6) || cell.atomCount() == 0) {
    return std::nullopt;
  }
  return static_cast<real_t>(cell.atomCount()) / cell.volume();
}

} // namespace

PlotController::PlotController(::AppWindow &window, AnalysisDispatcher &dispatcher,
                               const ProgramOptions &options)
    : window_(window), dispatcher_(dispatcher), options_(options),
      pipeline_([this](const slint::Image &img) {
        window_.global<Plot2DState>().set_preview_plot(img);
        updateTaggedPeakPixels();
      }) {}

PlotController::~PlotController() { alive_->store(false, std::memory_order_release); }

void PlotController::handlePlotResized(PlotSize size) {
  if (std::abs(size.width - last_plot_width_) < 4.0F &&
      std::abs(size.height - last_plot_height_) < 4.0F) {
    return;
  }
  last_plot_width_ = size.width;
  last_plot_height_ = size.height;
  if (on_plot_geometry_changed_) {
    on_plot_geometry_changed_(last_plot_width_, last_plot_height_);
  }
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

correlation::plotters::PlotConfig PlotController::buildPlotConfigFromUI() {
  correlation::plotters::PlotConfig config;
  config.theme = window_.get_is_dark() ? correlation::plotters::PlotConfig::Theme::Dark
                                       : correlation::plotters::PlotConfig::Theme::Light;

  const int size_preset_val = window_.get_export_config().size_preset;
  if (size_preset_val == 1) {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::SingleColumn;
  } else if (size_preset_val == 2) {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::DoubleColumn;
  } else if (size_preset_val == 3) {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::Presentation;
  } else {
    config.preset_size = correlation::plotters::PlotConfig::PresetSize::Default;
    config.width = 1200.0;
    config.height = 900.0;
  }

  const int palette_val = window_.get_export_config().palette;
  switch (palette_val) {
  case 1:
    config.palette = correlation::plotters::PlotConfig::Palette::Grayscale;
    break;
  case 2:
    config.palette = correlation::plotters::PlotConfig::Palette::Viridis;
    break;
  case 3:
    config.palette = correlation::plotters::PlotConfig::Palette::Magma;
    break;
  case 4:
    config.palette = correlation::plotters::PlotConfig::Palette::Heatmap;
    break;
  case 5:
    config.palette = correlation::plotters::PlotConfig::Palette::Rainbow;
    break;
  case 6:
    config.palette = correlation::plotters::PlotConfig::Palette::Turbo;
    break;
  case 7:
    config.palette = correlation::plotters::PlotConfig::Palette::Plasma;
    break;
  case 8:
    config.palette = correlation::plotters::PlotConfig::Palette::Inferno;
    break;
  case 9:
    config.palette = correlation::plotters::PlotConfig::Palette::Cividis;
    break;
  default:
    config.palette = correlation::plotters::PlotConfig::Palette::OkabeIto;
    break;
  }

  config.font_scale = safeParse(window_.get_export_config().font_scale, 1.0F);
  if (config.font_scale <= 0.0F) {
    config.font_scale = 1.0F;
  }

  config.line_width = safeParse(window_.get_export_config().line_width, 3.0F);
  if (config.line_width <= 0.0F) {
    config.line_width = 3.0F;
  }

  config.marker_size = safeParse(window_.get_export_config().marker_size, 3.5F);
  if (config.marker_size <= 0.0F) {
    config.marker_size = 3.5F;
  }

  config.show_grid = window_.get_export_config().show_grid;
  config.show_legend = window_.get_export_config().show_legend;
  config.show_markers = window_.get_export_config().show_markers;
  config.fill_area = window_.get_export_config().fill_area;

  config.manual_ticks = window_.get_export_config().manual_ticks;
  config.x_major_step = safeParse(window_.get_export_config().x_major_step, 0.0F);
  config.y_major_step = safeParse(window_.get_export_config().y_major_step, 0.0F);
  config.minor_subdivisions = window_.get_export_config().minor_subdivisions;

  const int target_idx =
      (active_plot_index_ >= 0) ? active_plot_index_ : window_.global<Plot2DState>().get_selected_plot_index();
  if (target_idx >= 0 && metric_settings_.contains(target_idx)) {
    const auto &settings = metric_settings_.at(target_idx);
    config.show_grid = settings.show_major_grid;
    config.show_minor_grid = settings.show_minor_grid;
    config.y_log_scale = settings.y_log_scale;
    if (!settings.auto_x) {
      config.manual_x_min = settings.manual_x_min;
      config.manual_x_max = settings.manual_x_max;
    } else {
      config.manual_x_min = std::nullopt;
      config.manual_x_max = std::nullopt;
    }
    if (!settings.auto_y) {
      config.manual_y_min = settings.manual_y_min;
      config.manual_y_max = settings.manual_y_max;
    } else {
      config.manual_y_min = std::nullopt;
      config.manual_y_max = std::nullopt;
    }
    if (!settings.auto_ticks) {
      config.manual_ticks = true;
      config.x_major_step = settings.x_major_step;
      config.y_major_step = settings.y_major_step;
      config.minor_subdivisions = settings.minor_subdivisions;
    } else {
      config.manual_ticks = false;
      config.x_major_step = static_cast<real_t>(0.0);
      config.y_major_step = static_cast<real_t>(0.0);
      config.minor_subdivisions = 0;
    }
    if (settings.line_width > static_cast<real_t>(0.0)) {
      config.line_width = settings.line_width;
    }
  }

  viewport_navigator_.applyToConfig(config);
  marker_manager_.applyToConfig(config);

  return config;
}

namespace {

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
    window_.global<Plot2DState>().set_plot_items(buildDualPlotMenuModel(available_plot_keys_, dispatcher_));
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

void PlotController::handleMouseMove(float mouse_x, float mouse_y, bool hover, float width,
                                     float height) {
  const bool actual_hover = hover;

  if (std::abs(mouse_x - last_mouse_x_) < 0.5F && std::abs(mouse_y - last_mouse_y_) < 0.5F &&
      actual_hover == mouse_hover_ && std::abs(width - last_plot_width_) < 1e-2F &&
      std::abs(height - last_plot_height_) < 1e-2F) {
    return;
  }

  last_mouse_x_ = mouse_x;
  last_mouse_y_ = mouse_y;
  mouse_hover_ = actual_hover;
  last_plot_width_ = width;
  last_plot_height_ = height;

  if (!actual_hover) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || !std::cmp_less(current_idx, available_plot_keys_.size())) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto geom = correlation::plotters::detail::getViewportGeometry(config);
  auto [svg_x, svg_y] =
      correlation::plotters::detail::screenToSvg(mouse_x, mouse_y, width, height, config);
  if (svg_x < geom.px0 || svg_x > geom.px1 || svg_y < geom.py0 || svg_y > geom.py1) {
    window_.global<Plot2DState>().set_hover_coord_text("");
    notifyRadialHover("", std::nullopt);
    return;
  }

  const auto x_scale = computeXScale(*hist, config);
  const auto y_scale = computeYScale(*hist, config);
  auto [d_x, d_y] = correlation::plotters::detail::screenToData(mouse_x, mouse_y, width, height,
                                                                config, x_scale, y_scale);
  window_.global<Plot2DState>().set_hover_coord_text(slint::SharedString(std::format("X: {:.4g}  Y: {:.4g}", d_x, d_y)));
  notifyRadialHover(name, d_x);
}

void PlotController::notifyRadialHover(std::string_view plot_name,
                                       std::optional<double> data_x) const {
  if (structure_3d_controller_ == nullptr) {
    return;
  }
  if (window_.get_preview_active_tab() != 2 || !data_x.has_value() || *data_x <= 0.0) {
    structure_3d_controller_->setRadialBrushDistance(std::nullopt);
    return;
  }
  const auto metric_opt = histogramKeyToMetric(plot_name);
  const bool is_radial = (metric_opt == correlation::analysis::DistributionMetric::RDF) ||
                         plot_name == "G_r" || plot_name == "J_r" || plot_name == "H_r" ||
                         plot_name == "g_r_unweighted";
  structure_3d_controller_->setRadialBrushDistance(is_radial ? data_x : std::nullopt);
}

void PlotController::requestPlotUpdate(int index, bool immediate) {
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    window_.global<Plot2DState>().set_is_radial_plot_active(false);
    return;
  }

  const std::string &name = available_plot_keys_[index];
  const auto active_metric_opt = histogramKeyToMetric(name);
  const bool is_radial_plot =
      (active_metric_opt == correlation::analysis::DistributionMetric::RDF) || name == "G_r" ||
      name == "J_r" || name == "H_r" || name == "g_r_unweighted";
  window_.global<Plot2DState>().set_is_radial_plot_active(is_radial_plot);

  if (name == "2D Phase Heatmap") {
    window_.set_preview_dual_left_view(4);
    if (structure_3d_controller_ != nullptr) {
      structure_3d_controller_->setPhase2DMode(true);
      structure_3d_controller_->setPhaseSearchEnabled(true);
    }
    active_plot_index_ = index;
    if (window_.global<Plot2DState>().get_selected_plot_index() != index) {
      window_.global<Plot2DState>().set_selected_plot_index(index);
    }
    return;
  }

  if (window_.get_preview_active_tab() == 2) {
    if (const auto metric_opt = histogramKeyToMetric(name); metric_opt.has_value()) {
      constexpr std::array<int, 4> K_METRIC_TO_TAB{0, 2, 1, 3}; // RDF=0, PAD=2, SQ=1, XRD=3
      window_.set_preview_dual_left_view(K_METRIC_TO_TAB.at(static_cast<std::size_t>(*metric_opt)));
    }
  }

  if (active_plot_index_ != index) {
    active_plot_index_ = index;
    syncMetricSettingsToUI(index);
  }

  const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const correlation::plotters::PlotConfig config = buildPlotConfigFromUI();
  correlation::plotters::HoverInfo hover;
  hover.active =
      false; // Retired in interactive mode: Slint renders hardware-accelerated crosshairs
  hover.mouse_x = last_mouse_x_;
  hover.mouse_y = last_mouse_y_;
  hover.widget_width = last_plot_width_;
  hover.widget_height = last_plot_height_;

  const std::size_t pinned_runs_count = series_manager_.getPinnedRunsCount();
  const std::size_t current_frame =
      static_cast<std::size_t>(std::max(0, window_.global<Structure3DState>().get_structure_3d_current_frame()));
  if (!immediate && pipeline_.isCacheHit(index, config, hover, pinned_runs_count, current_frame)) {
    return;
  }

  RenderTask task;
  task.index = index;
  task.active_frame = current_frame;
  task.active_hist = *hist;
  task.config = config;
  task.config.show_difference_curve = series_manager_.shouldShowDifference();
  task.hover = hover;
  task.ashcroft_weights = dispatcher_.getAshcroftWeights();
  task.curve_visibility = series_manager_.getCurveVisibilityMap();
  task.custom_curve_colors = series_manager_.getAssignedCurveColors();
  task.pinned_runs_count = pinned_runs_count;

  applyDualViewOverlay(task, name, current_frame);

  const int active_tab = window_.get_preview_active_tab();
  if (name != last_table_key_ || current_frame != last_table_frame_ ||
      active_tab != last_table_tab_) {
    updateTableData(&task.active_hist);
    updateCurveToggleItems(&task.active_hist);
    last_table_key_ = name;
    last_table_frame_ = current_frame;
    last_table_tab_ = active_tab;
  }
  task.custom_curve_colors = series_manager_.getAssignedCurveColors();

  correlation::plotters::LabeledHistogram current_entry;
  current_entry.label = "Current";
  task.comparison_hists.push_back(std::move(current_entry));
  for (const auto &pinned_run : series_manager_.getPinnedRuns()) {
    const auto hist_it = pinned_run.histograms.find(name);
    if (hist_it != pinned_run.histograms.end()) {
      const bool vis = series_manager_.isCurveVisible(pinned_run.label, true);
      correlation::plotters::LabeledHistogram pinned_entry;
      pinned_entry.label = pinned_run.label;
      pinned_entry.hist = &hist_it->second;
      pinned_entry.style.visible = vis;
      task.comparison_hists.push_back(std::move(pinned_entry));
    }
  }

  if (window_.global<Plot2DState>().get_selected_plot_index() != index) {
    window_.global<Plot2DState>().set_selected_plot_index(index);
  }

  pipeline_.submitTask(std::move(task));
}

void PlotController::applyDualViewOverlay(RenderTask &task, const std::string &name,
                                          std::size_t current_frame) const {
  if (window_.get_preview_active_tab() != 2) {
    return;
  }

  std::shared_ptr<const analysis::PerFrameDistributionStore> store;
  if (structure_3d_controller_ != nullptr) {
    store = structure_3d_controller_->distributionStore();
  }
  if (!store && dispatcher_.getDistributionFunctions() != nullptr) {
    store = dispatcher_.getDistributionFunctions()->getPerFrameStore();
  }
  if (!store) {
    return;
  }

  const auto metric_opt = histogramKeyToMetric(name);
  if (!metric_opt.has_value() || !store->hasData(*metric_opt)) {
    return;
  }

  const auto metric = *metric_opt;
  if (!store->hasFrame(metric, current_frame) && trajectory_loader_ != nullptr &&
      trajectory_loader_->trajectoryShared() != nullptr) {
    dispatcher_.bindPerFrameTrajectory(trajectory_loader_->trajectoryShared());
  }
  store->ensureFrame(current_frame);

  const auto &bins = store->getBins(metric);
  const auto &mean_curve = store->getMeanCurve(metric);
  const auto &frame_curve = store->getFrameCurve(metric, current_frame);

  if (bins.empty() || mean_curve.empty() || frame_curve.empty()) {
    return;
  }

  task.active_frame = current_frame;
  task.active_hist.bins = bins;
  task.active_hist.partials.clear();
  task.active_hist.smoothed_partials.clear();

  const std::string mean_label = "Ensemble Mean";
  const std::string frame_label = store->isFrameInMean(current_frame)
                                      ? std::format("Frame {}", current_frame + 1)
                                      : std::format("Frame {} (outside mean)", current_frame + 1);

  task.active_hist.partials[mean_label] = mean_curve;
  task.active_hist.partials[frame_label] = frame_curve;

  task.curve_visibility.clear();
  task.curve_visibility[mean_label] = true;
  task.curve_visibility[frame_label] = true;
}

void PlotController::updateTableData(const correlation::analysis::Histogram *hist) {
  const auto model = PlotTableFormatter::formatTable(hist);
  window_.global<Plot2DState>().set_table_headers(model.headers);
  window_.global<Plot2DState>().set_table_rows(model.rows);
}

void PlotController::handleSetCurveColor(int curve_id, const slint::SharedString &color_hex) {
  series_manager_.setCustomColor(curve_id, std::string(color_hex.data()));
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::updateCurveToggleItems(const correlation::analysis::Histogram *hist) {
  const auto active_config = buildPlotConfigFromUI();
  window_.global<Plot2DState>().set_curve_toggle_items(
      series_manager_.generateToggleItems(hist, active_config, dispatcher_.getAshcroftWeights()));
}

void PlotController::handleSavePlot() {
  const int index = window_.global<Plot2DState>().get_selected_plot_index();
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string name = available_plot_keys_[index];
  const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto pinned_runs = series_manager_.getPinnedRuns();
  const std::vector<PinnedRun> pinned_vec(pinned_runs.begin(), pinned_runs.end());

  export_manager_.exportPlotAsync(options_.output_file_base, name, hist, config, pinned_vec,
                                  dispatcher_.getAshcroftWeights(),
                                  [this](const std::string &status) {
                                    window_.set_analysis_status_text(slint::SharedString(status));
                                  });
}

void PlotController::handleCopyPlotToClipboard() {
  const int index = window_.global<Plot2DState>().get_selected_plot_index();
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string name = available_plot_keys_[index];
  const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto pinned_runs = series_manager_.getPinnedRuns();

  std::string svg_markup;
  if (pinned_runs.empty()) {
    svg_markup = correlation::plotters::renderHistogramAsSvg(
        *hist, config, correlation::plotters::HoverInfo(), dispatcher_.getAshcroftWeights(),
        series_manager_.getCurveVisibilityMap(), series_manager_.getCustomColors());
  } else {
    std::vector<correlation::plotters::LabeledHistogram> datasets;
    datasets.reserve(pinned_runs.size() + 1);
    datasets.push_back({.label = "Current", .hist = hist});
    for (const auto &pinned_run : pinned_runs) {
      const auto hist_it = pinned_run.histograms.find(name);
      if (hist_it != pinned_run.histograms.end()) {
        datasets.push_back({.label = pinned_run.label, .hist = &hist_it->second});
      }
    }
    const std::string key = PlotExportService::getComparisonKey(hist);
    svg_markup = correlation::plotters::renderComparisonSvg(datasets, key, config,
                                                            correlation::plotters::HoverInfo{});
  }

  if (!svg_markup.empty()) {
    window_.set_clipboard_payload(slint::SharedString(svg_markup));
    window_.invoke_copy_clipboard_to_system();
    window_.set_analysis_status_text("Plot SVG vector markup copied to clipboard.");
  }
}

void PlotController::handlePinRun() {
  const auto &hists = dispatcher_.getHistograms();
  if (hists.empty()) {
    return;
  }

  series_manager_.pinCurrentRun(hists);
  window_.global<Plot2DState>().set_pinned_runs_count(static_cast<int>(series_manager_.getPinnedRunsCount()));

  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleClearPinnedRuns() {
  series_manager_.clearPinnedRuns();
  window_.global<Plot2DState>().set_pinned_runs_count(0);

  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleToggleCurveVisibility(int curve_id, bool visible) {
  series_manager_.setCurveVisible(curve_id, visible);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleToggleAllCurves(bool visible) {
  series_manager_.setAllCurvesVisible(visible);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleFilterCurves(const slint::SharedString &filter_text) {
  series_manager_.setFilterText(std::string_view(filter_text.data(), filter_text.size()));
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0 && std::cmp_less(current_idx, available_plot_keys_.size())) {
    const std::string &name = available_plot_keys_[current_idx];
    const correlation::analysis::Histogram *hist = dispatcher_.getHistogram(name);
    if (hist != nullptr) {
      updateCurveToggleItems(hist);
    }
  }
}

void PlotController::handleInvertCurveVisibility() {
  series_manager_.invertCurveVisibility();
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleToggleDifferencePlot(bool show_difference) {
  series_manager_.setShowDifference(show_difference);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::handleZoomRect(float start_x, float start_y, float end_x, float end_y) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  viewport_navigator_.applyZoomRect(start_x, start_y, end_x, end_y, last_plot_width_,
                                    last_plot_height_, *hist, config);

  syncZoomLimitsToSettings(current_idx);
  window_.global<Plot2DState>().set_has_active_zoom(viewport_navigator_.hasActiveZoom());
  requestPlotUpdate(current_idx, true);
}

void PlotController::handlePan(float delta_x, float delta_y) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  viewport_navigator_.applyPan(delta_x, delta_y, last_mouse_x_, last_mouse_y_, last_plot_width_,
                               last_plot_height_, *hist, config);

  syncZoomLimitsToSettings(current_idx);
  window_.global<Plot2DState>().set_has_active_zoom(viewport_navigator_.hasActiveZoom());
  requestPlotUpdate(current_idx, true);
}

void PlotController::handleWheelZoom(float mouse_x, float mouse_y, float delta) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  viewport_navigator_.applyWheelZoom(mouse_x, mouse_y, delta, last_plot_width_, last_plot_height_,
                                     *hist, config);

  syncZoomLimitsToSettings(current_idx);
  window_.global<Plot2DState>().set_has_active_zoom(viewport_navigator_.hasActiveZoom());
  requestPlotUpdate(current_idx, true);
}

void PlotController::handleResetZoom() {
  viewport_navigator_.resetZoom();
  window_.global<Plot2DState>().set_has_active_zoom(false);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    auto &settings = metric_settings_[current_idx];
    settings.auto_x = true;
    settings.manual_x_min = std::nullopt;
    settings.manual_x_max = std::nullopt;
    settings.auto_y = true;
    settings.manual_y_min = std::nullopt;
    settings.manual_y_max = std::nullopt;
    syncMetricSettingsToUI(current_idx);
    syncSettingsTo3DHUD(current_idx, settings);
    pipeline_.invalidateCache();
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::syncZoomLimitsToSettings(int current_idx) {
  if (current_idx < 0) {
    return;
  }
  const auto limits = viewport_navigator_.limits();
  auto &settings = metric_settings_[current_idx];
  if (limits.x_min.has_value() || limits.x_max.has_value()) {
    settings.auto_x = false;
    settings.manual_x_min = limits.x_min;
    settings.manual_x_max = limits.x_max;
  }
  if (limits.y_min.has_value() || limits.y_max.has_value()) {
    settings.auto_y = false;
    settings.manual_y_min = limits.y_min;
    settings.manual_y_max = limits.y_max;
  }
  syncMetricSettingsToUI(current_idx);
  syncSettingsTo3DHUD(current_idx, settings);
}

void PlotController::handleAddMarkerAt(float click_x, float click_y, bool is_vertical) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr || hist->bins.empty()) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto [d_x, d_y] = PlotViewportNavigator::screenToData(click_x, click_y, last_plot_width_,
                                                              last_plot_height_, *hist, config);

  const real_t val = is_vertical ? d_x : d_y;
  marker_manager_.addMarker(val, is_vertical);

  window_.global<Plot2DState>().set_markers_count(static_cast<int>(marker_manager_.markersCount()));
  requestPlotUpdate(current_idx, true);
}

void PlotController::handleAddMarker(bool is_vertical) {
  handleAddMarkerAt(last_mouse_x_, last_mouse_y_, is_vertical);
}

void PlotController::handleClearMarkers() {
  marker_manager_.clearMarkers();
  window_.global<Plot2DState>().set_markers_count(0);
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx >= 0) {
    requestPlotUpdate(current_idx, true);
  }
}

void PlotController::resetPlotState() noexcept {
  series_manager_.reset();
  viewport_navigator_.resetZoom();
  marker_manager_.clearMarkers();
  tagged_peaks_.clear();
  next_peak_id_ = 1;
  last_table_key_.clear();
  last_table_frame_ = std::numeric_limits<std::size_t>::max();
  last_table_tab_ = -1;
  pipeline_.invalidateCache();
  slint::invoke_from_event_loop([this, alive = alive_] {
    if (!alive->load(std::memory_order_acquire)) {
      return;
    }
    window_.global<Plot2DState>().set_pinned_runs_count(0);
    window_.global<Plot2DState>().set_has_active_zoom(false);
    window_.global<Plot2DState>().set_markers_count(0);
    window_.global<Plot2DState>().set_hover_coord_text("");
    updateTaggedPeakPixels();
    const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
    if (current_idx >= 0) {
      requestPlotUpdate(current_idx, true);
    }
  });
}

void PlotController::syncMetricSettingsToUI(int index) {
  if (index < 0) {
    return;
  }
  auto &settings = metric_settings_[index];
  ::PlotAxisSettings ui_settings;
  ui_settings.auto_x = settings.auto_x;
  ui_settings.x_min = settings.manual_x_min.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_x_min))
                          : slint::SharedString("");
  ui_settings.x_max = settings.manual_x_max.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_x_max))
                          : slint::SharedString("");
  ui_settings.auto_y = settings.auto_y;
  ui_settings.y_min = settings.manual_y_min.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_y_min))
                          : slint::SharedString("");
  ui_settings.y_max = settings.manual_y_max.has_value()
                          ? slint::SharedString(std::format("{:.4g}", *settings.manual_y_max))
                          : slint::SharedString("");
  ui_settings.auto_ticks = settings.auto_ticks;
  ui_settings.x_major_step = settings.x_major_step > static_cast<real_t>(0.0)
                                 ? slint::SharedString(std::format("{:.4g}", settings.x_major_step))
                                 : slint::SharedString("");
  ui_settings.y_major_step = settings.y_major_step > static_cast<real_t>(0.0)
                                 ? slint::SharedString(std::format("{:.4g}", settings.y_major_step))
                                 : slint::SharedString("");
  ui_settings.minor_subdivisions = settings.minor_subdivisions;
  ui_settings.y_log_scale = settings.y_log_scale;
  ui_settings.show_major_grid = settings.show_major_grid;
  ui_settings.show_minor_grid = settings.show_minor_grid;
  ui_settings.line_width = slint::SharedString(std::format("{:.1f}", settings.line_width));

  window_.global<Plot2DState>().set_axis_settings(ui_settings);
}

void PlotController::syncSettingsTo3DHUD(
    int index, const correlation::plotters::MetricPlotSettings &settings) {
  if (structure_3d_controller_ == nullptr || index < 0 ||
      std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[index];
  std::optional<analysis::DistributionMetric> metric;
  if (name == "g_r" || name.contains("g_r") || name.contains("Pair Distribution") ||
      name.contains("Radial Distribution") || name.contains("g(r)") || name.contains("RDF")) {
    metric = analysis::DistributionMetric::RDF;
  } else if (name == "PAD" || name.contains("PAD") || name.contains("Planar Angle") ||
             name.contains("theta")) {
    metric = analysis::DistributionMetric::PAD;
  } else if (name == "S_q" || name.contains("S_q") || name.contains("Structure Factor") ||
             name.contains("S(Q)") || name.contains("SQ")) {
    metric = analysis::DistributionMetric::SQ;
  }

  if (metric.has_value()) {
    const render3d::MiniPlotConfig mini_cfg{
        .manual_x_min = settings.auto_x ? std::nullopt : settings.manual_x_min,
        .manual_x_max = settings.auto_x ? std::nullopt : settings.manual_x_max,
        .manual_y_min = settings.auto_y ? std::nullopt : settings.manual_y_min,
        .manual_y_max = settings.auto_y ? std::nullopt : settings.manual_y_max,
        .y_log_scale = settings.y_log_scale,
    };
    structure_3d_controller_->setMetricPlotLimits(*metric, mini_cfg);
  }
}

namespace {

void parseXAxisSettings(const ::PlotAxisSettings &ui_settings,
                        correlation::plotters::MetricPlotSettings &settings) {
  const std::string_view x_min_sv(ui_settings.x_min.data(),
                                  ui_settings.x_min.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.x_min.data())
                                      : 0);
  const std::string_view x_max_sv(ui_settings.x_max.data(),
                                  ui_settings.x_max.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.x_max.data())
                                      : 0);
  const bool has_manual_x = !x_min_sv.empty() || !x_max_sv.empty();
  settings.auto_x = has_manual_x ? false : ui_settings.auto_x;

  if (!settings.auto_x) {
    settings.manual_x_min =
        !x_min_sv.empty()
            ? std::optional<real_t>(safeParse<real_t>(ui_settings.x_min, static_cast<real_t>(0.0)))
            : std::nullopt;
    settings.manual_x_max =
        !x_max_sv.empty()
            ? std::optional<real_t>(safeParse<real_t>(ui_settings.x_max, static_cast<real_t>(10.0)))
            : std::nullopt;
    if (settings.manual_x_min.has_value() && settings.manual_x_max.has_value() &&
        *settings.manual_x_min >= *settings.manual_x_max) {
      std::swap(settings.manual_x_min, settings.manual_x_max);
    }
  } else {
    settings.manual_x_min = std::nullopt;
    settings.manual_x_max = std::nullopt;
  }
}

void parseYAxisSettings(const ::PlotAxisSettings &ui_settings,
                        correlation::plotters::MetricPlotSettings &settings) {
  const std::string_view y_min_sv(ui_settings.y_min.data(),
                                  ui_settings.y_min.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.y_min.data())
                                      : 0);
  const std::string_view y_max_sv(ui_settings.y_max.data(),
                                  ui_settings.y_max.data() != nullptr
                                      ? std::char_traits<char>::length(ui_settings.y_max.data())
                                      : 0);
  const bool has_manual_y = !y_min_sv.empty() || !y_max_sv.empty();
  settings.auto_y = has_manual_y ? false : ui_settings.auto_y;

  if (!settings.auto_y) {
    settings.manual_y_min =
        !y_min_sv.empty()
            ? std::optional<real_t>(safeParse<real_t>(ui_settings.y_min, static_cast<real_t>(0.0)))
            : std::nullopt;
    settings.manual_y_max =
        !y_max_sv.empty()
            ? std::optional<real_t>(safeParse<real_t>(ui_settings.y_max, static_cast<real_t>(1.0)))
            : std::nullopt;
    if (settings.manual_y_min.has_value() && settings.manual_y_max.has_value() &&
        *settings.manual_y_min >= *settings.manual_y_max) {
      std::swap(settings.manual_y_min, settings.manual_y_max);
    }
  } else {
    settings.manual_y_min = std::nullopt;
    settings.manual_y_max = std::nullopt;
  }
}

void parseTickAndGridSettings(const ::PlotAxisSettings &ui_settings,
                              correlation::plotters::MetricPlotSettings &settings) {
  const std::string_view x_step_sv(
      ui_settings.x_major_step.data(),
      ui_settings.x_major_step.data() != nullptr
          ? std::char_traits<char>::length(ui_settings.x_major_step.data())
          : 0);
  const std::string_view y_step_sv(
      ui_settings.y_major_step.data(),
      ui_settings.y_major_step.data() != nullptr
          ? std::char_traits<char>::length(ui_settings.y_major_step.data())
          : 0);
  const bool has_manual_steps = !x_step_sv.empty() || !y_step_sv.empty();
  settings.auto_ticks = has_manual_steps ? false : ui_settings.auto_ticks;

  if (!settings.auto_ticks) {
    settings.x_major_step = safeParse<real_t>(ui_settings.x_major_step, static_cast<real_t>(0.0));
    settings.y_major_step = safeParse<real_t>(ui_settings.y_major_step, static_cast<real_t>(0.0));
  } else {
    settings.x_major_step = static_cast<real_t>(0.0);
    settings.y_major_step = static_cast<real_t>(0.0);
  }

  settings.minor_subdivisions = std::clamp(ui_settings.minor_subdivisions, 0, 5);
  settings.y_log_scale = ui_settings.y_log_scale;
  settings.show_major_grid = ui_settings.show_major_grid;
  settings.show_minor_grid = ui_settings.show_minor_grid;
}

} // namespace

void PlotController::handleApplyAxisSettings() {
  if (active_plot_index_ < 0) {
    active_plot_index_ = window_.global<Plot2DState>().get_selected_plot_index();
  }
  if (active_plot_index_ < 0) {
    return;
  }
  const auto ui_settings = window_.global<Plot2DState>().get_axis_settings();
  auto &settings = metric_settings_[active_plot_index_];

  parseXAxisSettings(ui_settings, settings);
  parseYAxisSettings(ui_settings, settings);
  parseTickAndGridSettings(ui_settings, settings);

  const auto export_cfg = window_.get_export_config();
  const auto export_lw = safeParse<real_t>(export_cfg.line_width, static_cast<real_t>(0.0));
  if (export_lw > static_cast<real_t>(0.0)) {
    settings.line_width = export_lw;
  }

  viewport_navigator_.setLimits({
      .x_min = settings.manual_x_min,
      .x_max = settings.manual_x_max,
      .y_min = settings.manual_y_min,
      .y_max = settings.manual_y_max,
  });

  syncMetricSettingsToUI(active_plot_index_);
  syncSettingsTo3DHUD(active_plot_index_, settings);
  pipeline_.invalidateCache();
  requestPlotUpdate(active_plot_index_, true);
}

void PlotController::handleResetAxisSettings() {
  if (active_plot_index_ < 0) {
    return;
  }
  metric_settings_[active_plot_index_] = correlation::plotters::MetricPlotSettings{};
  syncMetricSettingsToUI(active_plot_index_);
  viewport_navigator_.resetZoom();
  syncSettingsTo3DHUD(active_plot_index_, metric_settings_[active_plot_index_]);
  pipeline_.invalidateCache();
  requestPlotUpdate(active_plot_index_, true);
}

void PlotController::handleSetCurveWidth(const slint::SharedString &width_str) {
  const auto curve_width = safeParse<real_t>(width_str, static_cast<real_t>(3.0));
  if (curve_width <= static_cast<real_t>(0.0)) {
    return;
  }
  if (active_plot_index_ >= 0) {
    metric_settings_[active_plot_index_].line_width = curve_width;
  }
  pipeline_.invalidateCache();
  if (active_plot_index_ >= 0) {
    requestPlotUpdate(active_plot_index_, true);
  }
}

void PlotController::handleTagPeakAt(float click_x, float click_y) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto [data_x, data_y] = PlotViewportNavigator::screenToData(
      click_x, click_y, last_plot_width_, last_plot_height_, *hist, config);

  const auto [curve_name, y_vals] = getActiveCurveData(*hist);
  if (y_vals.empty() || hist->bins.empty()) {
    return;
  }

  const auto number_density = getNumberDensity(trajectory_loader_, *hist, name);
  const bool is_radial = number_density.has_value();

  const auto detected = correlation::analysis::PeakIntegrationService::autoDetectPeakNear(
      hist->bins, y_vals, data_x, number_density, is_radial);
  if (!detected.has_value()) {
    window_.set_analysis_status_text("No peak detected near clicked position.");
    return;
  }

  TaggedPeakData peak_data{
      .id = next_peak_id_++,
      .curve_name = curve_name,
      .r_peak = detected->r_peak,
      .r_min = detected->r_min,
      .r_max = detected->r_max,
      .peak_height = detected->peak_height,
      .area = detected->area,
      .coordination_number = detected->coordination_number,
      .fwhm = detected->fwhm,
      .centroid = detected->centroid,
      .color_hex = "#0072b2",
  };
  if (detected->coordination_number.has_value()) {
    window_.set_analysis_status_text(slint::SharedString(
        std::format("Tagged Peak #{}: {:.2f} {} (CN: {:.2f})", peak_data.id, peak_data.r_peak,
                    hist->x_unit, *detected->coordination_number)));
  } else {
    window_.set_analysis_status_text(
        slint::SharedString(std::format("Tagged Peak #{}: {:.2f} {} (Area: {:.2f})", peak_data.id,
                                        peak_data.r_peak, hist->x_unit, detected->area)));
  }

  tagged_peaks_.push_back(std::move(peak_data));
  updateTaggedPeakPixels();
}

void PlotController::handleTagPeakRange(float start_x, float end_x) {
  const int current_idx = window_.global<Plot2DState>().get_selected_plot_index();
  if (current_idx < 0 || std::cmp_greater_equal(current_idx, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[current_idx];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto [d_start, unused1] = PlotViewportNavigator::screenToData(
      start_x, 0.0F, last_plot_width_, last_plot_height_, *hist, config);
  const auto [d_end, unused2] = PlotViewportNavigator::screenToData(
      end_x, 0.0F, last_plot_width_, last_plot_height_, *hist, config);

  const auto [curve_name, y_vals] = getActiveCurveData(*hist);
  if (y_vals.empty() || hist->bins.empty()) {
    return;
  }

  const auto number_density = getNumberDensity(trajectory_loader_, *hist, name);
  const bool is_radial = number_density.has_value();

  const auto res = correlation::analysis::PeakIntegrationService::integrateRange(
      hist->bins, y_vals, d_start, d_end, number_density, is_radial);
  if (res.area <= static_cast<real_t>(1e-6)) {
    return;
  }

  TaggedPeakData peak_data{
      .id = next_peak_id_++,
      .curve_name = curve_name,
      .r_peak = res.r_peak,
      .r_min = res.r_min,
      .r_max = res.r_max,
      .peak_height = res.peak_height,
      .area = res.area,
      .coordination_number = res.coordination_number,
      .fwhm = res.fwhm,
      .centroid = res.centroid,
      .color_hex = "#0072b2",
  };
  if (res.coordination_number.has_value()) {
    window_.set_analysis_status_text(slint::SharedString(
        std::format("Integrated Range [{:.2f} - {:.2f}]: CN = {:.2f}", peak_data.r_min,
                    peak_data.r_max, *res.coordination_number)));
  } else {
    window_.set_analysis_status_text(
        slint::SharedString(std::format("Integrated Range [{:.2f} - {:.2f}]: Area = {:.2f}",
                                        peak_data.r_min, peak_data.r_max, res.area)));
  }

  tagged_peaks_.push_back(std::move(peak_data));
  updateTaggedPeakPixels();
}

void PlotController::handleRemoveTaggedPeak(int idx) {
  std::erase_if(tagged_peaks_, [idx](const auto &tagged_peak) { return tagged_peak.id == idx; });
  updateTaggedPeakPixels();
}

void PlotController::handleClearTaggedPeaks() {
  tagged_peaks_.clear();
  updateTaggedPeakPixels();
  window_.set_analysis_status_text("Cleared all tagged peaks.");
}

void PlotController::handleExportTaggedPeaks() {
  if (tagged_peaks_.empty()) {
    window_.set_analysis_status_text("No tagged peaks to export.");
    return;
  }

  const std::string out_path = options_.output_file_base + "_tagged_peaks.csv";
  std::ofstream out(out_path);
  if (!out) {
    window_.set_analysis_status_text(
        slint::SharedString(std::format("Failed to open {} for writing.", out_path)));
    return;
  }

  out << "ID,Curve,r_peak,r_min,r_max,Peak_Height,Area,CN,FWHM,Centroid\n";
  for (const auto &tagged_peak : tagged_peaks_) {
    const std::string cn_str = tagged_peak.coordination_number.has_value()
                                   ? std::format("{:.4f}", *tagged_peak.coordination_number)
                                   : "N/A";
    out << std::format("{},{},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{},{:.4f},{:.4f}\n",
                       tagged_peak.id, tagged_peak.curve_name, tagged_peak.r_peak,
                       tagged_peak.r_min, tagged_peak.r_max, tagged_peak.peak_height,
                       tagged_peak.area, cn_str, tagged_peak.fwhm, tagged_peak.centroid);
  }
  window_.set_analysis_status_text(slint::SharedString(
      std::format("Exported {} tagged peaks to {}", tagged_peaks_.size(), out_path)));
}

void PlotController::updateTaggedPeakPixels() {
  if (tagged_peaks_.empty()) {
    window_.global<Plot2DState>().set_tagged_peaks(std::make_shared<slint::VectorModel<TaggedPeakRecord>>());
    return;
  }

  const int index = window_.global<Plot2DState>().get_selected_plot_index();
  if (index < 0 || std::cmp_greater_equal(index, available_plot_keys_.size())) {
    return;
  }
  const std::string &name = available_plot_keys_[index];
  const auto *hist = dispatcher_.getHistogram(name);
  if (hist == nullptr) {
    return;
  }

  const auto config = buildPlotConfigFromUI();
  const auto model = std::make_shared<slint::VectorModel<TaggedPeakRecord>>();

  for (const auto &data : tagged_peaks_) {
    const auto [screen_r_peak, screen_y_peak] = PlotViewportNavigator::dataToScreen(
        data.r_peak, data.peak_height, last_plot_width_, last_plot_height_, *hist, config);
    const auto [screen_r_min, unused_y_min] = PlotViewportNavigator::dataToScreen(
        data.r_min, 0.0, last_plot_width_, last_plot_height_, *hist, config);
    const auto [screen_r_max, unused_y_max] = PlotViewportNavigator::dataToScreen(
        data.r_max, 0.0, last_plot_width_, last_plot_height_, *hist, config);

    TaggedPeakRecord rec;
    rec.id = data.id;
    rec.curve_name = slint::SharedString(data.curve_name);
    rec.r_peak = slint::SharedString(std::format("{:.2f} {}", data.r_peak, hist->x_unit));
    rec.r_min = slint::SharedString(std::format("{:.2f}", data.r_min));
    rec.r_max = slint::SharedString(std::format("{:.2f}", data.r_max));
    rec.peak_height = slint::SharedString(std::format("{:.2f}", data.peak_height));
    rec.area = slint::SharedString(std::format("{:.2f}", data.area));
    if (data.coordination_number.has_value()) {
      rec.coordination_num = slint::SharedString(std::format("{:.2f}", *data.coordination_number));
    } else {
      rec.coordination_num = slint::SharedString("—");
    }
    rec.fwhm = slint::SharedString(std::format("{:.2f} {}", data.fwhm, hist->x_unit));
    rec.color_hex = slint::Color::from_argb_encoded(0xFF0072B2);
    rec.screen_r_peak = static_cast<float>(screen_r_peak);
    rec.screen_r_min = static_cast<float>(screen_r_min);
    rec.screen_r_max = static_cast<float>(screen_r_max);
    rec.screen_y_peak = static_cast<float>(screen_y_peak);
    rec.is_active = true;

    model->push_back(rec);
  }

  window_.global<Plot2DState>().set_tagged_peaks(model);
}

} // namespace correlation::app
