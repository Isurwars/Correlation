/**
 * @file RMCController.cpp
 * @brief Implementation of Slint MVVM ViewModel for Reverse Monte Carlo (RMC).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/RMCController.hpp"
#include "AppWindow.h"
#include "app/viewmodel/Structure3DController.hpp"
#include "inverse/io/TargetCurveLoader.hpp"
#include "inverse/state/RandomBoxPacker.hpp"
#include "physics/PhysicalData.hpp"

#include <nfd.h>
#include <slint.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <format>
#include <fstream>
#include <iomanip>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

namespace correlation::app {

namespace {

[[nodiscard]] double parseDoubleOr(std::string_view text, double fallback) noexcept {
  try {
    const std::string str(text);
    const double val = std::stod(str);
    return std::isfinite(val) ? val : fallback;
  } catch (...) {
    return fallback;
  }
}

[[nodiscard]] std::vector<std::pair<std::string, std::size_t>>
parseCompositionString(std::string_view text) {
  std::vector<std::pair<std::string, std::size_t>> result;
  std::string normalized(text);
  std::ranges::replace(normalized, ',', ' ');
  std::istringstream iss(normalized);
  std::string token;
  while (iss >> token) {
    const auto colon = token.find(':');
    if (colon == std::string::npos || colon == 0 || colon + 1 >= token.size()) {
      continue;
    }
    const std::string sym = token.substr(0, colon);
    try {
      const auto count = static_cast<std::size_t>(std::stoul(token.substr(colon + 1)));
      if (count > 0) {
        result.emplace_back(sym, count);
      }
    } catch (...) {
      continue;
    }
  }
  return result;
}

[[nodiscard]] bool writeExtendedXyz(const std::string &path, const core::Cell &cell) {
  std::ofstream out(path);
  if (!out.is_open()) {
    return false;
  }
  const auto &lat = cell.latticeVectors();
  out << cell.atomCount() << "\n";
  out << std::fixed << std::setprecision(8) << "Lattice=\"" << lat[0].x() << " " << lat[0].y()
      << " " << lat[0].z() << " " << lat[1].x() << " " << lat[1].y() << " " << lat[1].z() << " "
      << lat[2].x() << " " << lat[2].y() << " " << lat[2].z()
      << "\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\n";
  for (const auto &atom : cell.atomSpan()) {
    const auto &pos = atom.position();
    out << atom.element().symbol << " " << pos.x() << " " << pos.y() << " " << pos.z() << "\n";
  }
  return out.good();
}

[[nodiscard]] std::string formatCompositionFromCell(const core::Cell &cell) {
  const auto &elements = cell.elements();
  std::vector<std::size_t> counts(elements.size(), 0);
  for (const auto &atom : cell.atomSpan()) {
    const int elem_id = atom.elementId();
    if (elem_id >= 0 && static_cast<std::size_t>(elem_id) < counts.size()) {
      ++counts[static_cast<std::size_t>(elem_id)];
    }
  }
  std::string out;
  for (std::size_t idx = 0; idx < elements.size(); ++idx) {
    if (counts[idx] == 0) {
      continue;
    }
    if (!out.empty()) {
      out += ',';
    }
    out += std::format("{}:{}", elements[idx].symbol, counts[idx]);
  }
  return out;
}

[[nodiscard]] double estimateRMinFromHistogram(const analysis::Histogram *gr_hist,
                                               const core::Cell &cell) {
  if (gr_hist != nullptr) {
    const auto iter = gr_hist->partials.find("Total");
    if (iter != gr_hist->partials.end() && iter->second.size() == gr_hist->bins.size()) {
      for (std::size_t idx = 0; idx < gr_hist->bins.size(); ++idx) {
        if (static_cast<double>(iter->second[idx]) > 0.05) {
          return std::max(0.8, 0.99 * static_cast<double>(gr_hist->bins[idx]));
        }
      }
    }
  }
  double min_cov = 1.2;
  bool found = false;
  for (const auto &elem : cell.elements()) {
    try {
      const auto rad = static_cast<double>(physics::getCovalentRadius(elem.symbol));
      min_cov = found ? std::min(min_cov, rad) : rad;
      found = true;
    } catch (...) {
      continue;
    }
  }
  return std::max(0.8, 1.5 * min_cov);
}

[[nodiscard]] double estimateBondCutoffFromCell(const core::Cell &cell) {
  double max_cov = 1.2;
  bool found = false;
  for (const auto &elem : cell.elements()) {
    try {
      const auto rad = static_cast<double>(physics::getCovalentRadius(elem.symbol));
      max_cov = found ? std::max(max_cov, rad) : rad;
      found = true;
    } catch (...) {
      continue;
    }
  }
  return std::max(2.0, 2.5 * max_cov);
}

void applyRadialImportanceWeighting(inverse::TargetCurve &curve) {
  if (curve.y.empty()) {
    return;
  }
  const auto peak_it = std::ranges::max_element(curve.y);
  const auto peak_idx = static_cast<std::size_t>(std::distance(curve.y.begin(), peak_it));
  if (curve.sigma.size() != curve.y.size()) {
    curve.sigma.assign(curve.y.size(), 1.0);
  }
  for (std::size_t idx = 0; idx < peak_idx; ++idx) {
    if (curve.y[idx] < 0.05) {
      curve.sigma[idx] = std::min(curve.sigma[idx], 0.25);
    }
  }
  if (curve.x.size() == curve.y.size() && curve.x[peak_idx] > 1e-6) {
    const double r_peak = curve.x[peak_idx];
    for (std::size_t idx = peak_idx + 1; idx < curve.y.size(); ++idx) {
      if (curve.x[idx] > 1e-6) {
        const double radial_sigma = std::clamp(r_peak / curve.x[idx], 0.25, 1.0);
        curve.sigma[idx] = std::min(curve.sigma[idx], radial_sigma);
      }
    }
  }
}

void normalizeCurveToR2Scale(inverse::TargetCurve &curve) noexcept {
  double sum_sq = 0.0;
  for (const double val : curve.y) {
    sum_sq += val * val;
  }
  if (sum_sq > 1e-12) {
    curve.weight = 1.0 / sum_sq;
  } else {
    curve.weight = 1.0;
  }
}

[[nodiscard]] double readActiveBondCutoffFromUi(const ::AppWindow &window, const core::Cell &cell) {
  if (const auto model = window.get_bond_cutoffs(); model != nullptr && model->row_count() > 0) {
    double max_cut = 0.0;
    for (std::size_t idx = 0; idx < model->row_count(); ++idx) {
      if (const auto row = model->row_data(idx); row.has_value()) {
        const double val = parseDoubleOr(std::string_view(row->max_distance), 0.0);
        max_cut = std::max(max_cut, val);
      }
    }
    if (max_cut > 0.5) {
      return max_cut;
    }
  }
  return estimateBondCutoffFromCell(cell);
}

[[nodiscard]] std::vector<real_t> toRealVector(const std::vector<double> &src) {
  std::vector<real_t> out(src.size(), static_cast<real_t>(0.0));
  for (std::size_t idx = 0; idx < src.size(); ++idx) {
    out[idx] = static_cast<real_t>(src[idx]);
  }
  return out;
}

[[nodiscard]] std::vector<double> makeUniformGrid(double start_half_step, double step,
                                                  std::size_t count) {
  std::vector<double> bins(count, 0.0);
  for (std::size_t idx = 0; idx < count; ++idx) {
    bins[idx] = start_half_step + (static_cast<double>(idx) * step);
  }
  return bins;
}

void populateSqConfig(inverse::IncrementalSQConfig &sq_cfg,
                      const std::vector<inverse::TargetCurve> &sq_targets) {
  if (sq_targets.empty() || sq_targets.front().x.size() < 2) {
    return;
  }
  const auto &q_axis = sq_targets.front().x;
  const double raw_dq = std::abs(q_axis[1] - q_axis[0]);
  const double q_bin_w = std::max(0.05, raw_dq);
  const double q_min = std::max(0.0, q_axis.front() - (0.5 * raw_dq));
  const double q_max = std::min(20.0, std::max(q_min + q_bin_w, q_axis.back() + (0.5 * raw_dq)));
  const auto num_q =
      std::max<std::size_t>(1, static_cast<std::size_t>(std::floor((q_max - q_min) / q_bin_w)));
  const auto sq_bins = makeUniformGrid(q_min + (0.5 * q_bin_w), q_bin_w, num_q);

  sq_cfg.q_min = q_min;
  sq_cfg.q_max = q_max;
  sq_cfg.q_bin_width = q_bin_w;
  sq_cfg.use_lorch = true;
  for (const auto &raw_sq : sq_targets) {
    if (auto resampled = inverse::resampleTargetCurve(raw_sq, sq_bins); resampled.has_value()) {
      normalizeCurveToR2Scale(*resampled);
      sq_cfg.targets.push_back(std::move(*resampled));
    }
  }
}

void populateXrdConfig(inverse::IncrementalXRDConfig &xrd_cfg,
                       const std::vector<inverse::TargetCurve> &xrd_targets, double lambda) {
  if (xrd_targets.empty() || xrd_targets.front().x.size() < 2) {
    return;
  }
  const auto &t_axis = xrd_targets.front().x;
  const double raw_dt = std::abs(t_axis[1] - t_axis[0]);
  const double bin_w = std::max(0.25, raw_dt);
  const double t_min = std::clamp(t_axis.front() - (0.5 * raw_dt), 0.0, 179.0);
  const double t_max =
      std::clamp(std::max(t_min + bin_w, t_axis.back() + (0.5 * raw_dt)), t_min + bin_w, 180.0);
  const auto num_t =
      std::max<std::size_t>(1, static_cast<std::size_t>(std::floor((t_max - t_min) / bin_w)));
  const auto xrd_bins = makeUniformGrid(t_min + (0.5 * bin_w), bin_w, num_t);

  xrd_cfg.lambda = (lambda > 0.0) ? lambda : 1.5406;
  xrd_cfg.theta_min = t_min;
  xrd_cfg.theta_max = t_max;
  xrd_cfg.bin_width = bin_w;
  xrd_cfg.use_lorch = true;
  for (const auto &raw_xrd : xrd_targets) {
    if (auto resampled = inverse::resampleTargetCurve(raw_xrd, xrd_bins); resampled.has_value()) {
      normalizeCurveToR2Scale(*resampled);
      xrd_cfg.targets.push_back(std::move(*resampled));
    }
  }
}

} // namespace

RMCController::RMCController(::AppWindow &window, TrajectoryLoader &loader,
                             AnalysisDispatcher &dispatcher,
                             Structure3DController *structure_3d_controller)
    : window_(window), loader_(loader), dispatcher_(dispatcher),
      structure_3d_controller_(structure_3d_controller) {}

RMCController::~RMCController() {
  alive_->store(false, std::memory_order_release);
  handleStop();
}

void RMCController::registerCallbacks() {
  const auto &rmc = window_.global<RMCState>();
  rmc.on_rmc_use_active_analysis([this] { handleUseActiveAnalysis(); });
  rmc.on_rmc_suggest_from_loaded([this] { handleSuggestFromLoaded(); });
  rmc.on_rmc_load_pdf_target([this] { handleLoadPdfTarget(); });
  rmc.on_rmc_load_pad_target([this] { handleLoadPadTarget(); });
  rmc.on_rmc_pack_random_box([this] { handlePackRandomBox(); });
  rmc.on_rmc_start([this] { handleStart(); });
  rmc.on_rmc_stop([this] { handleStop(); });
  rmc.on_rmc_reset([this] { handleReset(); });
  rmc.on_rmc_update_weights([this] { handleUpdateWeights(); });
  rmc.on_rmc_export_best_cell([this] { handleExportBestCell(); });
}

void RMCController::publishStatusMessage(const std::string &message) {
  const auto &rmc = window_.global<RMCState>();
  auto status = rmc.get_status();
  status.status_message = slint::SharedString(message);
  rmc.set_status(status);
}

void RMCController::syncTargetSummaryToUi() {
  std::size_t pdf_count = 0;
  std::size_t pad_count = 0;
  std::size_t sq_count = 0;
  std::size_t xrd_count = 0;
  {
    const std::scoped_lock lock(state_mutex_);
    pdf_count = pdf_targets_.size();
    pad_count = pad_targets_.size();
    sq_count = sq_targets_.size();
    xrd_count = xrd_targets_.size();
  }
  const auto &rmc = window_.global<RMCState>();
  auto status = rmc.get_status();
  status.has_targets = (pdf_count > 0 || pad_count > 0 || sq_count > 0 || xrd_count > 0);
  status.target_summary = slint::SharedString(std::format(
      "Targets: {} PDF, {} PAD, {} S(Q), {} XRD", pdf_count, pad_count, sq_count, xrd_count));
  rmc.set_status(status);
}

void RMCController::handleUseActiveAnalysis() {
  const auto *gr_hist = dispatcher_.getHistogram("g_r");
  const auto *pad_hist = dispatcher_.getHistogram("PAD");
  const auto *sq_hist = dispatcher_.getHistogram("S_q");
  const auto *xrd_hist = dispatcher_.getHistogram("XRD");
  if (gr_hist == nullptr && pad_hist == nullptr && sq_hist == nullptr && xrd_hist == nullptr) {
    publishStatusMessage("No g(r), PAD, S(Q), or XRD results available. Run an analysis first.");
    return;
  }

  const bool prefer_smoothed = window_.global<RMCState>().get_use_smoothed_targets();
  const std::vector<std::string> total_only = {"Total"};
  {
    const std::scoped_lock lock(state_mutex_);
    pdf_targets_.clear();
    pad_targets_.clear();
    sq_targets_.clear();
    xrd_targets_.clear();
    pair_weights_.clear();

    if (gr_hist != nullptr) {
      if (const auto loaded =
              inverse::loadTargetsFromHistogram(*gr_hist, total_only, 1.0, prefer_smoothed);
          loaded.has_value()) {
        pdf_targets_ = *loaded;
      }
      for (const auto &[key, val] : dispatcher_.getAshcroftWeights()) {
        pair_weights_[key] = static_cast<double>(val);
      }
    }
    if (pad_hist != nullptr) {
      if (const auto loaded =
              inverse::loadTargetsFromHistogram(*pad_hist, total_only, 1.0, prefer_smoothed);
          loaded.has_value()) {
        pad_targets_ = *loaded;
      }
    }
    if (sq_hist != nullptr) {
      if (const auto loaded =
              inverse::loadTargetsFromHistogram(*sq_hist, total_only, 1.0, prefer_smoothed);
          loaded.has_value()) {
        sq_targets_ = *loaded;
      }
    }
    if (xrd_hist != nullptr) {
      if (const auto loaded =
              inverse::loadTargetsFromHistogram(*xrd_hist, total_only, 1.0, prefer_smoothed);
          loaded.has_value()) {
        xrd_targets_ = *loaded;
      }
    }
  }

  syncTargetSummaryToUi();
  handleSuggestFromLoaded();
  publishStatusMessage(prefer_smoothed ? "Loaded smoothed active g(r), PAD, S(Q), and XRD targets."
                                       : "Loaded raw active g(r), PAD, S(Q), and XRD targets.");
}

void RMCController::handleSuggestFromLoaded() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrameCount() == 0) {
    publishStatusMessage("No structure loaded in Correlation to suggest from.");
    return;
  }

  const core::Cell &cell = traj->firstFrame();
  if (cell.isEmpty() || static_cast<double>(cell.volume()) <= 1e-9) {
    publishStatusMessage("Loaded structure is empty or has non-positive volume.");
    return;
  }

  const std::string comp = formatCompositionFromCell(cell);
  const double density = static_cast<double>(cell.atomCount()) / static_cast<double>(cell.volume());
  const auto *gr_hist = dispatcher_.getHistogram("g_r");
  const auto *pad_hist = dispatcher_.getHistogram("PAD");
  const double r_min = estimateRMinFromHistogram(gr_hist, cell);
  const double bond_cut = readActiveBondCutoffFromUi(window_, cell);

  const auto &rmc = window_.global<RMCState>();
  if (!comp.empty()) {
    rmc.set_pack_composition(slint::SharedString(comp));
  }
  rmc.set_pack_density(slint::SharedString(std::format("{:.5f}", density)));
  rmc.set_r_min(slint::SharedString(std::format("{:.2f}", r_min)));
  rmc.set_bond_cutoff(slint::SharedString(std::format("{:.2f}", bond_cut)));

  if (gr_hist != nullptr && gr_hist->bins.size() >= 2) {
    const double dr_bin =
        static_cast<double>(gr_hist->bins[1]) - static_cast<double>(gr_hist->bins[0]);
    const double r_max = static_cast<double>(gr_hist->bins.back()) + (0.5 * dr_bin);
    if (dr_bin > 0.0 && r_max > 0.0) {
      rmc.set_r_bin_width(slint::SharedString(std::format("{:.3g}", dr_bin)));
      rmc.set_r_max(slint::SharedString(std::format("{:.3g}", r_max)));
    }
  }
  if (pad_hist != nullptr && pad_hist->bins.size() >= 2) {
    const double d_theta =
        static_cast<double>(pad_hist->bins[1]) - static_cast<double>(pad_hist->bins[0]);
    if (d_theta > 0.0) {
      rmc.set_angle_bin_width(slint::SharedString(std::format("{:.3g}", d_theta)));
    }
  }

  publishStatusMessage(
      std::format("Suggested {} (ρ = {:.5f} at/Å³) — edit count & Pack, or Start.", comp, density));
}

void RMCController::handleLoadPdfTarget() {
  nfdchar_t *out_path = nullptr;
  const std::array<nfdfilteritem_t, 1> filters = {
      {{.name = "CSV / XY Data", .spec = "csv,xy,dat,txt"}}};
  if (NFD_OpenDialog(&out_path, filters.data(), 1, nullptr) != NFD_OKAY || out_path == nullptr) {
    return;
  }
  const std::string path_str(out_path);
  NFD_FreePath(out_path);

  const auto loaded = inverse::loadTargetFromFile(path_str, "Total", 1.0);
  if (!loaded.has_value()) {
    publishStatusMessage("PDF load failed: " + loaded.error().message);
    return;
  }
  {
    const std::scoped_lock lock(state_mutex_);
    pdf_targets_ = {*loaded};
  }
  syncTargetSummaryToUi();
  publishStatusMessage("Loaded external PDF target curve.");
}

void RMCController::handleLoadPadTarget() {
  nfdchar_t *out_path = nullptr;
  const std::array<nfdfilteritem_t, 1> filters = {
      {{.name = "CSV / XY Data", .spec = "csv,xy,dat,txt"}}};
  if (NFD_OpenDialog(&out_path, filters.data(), 1, nullptr) != NFD_OKAY || out_path == nullptr) {
    return;
  }
  const std::string path_str(out_path);
  NFD_FreePath(out_path);

  const auto loaded = inverse::loadTargetFromFile(path_str, "Total", 1.0);
  if (!loaded.has_value()) {
    publishStatusMessage("PAD load failed: " + loaded.error().message);
    return;
  }
  {
    const std::scoped_lock lock(state_mutex_);
    pad_targets_ = {*loaded};
  }
  syncTargetSummaryToUi();
  publishStatusMessage("Loaded external PAD target curve.");
}

void RMCController::handlePackRandomBox() {
  const auto &rmc = window_.global<RMCState>();
  const auto comp = parseCompositionString(std::string_view(rmc.get_pack_composition()));
  const double density = parseDoubleOr(std::string_view(rmc.get_pack_density()), 0.05);
  const double r_min = parseDoubleOr(std::string_view(rmc.get_r_min()), 1.8);

  if (comp.empty()) {
    publishStatusMessage("Invalid composition. Use format e.g. 'Si:64' or 'Si:32,O:64'.");
    return;
  }

  inverse::PackingSpec spec;
  spec.composition = comp;
  spec.number_density = density;
  spec.min_distances.assign(comp.size() * comp.size(), r_min);
  spec.seed = 2026;

  const auto packed = inverse::packRandomBox(spec);
  if (!packed.has_value()) {
    publishStatusMessage("Packing failed: " + packed.error().message);
    return;
  }

  {
    const std::scoped_lock lock(state_mutex_);
    initial_cell_ = *packed;
  }
  if (structure_3d_controller_ != nullptr) {
    structure_3d_controller_->setCell(*packed);
  }
  publishStatusMessage(std::format("Packed random box ({} atoms).", packed->atomCount()));
}

std::optional<core::Cell> RMCController::resolveInitialCell() {
  {
    const std::scoped_lock lock(state_mutex_);
    if (initial_cell_.has_value()) {
      return initial_cell_;
    }
  }
  const auto *traj = loader_.trajectory();
  if (traj != nullptr && traj->getFrameCount() > 0) {
    return traj->firstFrame();
  }
  return std::nullopt;
}

inverse::RMCConfig RMCController::buildConfigFromUi(std::size_t num_species) const {
  const auto &rmc = window_.global<RMCState>();
  const double r_max = std::max(1.0, parseDoubleOr(std::string_view(rmc.get_r_max()), 8.0));
  const double dr_bin = std::max(0.01, parseDoubleOr(std::string_view(rmc.get_r_bin_width()), 0.1));
  const double angle_bin =
      std::max(0.5, parseDoubleOr(std::string_view(rmc.get_angle_bin_width()), 2.0));
  const double r_min = std::max(0.0, parseDoubleOr(std::string_view(rmc.get_r_min()), 1.8));
  const double bond_cut =
      std::max(0.0, parseDoubleOr(std::string_view(rmc.get_bond_cutoff()), 2.8));

  const auto pdf_bins =
      makeUniformGrid(0.5 * dr_bin, dr_bin, static_cast<std::size_t>(std::floor(r_max / dr_bin)));
  const auto pad_bins = makeUniformGrid(
      0.5 * angle_bin, angle_bin,
      std::max<std::size_t>(1, static_cast<std::size_t>(std::ceil(180.0 / angle_bin))));

  inverse::RMCConfig cfg;
  cfg.pdf_config.r_max = r_max;
  cfg.pdf_config.r_bin_width = dr_bin;
  cfg.pdf_config.quantity = inverse::PdfQuantity::PairCorrelationG;
  cfg.pad_config.angle_bin_width = angle_bin;
  cfg.min_distances.assign(num_species * num_species, r_min);
  cfg.bond_cutoffs.assign(num_species * num_species, bond_cut);
  cfg.num_replicas = static_cast<std::size_t>(std::max(1, rmc.get_num_replicas()));
  cfg.exchange_interval = 250;
  cfg.weights = {
      .pdf_weight = static_cast<double>(rmc.get_pdf_weight()),
      .pad_weight = static_cast<double>(rmc.get_pad_weight()),
      .cn_weight = static_cast<double>(rmc.get_cn_weight()),
      .sq_weight = rmc.get_sq_enabled() ? static_cast<double>(rmc.get_sq_weight()) : 0.0,
      .xrd_weight = rmc.get_xrd_enabled() ? static_cast<double>(rmc.get_xrd_weight()) : 0.0,
  };

  for (const auto &raw_pdf : pdf_targets_) {
    if (auto resampled = inverse::resampleTargetCurve(raw_pdf, pdf_bins); resampled.has_value()) {
      applyRadialImportanceWeighting(*resampled);
      normalizeCurveToR2Scale(*resampled);
      cfg.pdf_config.targets.push_back(std::move(*resampled));
    }
  }
  for (const auto &raw_pad : pad_targets_) {
    if (auto resampled = inverse::resampleTargetCurve(raw_pad, pad_bins); resampled.has_value()) {
      normalizeCurveToR2Scale(*resampled);
      cfg.pad_config.targets.push_back(std::move(*resampled));
    }
  }
  populateSqConfig(cfg.sq_config, sq_targets_);
  const double xrd_lambda =
      parseDoubleOr(std::string_view(window_.get_analysis_options().xrd_lambda), 1.5406);
  populateXrdConfig(cfg.xrd_config, xrd_targets_, xrd_lambda);
  cfg.pdf_config.pair_weights = pair_weights_;
  return cfg;
}

void RMCController::initDistributionHud(const inverse::RMCConfig &cfg,
                                        const inverse::RMCSnapshot &initial_snap) {
  hud_store_ = std::make_shared<analysis::PerFrameDistributionStore>(1);
  hud_store_->setFrameLabelOverride("RMC");
  if (!initial_snap.pdf_bins.empty()) {
    hud_store_->setBins(analysis::DistributionMetric::RDF, toRealVector(initial_snap.pdf_bins));
    if (!cfg.pdf_config.targets.empty()) {
      hud_store_->setMeanCurve(analysis::DistributionMetric::RDF,
                               toRealVector(cfg.pdf_config.targets.front().y));
    }
    hud_store_->setFrameCurve(analysis::DistributionMetric::RDF, 0,
                              toRealVector(initial_snap.pdf_total));
  }
  if (!initial_snap.pad_bins.empty()) {
    hud_store_->setBins(analysis::DistributionMetric::PAD, toRealVector(initial_snap.pad_bins));
    if (!cfg.pad_config.targets.empty()) {
      hud_store_->setMeanCurve(analysis::DistributionMetric::PAD,
                               toRealVector(cfg.pad_config.targets.front().y));
    }
    hud_store_->setFrameCurve(analysis::DistributionMetric::PAD, 0,
                              toRealVector(initial_snap.pad_total));
  }
  if (!initial_snap.sq_bins.empty()) {
    hud_store_->setBins(analysis::DistributionMetric::SQ, toRealVector(initial_snap.sq_bins));
    if (!cfg.sq_config.targets.empty()) {
      hud_store_->setMeanCurve(analysis::DistributionMetric::SQ,
                               toRealVector(cfg.sq_config.targets.front().y));
    }
    hud_store_->setFrameCurve(analysis::DistributionMetric::SQ, 0,
                              toRealVector(initial_snap.sq_total));
  }
  if (!initial_snap.xrd_bins.empty()) {
    hud_store_->setBins(analysis::DistributionMetric::XRD, toRealVector(initial_snap.xrd_bins));
    if (!cfg.xrd_config.targets.empty()) {
      hud_store_->setMeanCurve(analysis::DistributionMetric::XRD,
                               toRealVector(cfg.xrd_config.targets.front().y));
    }
    hud_store_->setFrameCurve(analysis::DistributionMetric::XRD, 0,
                              toRealVector(initial_snap.xrd_total));
  }
  last_hud_update_moves_ = 0;
  last_hud_best_chi2_ = initial_snap.best_chi2;

  if (structure_3d_controller_ != nullptr) {
    structure_3d_controller_->setDistributionStore(hud_store_);
    structure_3d_controller_->handleToggleDistributionHUD(true);
  }
}

void RMCController::updateDistributionHudFrame(const inverse::RMCSnapshot &snap) {
  if (hud_store_ == nullptr) {
    return;
  }
  if (!snap.pdf_total.empty()) {
    hud_store_->setFrameCurve(analysis::DistributionMetric::RDF, 0, toRealVector(snap.pdf_total));
  }
  if (!snap.pad_total.empty()) {
    hud_store_->setFrameCurve(analysis::DistributionMetric::PAD, 0, toRealVector(snap.pad_total));
  }
  if (!snap.sq_total.empty()) {
    hud_store_->setFrameCurve(analysis::DistributionMetric::SQ, 0, toRealVector(snap.sq_total));
  }
  if (!snap.xrd_total.empty()) {
    hud_store_->setFrameCurve(analysis::DistributionMetric::XRD, 0, toRealVector(snap.xrd_total));
  }
  if (structure_3d_controller_ != nullptr) {
    structure_3d_controller_->syncDistributionHUDToWindow();
  }
}

void RMCController::applySnapshotOnUiThread(const std::shared_ptr<const inverse::RMCSnapshot> &snap,
                                            bool finished) {
  if (snap == nullptr) {
    return;
  }
  const auto &rmc = window_.global<RMCState>();
  auto status = rmc.get_status();
  status.running = !finished;
  status.has_best_cell = !snap->best_cell.isEmpty();
  status.total_moves = static_cast<int>(std::min<std::uint64_t>(snap->total_moves, 2'000'000'000U));
  status.completed_rounds = static_cast<int>(snap->completed_rounds);
  const auto format_chi2 = [](double val, bool active) -> slint::SharedString {
    if (!active || !std::isfinite(val)) {
      return {"—"};
    }
    return {std::format("{:.3e}", val)};
  };
  status.best_chi2 = format_chi2(snap->best_chi2, true);
  status.pdf_chi2 = format_chi2(snap->pdf_chi2, !snap->pdf_bins.empty());
  status.pad_chi2 = format_chi2(snap->pad_chi2, !snap->pad_bins.empty());
  status.sq_chi2 = format_chi2(snap->sq_chi2, !snap->sq_bins.empty());
  status.xrd_chi2 = format_chi2(snap->xrd_chi2, !snap->xrd_bins.empty());
  status.acceptance_rate =
      slint::SharedString(std::format("{:.1f}%", snap->acceptance_rate * 100.0));
  status.moves_per_sec =
      slint::SharedString(std::format("{:.1f}k / s", snap->moves_per_second / 1000.0));
  status.status_message = slint::SharedString(finished ? "RMC stopped." : "RMC running...");
  rmc.set_status(status);

  constexpr std::uint64_t HUD_STEP_INTERVAL = 1000;
  const bool periodic_due = (snap->total_moves >= last_hud_update_moves_ + HUD_STEP_INTERVAL);
  const bool improved_after_warmup =
      (snap->total_moves >= HUD_STEP_INTERVAL) && (snap->best_chi2 < last_hud_best_chi2_);
  if (finished || periodic_due || improved_after_warmup) {
    last_hud_update_moves_ = snap->total_moves;
    last_hud_best_chi2_ = std::min(last_hud_best_chi2_, snap->best_chi2);
    updateDistributionHudFrame(*snap);
    if (structure_3d_controller_ != nullptr && !snap->best_cell.isEmpty()) {
      structure_3d_controller_->setCell(snap->best_cell);
    }
  }
}

void RMCController::handleStart() {
  if (running_.load(std::memory_order_acquire)) {
    return;
  }
  const auto init_cell = resolveInitialCell();
  if (!init_cell.has_value() || init_cell->isEmpty()) {
    publishStatusMessage("Load a structure or generate a random packed box first.");
    return;
  }

  inverse::RMCConfig cfg;
  {
    const std::scoped_lock lock(state_mutex_);
    if (pdf_targets_.empty() && pad_targets_.empty() && sq_targets_.empty() &&
        xrd_targets_.empty()) {
      publishStatusMessage("Load at least one PDF, PAD, S(Q), or XRD target curve first.");
      return;
    }
    cfg = buildConfigFromUi(init_cell->elements().size());
  }
  cfg.auto_calibrate_temperature = true;
  cfg.adaptive_cooling = true;
  cfg.greedy_coldest_replica = true;

  auto runner_exp = inverse::ParallelTemperingRunner::create(*init_cell, cfg);
  if (!runner_exp.has_value()) {
    publishStatusMessage("RMC init failed: " + runner_exp.error().message);
    return;
  }

  std::shared_ptr<inverse::ParallelTemperingRunner> shared_runner = std::move(*runner_exp);
  if (structure_3d_controller_ != nullptr) {
    structure_3d_controller_->setCell(*init_cell);
  }
  if (const auto init_snap = shared_runner->captureSnapshot(0.0); init_snap != nullptr) {
    initDistributionHud(cfg, *init_snap);
  }
  {
    const std::scoped_lock lock(state_mutex_);
    active_runner_ = shared_runner;
  }

  running_.store(true, std::memory_order_release);
  {
    const auto &rmc = window_.global<RMCState>();
    auto status = rmc.get_status();
    status.running = true;
    status.status_message = "RMC running...";
    rmc.set_status(status);
  }

  auto alive_token = alive_;
  worker_ = std::jthread([this, shared_runner = std::move(shared_runner),
                          alive_token = std::move(alive_token)](const std::stop_token &stop_tok) {
    const auto on_snapshot = [this,
                              &alive_token](std::shared_ptr<const inverse::RMCSnapshot> snap) {
      {
        const std::scoped_lock lock(state_mutex_);
        latest_snapshot_ = std::move(snap);
      }
      if (!ui_update_pending_.exchange(true, std::memory_order_acq_rel)) {
        slint::invoke_from_event_loop([this, alive_token] {
          ui_update_pending_.store(false, std::memory_order_release);
          if (!alive_token->load(std::memory_order_acquire)) {
            return;
          }
          std::shared_ptr<const inverse::RMCSnapshot> latest;
          {
            const std::scoped_lock lock(state_mutex_);
            latest = latest_snapshot_;
          }
          applySnapshotOnUiThread(latest, !running_.load(std::memory_order_acquire));
        });
      }
    };

    auto final_snap = shared_runner->run(0, stop_tok, on_snapshot, 1);
    {
      const std::scoped_lock lock(state_mutex_);
      latest_snapshot_ = std::move(final_snap);
      active_runner_.reset();
    }
    running_.store(false, std::memory_order_release);

    slint::invoke_from_event_loop([this, alive_token] {
      if (!alive_token->load(std::memory_order_acquire)) {
        return;
      }
      std::shared_ptr<const inverse::RMCSnapshot> latest;
      {
        const std::scoped_lock lock(state_mutex_);
        latest = latest_snapshot_;
      }
      applySnapshotOnUiThread(latest, true);
    });
  });
}

void RMCController::handleStop() {
  if (worker_.joinable()) {
    worker_.request_stop();
    worker_.join();
  }
  running_.store(false, std::memory_order_release);
}

void RMCController::handleReset() {
  handleStop();
  {
    const std::scoped_lock lock(state_mutex_);
    latest_snapshot_.reset();
    initial_cell_.reset();
  }
  hud_store_.reset();
  last_hud_update_moves_ = 0;
  last_hud_best_chi2_ = std::numeric_limits<double>::infinity();
  const auto &rmc = window_.global<RMCState>();
  auto status = rmc.get_status();
  status.running = false;
  status.has_best_cell = false;
  status.total_moves = 0;
  status.completed_rounds = 0;
  status.best_chi2 = "—";
  status.pdf_chi2 = "—";
  status.pad_chi2 = "—";
  status.sq_chi2 = "—";
  status.xrd_chi2 = "—";
  status.acceptance_rate = "—";
  status.moves_per_sec = "—";
  status.status_message = "RMC state reset.";
  rmc.set_status(status);
}

void RMCController::handleUpdateWeights() {
  const auto &rmc = window_.global<RMCState>();
  const inverse::RMCWeights updated{
      .pdf_weight = static_cast<double>(rmc.get_pdf_weight()),
      .pad_weight = static_cast<double>(rmc.get_pad_weight()),
      .cn_weight = static_cast<double>(rmc.get_cn_weight()),
      .sq_weight = rmc.get_sq_enabled() ? static_cast<double>(rmc.get_sq_weight()) : 0.0,
      .xrd_weight = rmc.get_xrd_enabled() ? static_cast<double>(rmc.get_xrd_weight()) : 0.0,
  };
  const std::scoped_lock lock(state_mutex_);
  if (active_runner_ != nullptr) {
    active_runner_->updateWeights(updated);
  }
}

void RMCController::handleExportBestCell() {
  core::Cell best_copy;
  {
    const std::scoped_lock lock(state_mutex_);
    if (latest_snapshot_ == nullptr || latest_snapshot_->best_cell.isEmpty()) {
      publishStatusMessage("No reconstructed structure available to export.");
      return;
    }
    best_copy = latest_snapshot_->best_cell;
  }

  nfdchar_t *save_path = nullptr;
  const std::array<nfdfilteritem_t, 1> filters = {
      {{.name = "Extended XYZ Structure", .spec = "xyz"}}};
  if (NFD_SaveDialog(&save_path, filters.data(), 1, nullptr, "rmc_best.xyz") != NFD_OKAY ||
      save_path == nullptr) {
    return;
  }
  const std::string path_str(save_path);
  NFD_FreePath(save_path);

  if (writeExtendedXyz(path_str, best_copy)) {
    publishStatusMessage("Exported best RMC structure to " + path_str);
  } else {
    publishStatusMessage("Failed to write structure file: " + path_str);
  }
}

} // namespace correlation::app
