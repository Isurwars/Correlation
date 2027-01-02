/**
 * @file DistributionFunctions.cpp
 * @brief Implementation of distribution function calculations.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/DistributionFunctions.hpp"
#include "analysis/DistributionPostProcessor.hpp"
#include "analysis/TrajectoryAnalyzer.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/scattering/XRDCalculator.hpp"
#include "calculators/spatial/CNCalculator.hpp"
#include "calculators/spatial/DADCalculator.hpp"
#include "calculators/spatial/PADCalculator.hpp"
#include "calculators/spatial/RDFCalculator.hpp"
#include "calculators/temporal/VACFCalculator.hpp"
#include "calculators/temporal/VDOSCalculator.hpp"
#include "core/Trajectory.hpp"
#include "math/Smoothing.hpp"

#include <algorithm>
#include <mutex>
#include <stdexcept>
#include <tbb/parallel_for.h>
#include <utility>

namespace correlation::analysis {

DistributionFunctions::DistributionFunctions(std::shared_ptr<const correlation::core::Cell> cell,
                                             real_t cutoff, BondCutoffMatrix bond_cutoffs)
    : cell_(std::move(cell)), neighbors_owned_(nullptr), current_cutoff_(0.0),
      bond_cutoffs_(std::move(bond_cutoffs)) {
  if (!cell_) {
    throw std::invalid_argument("Cell pointer cannot be null.");
  }
  if (cutoff > 0.0) {
    if (bond_cutoffs_.empty()) {
      throw std::invalid_argument("Bond cutoffs must be provided if cutoff > 0.0");
    }
    ensureNeighborsComputed(cutoff);
  }
  calculateAshcroftWeights();
}

DistributionFunctions::DistributionFunctions(correlation::core::Cell cell, real_t cutoff,
                                             BondCutoffMatrix bond_cutoffs)
    : DistributionFunctions(std::make_shared<const correlation::core::Cell>(std::move(cell)),
                            cutoff, std::move(bond_cutoffs)) {}

// Move Constructor
DistributionFunctions::DistributionFunctions(DistributionFunctions &&other) noexcept
    : cell_(std::move(other.cell_)), neighbors_ref_(other.neighbors_ref_),
      neighbors_owned_(std::move(other.neighbors_owned_)), current_cutoff_(other.current_cutoff_),
      bond_cutoffs_(std::move(other.bond_cutoffs_)), histograms_(std::move(other.histograms_)),
      ashcroft_weights_(std::move(other.ashcroft_weights_)),
      dynamic_properties_(other.dynamic_properties_),
      hyperuniformity_diagnostics_(other.hyperuniformity_diagnostics_),
      electronic_diagnostics_(std::move(other.electronic_diagnostics_)),
      superconducting_diagnostics_(other.superconducting_diagnostics_),
      per_frame_store_(std::move(other.per_frame_store_)) {
  other.current_cutoff_ = static_cast<real_t>(-1.0);
  other.neighbors_ref_ = nullptr;
  other.dynamic_properties_ = {};
  other.hyperuniformity_diagnostics_ = {};
  other.superconducting_diagnostics_ = {};
}

// Move Assignment Operator
DistributionFunctions &DistributionFunctions::operator=(DistributionFunctions &&other) noexcept {
  if (this != &other) {
    DistributionFunctions moved(std::move(other));
    std::swap(cell_, moved.cell_);
    std::swap(neighbors_ref_, moved.neighbors_ref_);
    std::swap(neighbors_owned_, moved.neighbors_owned_);
    std::swap(current_cutoff_, moved.current_cutoff_);
    std::swap(bond_cutoffs_, moved.bond_cutoffs_);
    std::swap(histograms_, moved.histograms_);
    std::swap(ashcroft_weights_, moved.ashcroft_weights_);
    std::swap(dynamic_properties_, moved.dynamic_properties_);
    std::swap(hyperuniformity_diagnostics_, moved.hyperuniformity_diagnostics_);
    std::swap(electronic_diagnostics_, moved.electronic_diagnostics_);
    std::swap(superconducting_diagnostics_, moved.superconducting_diagnostics_);
    std::swap(per_frame_store_, moved.per_frame_store_);
  }
  return *this;
}

void DistributionFunctions::setStructureAnalyzer(const StructureAnalyzer *analyzer) {
  neighbors_ref_ = analyzer;
  if (neighbors_ref_ != nullptr) {
    neighbors_owned_.reset();
  }
}

void DistributionFunctions::setStructureAnalyzerOwned(std::unique_ptr<StructureAnalyzer> analyzer) {
  neighbors_owned_ = std::move(analyzer);
  neighbors_ref_ = nullptr;
}

const StructureAnalyzer *DistributionFunctions::neighbors() const {
  if (neighbors_ref_ != nullptr) {
    return neighbors_ref_;
  }
  return neighbors_owned_.get();
}

namespace {

[[nodiscard]] std::string_view resolveAlias(std::string_view name) {
  static const std::map<std::string_view, std::string_view> ALIASES = {
      {"BAD", "PAD"},
      {"Cluster Size", "cluster_size"},
      {"cluster_size", "Cluster Size"},
      {"Voronoi Volume", "voronoi_volume"},
      {"voronoi_volume", "Voronoi Volume"},
      {"Voronoi Sphericity", "voronoi_sphericity"},
      {"voronoi_sphericity", "Voronoi Sphericity"},
      {"Voronoi Coordination Number", "voronoi_cn"},
      {"voronoi_cn", "Voronoi Coordination Number"},
      {"Voronoi Signatures", "voronoi_signatures"},
      {"voronoi_signatures", "Voronoi Signatures"},
      {"Normalized VACF", "vacf_normalized"},
      {"vacf_normalized", "Normalized VACF"},
      {"tdos", "TDOS"},
      {"TDOS", "tdos"},
      {"SQ", "S_q"},
      {"S(Q)", "S_q"},
      {"vDoS", "VDOS"},
      {"G6", "G6_r"},
      {"g6", "G6_r"},
      {"g6_r", "G6_r"},
      {"Plane Angle Distribution", "PAD"},
      {"Plane-Angle Distribution", "PAD"},
      {"PAD(θ) Normalized", "PAD"},
      {"PAD(Theta) Normalized", "PAD"},
      {"PAD(Theta) normalized", "PAD"},
      {"PAD (Raw Counts)", "PAD_raw"},
      {"PAD RAW", "PAD_raw"},
      {"PAD Raw", "PAD_raw"},
      {"PAD raw", "PAD_raw"},
      {"PAD(θ) RAW", "PAD_raw"},
      {"PAD(θ) Raw", "PAD_raw"},
      {"PAD(Theta) RAW", "PAD_raw"},
      {"PAD(Theta) Raw", "PAD_raw"},
      {"PAD(Theta) raw", "PAD_raw"},
  };
  const auto alias_iter = ALIASES.find(name);
  return (alias_iter != ALIASES.end()) ? alias_iter->second : name;
}

} // namespace

bool DistributionFunctions::hasHistogram(const std::string &name) const {
  const std::scoped_lock lock(histogram_mutex_);
  if (histograms_.contains(name)) {
    return true;
  }
  const auto resolved = std::string(resolveAlias(name));
  return resolved != name && histograms_.contains(resolved);
}

const Histogram &DistributionFunctions::getHistogram(const std::string &name) const {
  const std::scoped_lock lock(histogram_mutex_);
  auto iter = histograms_.find(name);
  if (iter == histograms_.end()) {
    const auto resolved = std::string(resolveAlias(name));
    if (resolved != name) {
      iter = histograms_.find(resolved);
    }
  }
  if (iter == histograms_.end()) {
    throw std::out_of_range("Histogram '" + name + "' not found.");
  }
  return iter->second;
}

Histogram &DistributionFunctions::getMutableHistogram(const std::string &name) {
  const std::scoped_lock lock(histogram_mutex_);
  auto iter = histograms_.find(name);
  if (iter == histograms_.end()) {
    const auto resolved = std::string(resolveAlias(name));
    if (resolved != name) {
      iter = histograms_.find(resolved);
    }
  }
  if (iter == histograms_.end()) {
    throw std::out_of_range("Histogram '" + name + "' not found.");
  }
  return iter->second;
}

void DistributionFunctions::ensureNeighborsComputed(real_t r_max) {
  const std::scoped_lock lock(histogram_mutex_);
  // If we have an external reference, we assume it's valid and sufficient.
  if (neighbors_ref_ != nullptr) {
    return;
  }

  if (neighbors_owned_ == nullptr || r_max > current_cutoff_) {
    neighbors_owned_ = std::make_unique<StructureAnalyzer>(cell_, r_max, bond_cutoffs_, true);
    current_cutoff_ = r_max;
  }
}

void DistributionFunctions::addHistogram(const std::string &name, Histogram &&histogram) {
  const std::scoped_lock lock(histogram_mutex_);
  histograms_[name] = std::move(histogram);
}

bool DistributionFunctions::removeHistogram(const std::string &name) {
  const std::scoped_lock lock(histogram_mutex_);
  return histograms_.erase(name) > 0;
}

std::vector<std::string> DistributionFunctions::getAvailableHistograms() const {
  const std::scoped_lock lock(histogram_mutex_);
  std::vector<std::string> keys;
  keys.reserve(histograms_.size());
  // Iterate through the map of histograms and extract the key for each entry.
  for (const auto &[key, val] : histograms_) {
    keys.push_back(key);
  }
  return keys;
}

std::string DistributionFunctions::getPartialKey(int type1, int type2) const {
  const auto &elements = cell_->elements();
  if (type1 < 0 || type2 < 0 || static_cast<size_t>(type1) >= elements.size() ||
      static_cast<size_t>(type2) >= elements.size()) {
    return "Unknown-Unknown";
  }
  // Ensure consistent ordering for pairs (e.g., Si-O is same as O-Si)
  if (type1 > type2) {
    std::swap(type1, type2);
  }
  return elements[type1].symbol + "-" + elements[type2].symbol;
}

std::string DistributionFunctions::getInversePartialKey(int type1, int type2) const {
  const auto &elements = cell_->elements();
  if (type1 < 0 || type2 < 0 || static_cast<size_t>(type1) >= elements.size() ||
      static_cast<size_t>(type2) >= elements.size()) {
    return "Unknown-Unknown";
  }
  // Ensure consistent ordering for pairs (e.g., Si-O is same as O-Si)
  if (type1 < type2) {
    std::swap(type1, type2);
  }
  return elements[type1].symbol + "-" + elements[type2].symbol;
}

void DistributionFunctions::calculateAshcroftWeights() {
  const auto &atoms = cell_->atoms();
  if (atoms.empty()) {
    throw std::invalid_argument("Cell must contain atoms");
  }
  const size_t num_atoms = atoms.size();
  const auto &elements = cell_->elements();
  const size_t num_elements = elements.size();

  // 1. Count atoms per element using O(1) elementId array indexing (zero atomic/string lookups).
  std::vector<size_t> element_counts(num_elements, 0U);
  for (const auto &atom : atoms) {
    const int elem_id = atom.elementId();
    if (elem_id >= 0 && std::cmp_less(elem_id, num_elements)) {
      ++element_counts[static_cast<size_t>(elem_id)];
    }
  }

  // 2. Calculate w_ij = (N_i * N_j) / N_total^2 for all pairs.
  const auto num_atoms_d = static_cast<real_t>(num_atoms);
  const real_t inv_n_sq = static_cast<real_t>(1.0) / (num_atoms_d * num_atoms_d);
  for (size_t i = 0; i < num_elements; ++i) {
    for (size_t j = i; j < num_elements; ++j) {
      const auto count_i = static_cast<real_t>(element_counts[i]);
      const auto count_j = static_cast<real_t>(element_counts[j]);

      real_t weight = count_i * count_j * inv_n_sq;
      if (i != j) {
        weight *= static_cast<real_t>(2.0);
      }

      const std::string key = getPartialKey(elements[i].id.value, elements[j].id.value);
      ashcroft_weights_[key] = weight;
    }
  }
}

void DistributionFunctions::smooth(const std::string &name, real_t sigma,
                                   correlation::math::KernelType kernel) {
  DistributionPostProcessor::smooth(*this, name, sigma, kernel);
}

void DistributionFunctions::smoothAll(real_t sigma, correlation::math::KernelType kernel) {
  DistributionPostProcessor::smoothAll(*this, sigma, kernel);
}

void DistributionFunctions::calculateCoordinationNumber() {
  histograms_["CN"] = correlation::calculators::CNCalculator::calculate(*cell_, neighbors());
}

void DistributionFunctions::calculateRDF(RDFParams params) {
  real_t const r_max = params.r_max;
  real_t const r_bin_width = params.r_bin_width;
  real_t const max_radius = params.max_radius;
  if (r_max <= 0.0) {
    throw std::invalid_argument("r_max must be strictly positive");
  }
  if (r_max > max_radius) {
    throw std::invalid_argument("r_max (" + std::to_string(r_max) +
                                " Å) exceeds safe maximum radius of " + std::to_string(max_radius) +
                                " Å");
  }
  if (r_bin_width <= 0.0) {
    throw std::invalid_argument("r_bin_width must be strictly positive");
  }

  const auto *calc = correlation::calculators::CalculatorFactory::instance().getCalculator("RDF");
  if (calc != nullptr) {
    AnalysisSettings settings;
    settings.r_max = r_max;
    settings.r_bin_width = r_bin_width;
    calc->calculateFrame(*this, settings);
  } else {
    auto results = correlation::calculators::RDFCalculator::calculate(
        *cell_, neighbors(), ashcroft_weights_, r_max, r_bin_width, max_radius);
    for (auto &[name, histogram] : results) {
      histograms_[name] = std::move(histogram);
    }
  }
}

void DistributionFunctions::calculatePAD(real_t bin_width) {
  if (bin_width <= 0.0) {
    throw std::invalid_argument("bin_width must be strictly positive");
  }
  auto results = correlation::calculators::PADCalculator::calculate(*cell_, neighbors(), bin_width);
  for (auto &[name, hist] : results) {
    histograms_[name] = std::move(hist);
  }
}

void DistributionFunctions::calculateDAD(real_t bin_width) {
  if (bin_width <= 0.0) {
    throw std::invalid_argument("bin_width must be strictly positive");
  }
  auto results = correlation::calculators::DADCalculator::calculate(*cell_, neighbors(), bin_width);
  for (auto &[name, hist] : results) {
    histograms_[name] = std::move(hist);
  }
}

void DistributionFunctions::calculateVACF(const correlation::core::Trajectory &traj,
                                          MaxFrames max_correlation_frames, StartFrame start_frame,
                                          EndFrame end_frame) {
  auto results = correlation::calculators::VACFCalculator::calculate(traj, max_correlation_frames,
                                                                     start_frame, end_frame);
  for (auto &[name, histogram] : results) {
    histograms_[name] = std::move(histogram);
  }
}

void DistributionFunctions::calculateVDOS(VDOSWindowType window_type, size_t zero_pad_factor,
                                          real_t max_freq) {
  if (!histograms_.contains("VACF")) {
    throw std::logic_error("Cannot calculate VDOS. Please calculate VACF first.");
  }
  const auto &vacf_hist = histograms_.at("VACF");
  const real_t time_step = vacf_hist.bins.size() >= 2 ? (vacf_hist.bins[1] - vacf_hist.bins[0])
                                                      : static_cast<real_t>(1.0);
  correlation::calculators::VDOSParams params;
  params.window_type = window_type;
  params.zero_pad_factor = zero_pad_factor;
  params.max_real_freq =
      (max_freq > static_cast<real_t>(0.0))
          ? max_freq
          : correlation::calculators::VDOSCalculator::computeRecommendedMaxFrequency(*cell_,
                                                                                     time_step);
  auto decomposed =
      correlation::calculators::VDOSCalculator::calculateDecomposed(vacf_hist, params, cell_.get());
  histograms_["VDOS"] = std::move(decomposed.vibrational);
  histograms_["VDOS_Translational"] = std::move(decomposed.translational);
}

void DistributionFunctions::calculateXRD(XRDParams params) {
  real_t const lambda = params.lambda;
  real_t const theta_min = params.theta_min;
  real_t const theta_max = params.theta_max;
  real_t const bin_width = params.bin_width;
  if (lambda <= 0.0) {
    throw std::invalid_argument("lambda must be strictly positive");
  }
  if (theta_min < 0.0 || theta_max < 0.0) {
    throw std::invalid_argument("theta angles must be non-negative");
  }
  if (theta_min >= theta_max) {
    throw std::invalid_argument("theta_min must be less than theta_max");
  }
  if (bin_width <= 0.0) {
    throw std::invalid_argument("bin_width must be strictly positive");
  }

  if (!histograms_.contains("g_r")) {
    throw std::logic_error("Cannot calculate XRD. Please calculate g_r first by calling "
                           "calculateRDF().");
  }
  histograms_["XRD"] = correlation::calculators::XRDCalculator::calculate(
      histograms_.at("g_r"), *cell_, ashcroft_weights_,
      correlation::calculators::Wavelength{lambda}, correlation::calculators::MinTheta{theta_min},
      correlation::calculators::MaxTheta{theta_max}, correlation::calculators::BinWidth{bin_width});
}

namespace {

void accumulatePartialChan(std::vector<real_t> &this_partial, std::vector<real_t> &this_m2,
                           const std::vector<real_t> &other_partial,
                           const std::vector<real_t> *other_m2, double n_a, double n_b) {
  const size_t count = std::min(this_partial.size(), other_partial.size());
  if (this_m2.size() < count) {
    this_m2.resize(count, static_cast<real_t>(0.0));
  }
  const double weight = (n_a * n_b) / (n_a + n_b);
  for (size_t i = 0; i < count; ++i) {
    const double mean_a = static_cast<double>(this_partial[i]) / n_a;
    const double mean_b = static_cast<double>(other_partial[i]) / n_b;
    const double delta = mean_b - mean_a;
    const double m2_b =
        (other_m2 != nullptr && i < other_m2->size()) ? static_cast<double>((*other_m2)[i]) : 0.0;
    const double updated_m2 = static_cast<double>(this_m2[i]) + m2_b + delta * delta * weight;
    this_m2[i] = static_cast<real_t>(std::max(0.0, updated_m2));
    this_partial[i] += other_partial[i];
  }
}

void accumulateMissingPartialChan(const std::vector<real_t> &present_partial,
                                  std::vector<real_t> &target_m2,
                                  const std::vector<real_t> *source_m2, double n_present,
                                  double n_missing) {
  const size_t count = present_partial.size();
  if (target_m2.size() < count) {
    target_m2.resize(count, static_cast<real_t>(0.0));
  }
  const double weight = (n_present * n_missing) / (n_present + n_missing);
  for (size_t i = 0; i < count; ++i) {
    const double mean_p = static_cast<double>(present_partial[i]) / n_present;
    const double m2_src = (source_m2 != nullptr && i < source_m2->size())
                              ? static_cast<double>((*source_m2)[i])
                              : 0.0;
    const double updated_m2 = static_cast<double>(target_m2[i]) + m2_src + mean_p * mean_p * weight;
    target_m2[i] = static_cast<real_t>(std::max(0.0, updated_m2));
  }
}

void mergeHistogramChan(Histogram &this_hist, const Histogram &other_hist) {
  const double n_a = static_cast<double>(std::max(1, this_hist.compute_count));
  const double n_b = static_cast<double>(std::max(1, other_hist.compute_count));

  for (const auto &[key, other_partial] : other_hist.partials) {
    const auto other_var_it = other_hist.variances.find(key);
    const std::vector<real_t> *other_m2 =
        (other_var_it != other_hist.variances.end()) ? &other_var_it->second : nullptr;

    if (!this_hist.partials.contains(key)) {
      this_hist.partials[key] = other_partial;
      auto &this_m2 = this_hist.variances[key];
      this_m2.assign(other_partial.size(), static_cast<real_t>(0.0));
      accumulateMissingPartialChan(other_partial, this_m2, other_m2, n_b, n_a);
    } else {
      accumulatePartialChan(this_hist.partials[key], this_hist.variances[key], other_partial,
                            other_m2, n_a, n_b);
    }
  }

  for (const auto &[key, this_partial] : this_hist.partials) {
    if (!other_hist.partials.contains(key)) {
      accumulateMissingPartialChan(this_partial, this_hist.variances[key], nullptr, n_a, n_b);
    }
  }

  this_hist.smoothed_partials.clear();
  this_hist.smoothed_variances.clear();
  this_hist.compute_count += other_hist.compute_count;
}

} // namespace

void DistributionFunctions::add(const DistributionFunctions &other) {
  for (const auto &[name, other_hist] : other.histograms_) {
    const auto iter = histograms_.find(name);
    if (iter == histograms_.end()) {
      histograms_[name] = other_hist;
      continue;
    }

    auto &this_hist = iter->second;
    if (this_hist.bins.size() != other_hist.bins.size()) {
      continue;
    }
    mergeHistogramChan(this_hist, other_hist);
  }
}

void DistributionFunctions::scale(real_t factor) {
  const real_t factor_sq = factor * factor;
  for (auto &[name, hist] : histograms_) {
    for (auto &[key, partial] : hist.partials) {
      for (auto &val : partial) {
        val *= factor;
      }
    }
    for (auto &[key, smoothed_partial] : hist.smoothed_partials) {
      for (auto &val : smoothed_partial) {
        val *= factor;
      }
    }
    for (auto &[key, variance] : hist.variances) {
      for (auto &val : variance) {
        val *= factor_sq;
      }
    }
    for (auto &[key, smoothed_variance] : hist.smoothed_variances) {
      for (auto &val : smoothed_variance) {
        val *= factor_sq;
      }
    }
  }
}

std::unique_ptr<DistributionFunctions> DistributionFunctions::processSingleFrame(
    correlation::core::Trajectory &trajectory, const TrajectoryAnalyzer &analyzer, size_t frame_idx,
    const AnalysisSettings &settings, const BondCutoffMatrix &bond_cutoffs) {
  if (frame_idx >= trajectory.getFrameCount()) {
    return nullptr;
  }

  auto frame_ptr = std::make_shared<const correlation::core::Cell>(trajectory.getFrame(frame_idx));
  auto frame_df =
      std::make_unique<DistributionFunctions>(frame_ptr, static_cast<real_t>(0.0), bond_cutoffs);
  frame_df->setStructureAnalyzerOwned(analyzer.createAnalyzer(std::move(frame_ptr)));

  // Dispatch independent frame-based calculators in Tier 1, deferring calculators that
  // consume base histograms (e.g. XRD consumes g_r/S_q, Hyperuniformity consumes S_q).
  const auto is_dependent_calc = [](const ::correlation::calculators::BaseCalculator &calc) {
    const auto name = calc.getName();
    const auto short_name = calc.getShortName();
    return name == "XRD" || short_name == "XRD" || name == "X-Ray Diffraction" ||
           name == "X-Ray Diffraction (GPU)" || name == "Hyperuniformity Diagnostics" ||
           short_name == "Hyperuniformity";
  };

  const auto &factory_calcs =
      ::correlation::calculators::CalculatorFactory::instance().getCalculators();
  std::vector<const ::correlation::calculators::BaseCalculator *> dependent_calcs;
  tbb::task_group calc_group;
  for (const auto &calc : factory_calcs) {
    if (!calc->isFrameCalculator() || !calc->isConfigured()) {
      continue;
    }
    if (!settings.isActive(calc->getName()) && !settings.isActive(calc->getShortName())) {
      continue;
    }
    if (is_dependent_calc(*calc)) {
      dependent_calcs.push_back(calc.get());
      continue;
    }
    calc_group.run([calc = calc.get(), df_ptr = frame_df.get(), &settings] {
      calc->calculateFrame(*df_ptr, settings);
    });
  }
  calc_group.wait();

  // Tier 2: Run dependent frame calculators after base histograms (g_r, S_q) are populated.
  for (const auto *dep_calc : dependent_calcs) {
    dep_calc->calculateFrame(*frame_df, settings);
  }

  // Release heavy StructureAnalyzer (NeighborGraph, angle/dihedral tensors) immediately
  // after frame calculators finish so only lightweight histograms remain.
  frame_df->setStructureAnalyzerOwned(nullptr);

  return frame_df;
}

void DistributionFunctions::normalizeHistograms(DistributionFunctions &dist_funcs) {
  for (auto &[name, hist] : dist_funcs.histograms_) {
    if (hist.compute_count > 1) {
      const auto factor = static_cast<real_t>(hist.compute_count);
      const auto var_denom = static_cast<real_t>(hist.compute_count - 1);
      for (auto &[key, partial] : hist.partials) {
        for (real_t &row : partial) {
          row /= factor;
        }
      }
      for (auto &[key, smoothed_partial] : hist.smoothed_partials) {
        for (real_t &row : smoothed_partial) {
          row /= factor;
        }
      }
      for (auto &[key, variance] : hist.variances) {
        for (real_t &row : variance) {
          row = std::max(static_cast<real_t>(0.0), row / var_denom);
        }
      }
    } else {
      hist.variances.clear();
      hist.smoothed_variances.clear();
    }
  }
}

namespace {

void extractFrameCurves(const DistributionFunctions &frame_df, size_t frame_idx,
                        PerFrameDistributionStore *store) {
  if (store == nullptr) {
    return;
  }
  const auto &hists = frame_df.getAllHistograms();
  if (const auto it_gr = hists.find("g_r"); it_gr != hists.end()) {
    if (const auto it_tot = it_gr->second.partials.find("Total");
        it_tot != it_gr->second.partials.end()) {
      store->setFrameCurve(DistributionMetric::RDF, frame_idx, it_tot->second);
    }
  }
  if (const auto it_pad = hists.find("PAD"); it_pad != hists.end()) {
    if (const auto it_tot = it_pad->second.partials.find("Total");
        it_tot != it_pad->second.partials.end()) {
      store->setFrameCurve(DistributionMetric::PAD, frame_idx, it_tot->second);
    }
  }
  if (const auto it_sq = hists.find("S_q"); it_sq != hists.end()) {
    if (const auto it_tot = it_sq->second.partials.find("Total");
        it_tot != it_sq->second.partials.end()) {
      store->setFrameCurve(DistributionMetric::SQ, frame_idx, it_tot->second);
    }
  }
  if (const auto it_xrd = hists.find("XRD"); it_xrd != hists.end()) {
    if (const auto it_tot = it_xrd->second.partials.find("Total");
        it_tot != it_xrd->second.partials.end()) {
      store->setFrameCurve(DistributionMetric::XRD, frame_idx, it_tot->second);
    }
  }
}

void populateMeanStoreCurves(const DistributionFunctions &final_df,
                             PerFrameDistributionStore &store) {
  const auto &final_hists = final_df.getAllHistograms();
  if (const auto it_gr = final_hists.find("g_r"); it_gr != final_hists.end()) {
    store.setBins(DistributionMetric::RDF, it_gr->second.bins);
    if (const auto it_tot = it_gr->second.partials.find("Total");
        it_tot != it_gr->second.partials.end()) {
      store.setMeanCurve(DistributionMetric::RDF, it_tot->second);
    }
  }
  if (const auto it_pad = final_hists.find("PAD"); it_pad != final_hists.end()) {
    store.setBins(DistributionMetric::PAD, it_pad->second.bins);
    if (const auto it_tot = it_pad->second.partials.find("Total");
        it_tot != it_pad->second.partials.end()) {
      store.setMeanCurve(DistributionMetric::PAD, it_tot->second);
    }
  }
  if (const auto it_sq = final_hists.find("S_q"); it_sq != final_hists.end()) {
    store.setBins(DistributionMetric::SQ, it_sq->second.bins);
    if (const auto it_tot = it_sq->second.partials.find("Total");
        it_tot != it_sq->second.partials.end()) {
      store.setMeanCurve(DistributionMetric::SQ, it_tot->second);
    }
  }
  if (const auto it_xrd = final_hists.find("XRD"); it_xrd != final_hists.end()) {
    store.setBins(DistributionMetric::XRD, it_xrd->second.bins);
    if (const auto it_tot = it_xrd->second.partials.find("Total");
        it_tot != it_xrd->second.partials.end()) {
      store.setMeanCurve(DistributionMetric::XRD, it_tot->second);
    }
  }
}

constexpr size_t LARGE_SYSTEM_ATOM_THRESHOLD = 2000;
constexpr size_t MAX_QUANTILE_FRAMES = 4096;
constexpr double QUANTILE_LOW = 0.15865525393145707;  // ~16th percentile (Gaussian -1σ)
constexpr double QUANTILE_HIGH = 0.84134474606854293; // ~84th percentile (Gaussian +1σ)

[[nodiscard]] real_t computeLinearPercentile(std::vector<float> &samples, double quantile) {
  const size_t n_samples = samples.size();
  if (n_samples == 0) {
    return static_cast<real_t>(0.0);
  }
  if (n_samples == 1) {
    return static_cast<real_t>(samples[0]);
  }
  const double pos = quantile * static_cast<double>(n_samples - 1);
  const auto lo_idx = static_cast<size_t>(std::floor(pos));
  const auto hi_idx = std::min(lo_idx + 1, n_samples - 1);
  const double frac = pos - static_cast<double>(lo_idx);

  const auto lo_it = samples.begin() + static_cast<std::ptrdiff_t>(lo_idx);
  std::nth_element(samples.begin(), lo_it, samples.end());
  const auto lo_val = static_cast<double>(*lo_it);
  if (hi_idx == lo_idx || frac <= 0.0) {
    return static_cast<real_t>(lo_val);
  }
  const auto hi_it = std::min_element(lo_it + 1, samples.end());
  const auto hi_val = static_cast<double>(*hi_it);
  return static_cast<real_t>(lo_val + frac * (hi_val - lo_val));
}

struct PartialWelfordState {
  std::vector<double> mean;
  std::vector<double> m2;
  std::vector<std::vector<float>> frame_samples;
  size_t leading_missing{0};
};

void recordPartialSample(PartialWelfordState &pstate, const std::vector<real_t> &vals,
                         size_t frame_ordinal) {
  std::vector<float> sample(vals.size());
  for (size_t i = 0; i < vals.size(); ++i) {
    sample[i] = static_cast<float>(vals[i]);
  }
  if (pstate.frame_samples.size() < MAX_QUANTILE_FRAMES) {
    pstate.frame_samples.push_back(std::move(sample));
    return;
  }
  // Deterministic reservoir replacement (splitmix64) keeps peak RAM bounded for long trajectories.
  std::uint64_t mix = static_cast<std::uint64_t>(frame_ordinal) + 0x9e3779b97f4a7c15ULL;
  mix = (mix ^ (mix >> 30U)) * 0xbf58476d1ce4e5b9ULL;
  mix = (mix ^ (mix >> 27U)) * 0x94d049bb133111ebULL;
  mix = mix ^ (mix >> 31U);
  const size_t slot = static_cast<size_t>(mix % static_cast<std::uint64_t>(frame_ordinal));
  if (slot < MAX_QUANTILE_FRAMES) {
    pstate.frame_samples[slot] = std::move(sample);
  }
}

void computePartialPercentiles(const PartialWelfordState &pstate, size_t n_bins,
                               std::vector<real_t> &low_out, std::vector<real_t> &high_out) {
  low_out.resize(n_bins);
  high_out.resize(n_bins);
  const size_t n_recorded = pstate.frame_samples.size();
  const size_t n_zero_pad = std::min(pstate.leading_missing, MAX_QUANTILE_FRAMES - n_recorded);
  const size_t total_samples = n_recorded + n_zero_pad;
  if (total_samples == 0) {
    return;
  }
  std::vector<float> bin_values(total_samples);
  for (size_t i = 0; i < n_bins; ++i) {
    for (size_t sample_idx = 0; sample_idx < n_recorded; ++sample_idx) {
      const auto &frame = pstate.frame_samples[sample_idx];
      bin_values[sample_idx] = (i < frame.size()) ? frame[i] : 0.0F;
    }
    for (size_t pad_idx = 0; pad_idx < n_zero_pad; ++pad_idx) {
      bin_values[n_recorded + pad_idx] = 0.0F;
    }
    low_out[i] = computeLinearPercentile(bin_values, QUANTILE_LOW);
    high_out[i] = computeLinearPercentile(bin_values, QUANTILE_HIGH);
  }
}

struct HistWelfordState {
  size_t count{0};
  std::map<std::string, PartialWelfordState> partials;
};

class DoubleWelfordAccumulator {
public:
  void seed(const DistributionFunctions &first_df) {
    for (const auto &[name, hist] : first_df.getAllHistograms()) {
      HistWelfordState state;
      state.count = 1;
      for (const auto &[key, vals] : hist.partials) {
        PartialWelfordState pstate;
        pstate.mean.resize(vals.size());
        pstate.m2.assign(vals.size(), 0.0);
        for (size_t i = 0; i < vals.size(); ++i) {
          pstate.mean[i] = static_cast<double>(vals[i]);
        }
        recordPartialSample(pstate, vals, 1);
        state.partials.emplace(key, std::move(pstate));
      }
      states_.emplace(name, std::move(state));
    }
  }

  void update(DistributionFunctions &target_df, const DistributionFunctions &frame_df) {
    auto &target_hists = target_df.getAllHistograms();
    for (const auto &[name, frame_hist] : frame_df.getAllHistograms()) {
      const auto state_it = states_.find(name);
      if (state_it == states_.end()) {
        target_hists[name] = frame_hist;
        HistWelfordState state;
        state.count = 1;
        for (const auto &[key, vals] : frame_hist.partials) {
          PartialWelfordState pstate;
          pstate.mean.resize(vals.size());
          pstate.m2.assign(vals.size(), 0.0);
          for (size_t i = 0; i < vals.size(); ++i) {
            pstate.mean[i] = static_cast<double>(vals[i]);
          }
          recordPartialSample(pstate, vals, 1);
          state.partials.emplace(key, std::move(pstate));
        }
        states_.emplace(name, std::move(state));
        continue;
      }

      const auto target_it = target_hists.find(name);
      if (target_it == target_hists.end() ||
          target_it->second.bins.size() != frame_hist.bins.size()) {
        continue;
      }

      updateHistogram(state_it->second, frame_hist);
    }
  }

  void finalize(DistributionFunctions &target_df) const {
    for (auto &[name, hist] : target_df.getAllHistograms()) {
      const auto state_it = states_.find(name);
      if (state_it == states_.end()) {
        continue;
      }
      const auto &state = state_it->second;
      hist.compute_count = static_cast<int>(state.count);
      hist.smoothed_partials.clear();
      hist.smoothed_variances.clear();
      hist.variances.clear();
      hist.percentiles_low.clear();
      hist.percentiles_high.clear();
      hist.smoothed_percentiles_low.clear();
      hist.smoothed_percentiles_high.clear();

      for (const auto &[key, pstate] : state.partials) {
        auto &mean_out = hist.partials[key];
        mean_out.resize(pstate.mean.size());
        for (size_t i = 0; i < pstate.mean.size(); ++i) {
          mean_out[i] = static_cast<real_t>(pstate.mean[i]);
        }
        if (state.count > 1) {
          const auto denom = static_cast<double>(state.count - 1);
          auto &var_out = hist.variances[key];
          var_out.resize(pstate.m2.size());
          for (size_t i = 0; i < pstate.m2.size(); ++i) {
            var_out[i] = static_cast<real_t>(std::max(0.0, pstate.m2[i] / denom));
          }
          computePartialPercentiles(pstate, pstate.mean.size(), hist.percentiles_low[key],
                                    hist.percentiles_high[key]);
        }
      }
    }
  }

private:
  static void updateHistogram(HistWelfordState &state, const Histogram &frame_hist) {
    const size_t prev_count = state.count;
    ++state.count;
    const auto n_double = static_cast<double>(state.count);

    for (const auto &[key, vals] : frame_hist.partials) {
      const auto p_it = state.partials.find(key);
      if (p_it == state.partials.end()) {
        PartialWelfordState pstate;
        pstate.mean.assign(vals.size(), 0.0);
        pstate.m2.assign(vals.size(), 0.0);
        pstate.leading_missing = prev_count;
        const double weight = static_cast<double>(prev_count) / n_double;
        for (size_t i = 0; i < vals.size(); ++i) {
          const auto val = static_cast<double>(vals[i]);
          pstate.mean[i] = val / n_double;
          pstate.m2[i] = val * val * weight;
        }
        recordPartialSample(pstate, vals, state.count);
        state.partials.emplace(key, std::move(pstate));
      } else {
        auto &pstate = p_it->second;
        const size_t n_bins = std::min(pstate.mean.size(), vals.size());
        for (size_t i = 0; i < n_bins; ++i) {
          const auto val = static_cast<double>(vals[i]);
          const double delta = val - pstate.mean[i];
          pstate.mean[i] += delta / n_double;
          const double delta2 = val - pstate.mean[i];
          pstate.m2[i] += delta * delta2;
        }
        recordPartialSample(pstate, vals, state.count);
      }
    }

    for (auto &[key, pstate] : state.partials) {
      if (!frame_hist.partials.contains(key)) {
        for (size_t i = 0; i < pstate.mean.size(); ++i) {
          const double delta = -pstate.mean[i];
          pstate.mean[i] += delta / n_double;
          const double delta2 = -pstate.mean[i];
          pstate.m2[i] += delta * delta2;
        }
        ++pstate.leading_missing;
      }
    }
  }

  std::map<std::string, HistWelfordState> states_;
};

} // namespace

std::unique_ptr<DistributionFunctions> DistributionFunctions::computeMean(
    correlation::core::Trajectory &trajectory, const TrajectoryAnalyzer &analyzer,
    size_t start_frame, const AnalysisSettings &settings,
    std::function<void(float, const std::string &)> progress_callback) {

  const size_t num_frames = analyzer.getNumFrames();
  if (num_frames == 0) {
    return nullptr;
  }

  const size_t total_trajectory_frames = trajectory.getFrameCount();
  std::shared_ptr<PerFrameDistributionStore> per_frame_store;
  if (settings.populate_per_frame_store) {
    per_frame_store = std::make_shared<PerFrameDistributionStore>(total_trajectory_frames);
  }

  const size_t stride = std::max<size_t>(1, settings.frame_stride);
  const size_t sample_count = (num_frames + stride - 1) / stride;
  if (per_frame_store != nullptr) {
    per_frame_store->configureMeanFrames({
        .start_frame = start_frame,
        .sample_count = sample_count,
        .stride = stride,
    });
  }

  const size_t first_frame_atoms =
      (total_trajectory_frames > 0) ? trajectory.firstFrame().atomCount() : 0;

  // Retrieve bond cutoffs from the analyzer.
  const auto &bond_cutoffs = analyzer.getBondCutoffs();

  std::unique_ptr<DistributionFunctions> final_df;
  DoubleWelfordAccumulator welford_acc;
  std::mutex accumulate_mutex;
  std::atomic<size_t> completed_frames{0};

  auto process_and_accumulate = [&](size_t sample_idx) {
    if (settings.cancel_flag && settings.cancel_flag->load()) {
      return;
    }
    const size_t frame_idx = start_frame + sample_idx * stride;

    auto frame_df = processSingleFrame(trajectory, analyzer, frame_idx, settings, bond_cutoffs);
    if (!frame_df) {
      return;
    }

    extractFrameCurves(*frame_df, frame_idx, per_frame_store.get());

    {
      const std::scoped_lock lock(accumulate_mutex);
      if (!final_df) {
        final_df = std::move(frame_df);
        welford_acc.seed(*final_df);
      } else {
        welford_acc.update(*final_df, *frame_df);
      }
      const size_t current_completed = ++completed_frames;
      if (progress_callback) {
        progress_callback(static_cast<float>(current_completed) / static_cast<float>(sample_count),
                          "Calculating: " + std::to_string(current_completed) + " of " +
                              std::to_string(sample_count));
      }
    }
  };

  if (first_frame_atoms >= LARGE_SYSTEM_ATOM_THRESHOLD || sample_count <= 1) {
    // Large cells already saturate all cores inside each frame via TBB; stream frames
    // sequentially to keep peak RAM O(1) (one StructureAnalyzer in flight at a time).
    for (size_t sample_idx = 0; sample_idx < sample_count; ++sample_idx) {
      process_and_accumulate(sample_idx);
    }
  } else {
    tbb::parallel_for(
        tbb::blocked_range<size_t>(0, sample_count), [&](const tbb::blocked_range<size_t> &range) {
          for (size_t sample_idx = range.begin(); sample_idx != range.end(); ++sample_idx) {
            process_and_accumulate(sample_idx);
          }
        });
  }

  if (!final_df) {
    return nullptr;
  }

  welford_acc.finalize(*final_df);

  if (settings.smoothing) {
    final_df->smoothAll(settings.smoothing_sigma, settings.smoothing_kernel);
  }

  if (per_frame_store != nullptr) {
    populateMeanStoreCurves(*final_df, *per_frame_store);
    final_df->setPerFrameStore(std::move(per_frame_store));
  }

  return final_df;
}

PerFrameDistributionStore::FrameCurveArray DistributionFunctions::computeLightweightFrameCurves(
    const correlation::core::Cell &cell, const AnalysisSettings &settings,
    const BondCutoffMatrix &bond_cutoffs,
    std::array<bool, PerFrameDistributionStore::METRIC_COUNT> wanted_metrics) {
  PerFrameDistributionStore::FrameCurveArray out{};
  if (cell.atomCount() == 0) {
    return out;
  }

  const bool need_rdf = wanted_metrics[0] || wanted_metrics[3];
  const bool need_pad = wanted_metrics[1];
  const bool need_sq = wanted_metrics[2];
  const bool need_xrd = wanted_metrics[3];
  if (!need_rdf && !need_pad && !need_sq && !need_xrd) {
    return out;
  }

  AnalysisSettings light_settings = settings;
  light_settings.active_calculators.clear();
  light_settings.active_calculators["Radial Distribution Function"] = need_rdf;
  light_settings.active_calculators["Plane Angle Distribution"] = need_pad;
  light_settings.active_calculators["Static Structure Factor"] = need_sq;
  light_settings.active_calculators["XRD"] = need_xrd;

  auto cell_ptr = std::make_shared<const correlation::core::Cell>(cell);
  DistributionFunctions frame_df(cell_ptr, static_cast<real_t>(0.0), bond_cutoffs);
  frame_df.setStructureAnalyzerOwned(std::make_unique<StructureAnalyzer>(
      std::move(cell_ptr), light_settings.r_max, bond_cutoffs, true));

  const auto &factory = ::correlation::calculators::CalculatorFactory::instance();
  for (const char *calc_key : {"RDF", "PAD", "SQ"}) {
    const auto *calc = factory.getCalculator(calc_key);
    if (calc != nullptr && calc->isConfigured() &&
        (light_settings.isActive(calc->getName()) ||
         light_settings.isActive(calc->getShortName()))) {
      calc->calculateFrame(frame_df, light_settings);
    }
  }
  if (need_xrd) {
    if (const auto *xrd_calc = factory.getCalculator("XRD");
        xrd_calc != nullptr && xrd_calc->isConfigured()) {
      xrd_calc->calculateFrame(frame_df, light_settings);
    }
  }
  frame_df.setStructureAnalyzerOwned(nullptr);

  const auto &hists = frame_df.getAllHistograms();
  constexpr std::array<std::string_view, 4> HIST_KEYS{"g_r", "PAD", "S_q", "XRD"};
  for (std::size_t idx = 0; idx < PerFrameDistributionStore::METRIC_COUNT; ++idx) {
    if (!wanted_metrics.at(idx)) {
      continue;
    }
    if (const auto hit = hists.find(std::string(HIST_KEYS.at(idx))); hit != hists.end()) {
      if (const auto tit = hit->second.partials.find("Total"); tit != hit->second.partials.end()) {
        out.at(idx) = tit->second;
      }
    }
  }
  return out;
}

} // namespace correlation::analysis
