/**
 * @file SteinhardtCalculator.cpp
 * @brief Implementation of Steinhardt bond-order parameters.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/SteinhardtCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/detail/SteinhardtInternal.hpp"
#include "math/Constants.hpp"
#include "math/Precision.hpp"

#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
#include "calculators/gpu/GPUSteinhardtCalculator.hpp"
#endif

#include <cmath>
#include <complex>
#include <map>
#include <stdexcept>
#include <string>
#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>
#include <utility>
#include <vector>

namespace correlation::calculators {

namespace {

using namespace steinhardt_detail;

// Static registration of the calculator in the factory
const bool REGISTERED =
    CalculatorFactory::registerTypeSafe<SteinhardtCalculator>("SteinhardtCalculator");

using SteinhardtParams = SteinhardtCalculator::SteinhardtParams;

struct HistogramConfigs {
  size_t bins_q{100};
  real_t q_max{static_cast<real_t>(1.0)};
  real_t step_q{static_cast<real_t>(0.01)};
  size_t bins_w4{100};
  real_t w4_min{static_cast<real_t>(-0.5)};
  real_t w4_max{static_cast<real_t>(0.5)};
  real_t step_w4{static_cast<real_t>(0.01)};
  size_t bins_w6{100};
  real_t w6_min{static_cast<real_t>(-0.2)};
  real_t w6_max{static_cast<real_t>(0.2)};
  real_t step_w6{static_cast<real_t>(0.004)};
};

void normalizeHistogramMap(std::map<std::string, std::vector<real_t>> &partials, real_t factor) {
  if (factor <= static_cast<real_t>(0.0)) {
    return;
  }
  for (auto &[key, vec] : partials) {
    for (auto &val : vec) {
      val /= factor;
    }
  }
}

struct BinningConfig {
  real_t min_val;
  real_t max_val;
  real_t d_val;
};

void addValueToHistogram(std::map<std::string, std::vector<real_t>> &partials,
                         const std::string &symbol, real_t val, BinningConfig config) {
  if (val >= config.min_val && val <= config.max_val) {
    auto bin_idx = static_cast<size_t>((val - config.min_val) / config.d_val);
    auto &symbol_vec = partials[symbol];
    if (bin_idx == symbol_vec.size() && !symbol_vec.empty()) {
      bin_idx = symbol_vec.size() - 1;
    }
    if (bin_idx < symbol_vec.size()) {
      symbol_vec[bin_idx] += static_cast<real_t>(1.0);
      partials["Total"][bin_idx] += static_cast<real_t>(1.0);
    }
  }
}

void initHistogramMap(std::map<std::string, std::vector<real_t>> &partials,
                      const std::vector<std::string> &element_symbols, size_t bins) {
  for (const auto &sym : element_symbols) {
    partials[sym].assign(bins, static_cast<real_t>(0.0));
  }
  partials["Total"].assign(bins, static_cast<real_t>(0.0));
}

void accumulateHistogramMap(std::map<std::string, std::vector<real_t>> &dest,
                            const std::map<std::string, std::vector<real_t>> &src) {
  for (const auto &[key, vec] : src) {
    auto &dest_vec = dest[key];
    for (size_t bin_idx = 0; bin_idx < vec.size(); ++bin_idx) {
      dest_vec[bin_idx] += vec[bin_idx];
    }
  }
}

void copyPartialsToHistogram(correlation::analysis::Histogram &hist,
                             const std::map<std::string, std::vector<real_t>> &partials) {
  for (const auto &[key, vec] : partials) {
    hist.partials[key] = vec;
  }
}

struct SteinhardtHistograms {
  correlation::analysis::Histogram *hist_q4{nullptr};
  correlation::analysis::Histogram *hist_q6{nullptr};
  correlation::analysis::Histogram *hist_w4{nullptr};
  correlation::analysis::Histogram *hist_w6{nullptr};
  correlation::analysis::Histogram *hist_q4_bar{nullptr};
  correlation::analysis::Histogram *hist_q6_bar{nullptr};
};

struct ThreadLocalHist {
  std::map<std::string, std::vector<real_t>> partials_q4;
  std::map<std::string, std::vector<real_t>> partials_q6;
  std::map<std::string, std::vector<real_t>> partials_w4;
  std::map<std::string, std::vector<real_t>> partials_w6;
  std::map<std::string, std::vector<real_t>> partials_q4_bar;
  std::map<std::string, std::vector<real_t>> partials_q6_bar;
  real_t num_atoms_f{0.0};
};

void initAllPartials(ThreadLocalHist &local, const std::vector<std::string> &symbols,
                     const HistogramConfigs &configs) {
  initHistogramMap(local.partials_q4, symbols, configs.bins_q);
  initHistogramMap(local.partials_q6, symbols, configs.bins_q);
  initHistogramMap(local.partials_w4, symbols, configs.bins_w4);
  initHistogramMap(local.partials_w6, symbols, configs.bins_w6);
  initHistogramMap(local.partials_q4_bar, symbols, configs.bins_q);
  initHistogramMap(local.partials_q6_bar, symbols, configs.bins_q);
}

void accumulateAllPartials(ThreadLocalHist &dest, const ThreadLocalHist &src) {
  accumulateHistogramMap(dest.partials_q4, src.partials_q4);
  accumulateHistogramMap(dest.partials_q6, src.partials_q6);
  accumulateHistogramMap(dest.partials_w4, src.partials_w4);
  accumulateHistogramMap(dest.partials_w6, src.partials_w6);
  accumulateHistogramMap(dest.partials_q4_bar, src.partials_q4_bar);
  accumulateHistogramMap(dest.partials_q6_bar, src.partials_q6_bar);
}

void copyAllPartials(const SteinhardtHistograms &hists, const ThreadLocalHist &accum) {
  if (hists.hist_q4 != nullptr) {
    copyPartialsToHistogram(*hists.hist_q4, accum.partials_q4);
  }
  if (hists.hist_q6 != nullptr) {
    copyPartialsToHistogram(*hists.hist_q6, accum.partials_q6);
  }
  if (hists.hist_w4 != nullptr) {
    copyPartialsToHistogram(*hists.hist_w4, accum.partials_w4);
  }
  if (hists.hist_w6 != nullptr) {
    copyPartialsToHistogram(*hists.hist_w6, accum.partials_w6);
  }
  if (hists.hist_q4_bar != nullptr) {
    copyPartialsToHistogram(*hists.hist_q4_bar, accum.partials_q4_bar);
  }
  if (hists.hist_q6_bar != nullptr) {
    copyPartialsToHistogram(*hists.hist_q6_bar, accum.partials_q6_bar);
  }
}

void populateHistograms(const correlation::core::Cell &cell,
                        const correlation::analysis::StructureAnalyzer *neighbors,
                        const SteinhardtParams &params, HistogramConfigs configs,
                        const SteinhardtHistograms &hists) {
  const auto &atoms = cell.atoms();
  const auto &neighbor_graph = neighbors->neighborGraph();
  size_t const num_atoms = atoms.size();

  // Collect element symbols for pre-sizing thread-local maps
  std::vector<std::string> element_symbols;
  for (const auto &elem : cell.elements()) {
    element_symbols.push_back(elem.symbol);
  }

  BinningConfig const config_q{
      .min_val = static_cast<real_t>(0.0),
      .max_val = configs.q_max,
      .d_val = configs.step_q,
  };
  BinningConfig const config_w4{
      .min_val = configs.w4_min,
      .max_val = configs.w4_max,
      .d_val = configs.step_w4,
  };
  BinningConfig const config_w6{
      .min_val = configs.w6_min,
      .max_val = configs.w6_max,
      .d_val = configs.step_w6,
  };

  tbb::enumerable_thread_specific<ThreadLocalHist> ets([&] {
    ThreadLocalHist local;
    initAllPartials(local, element_symbols, configs);
    return local;
  });

  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, num_atoms), [&](const tbb::blocked_range<size_t> &range) {
        auto &local = ets.local();

        for (size_t i = range.begin(); i != range.end(); ++i) {
          if (neighbor_graph.getNeighbors(i).size() < 2) {
            continue;
          }

          local.num_atoms_f += static_cast<real_t>(1.0);
          const std::string &symbol = atoms[i].element().symbol;

          addValueToHistogram(local.partials_q4, symbol, params.Q4[i], config_q);
          addValueToHistogram(local.partials_q6, symbol, params.Q6[i], config_q);
          addValueToHistogram(local.partials_w4, symbol, params.W4_hat[i], config_w4);
          addValueToHistogram(local.partials_w6, symbol, params.W6_hat[i], config_w6);
          addValueToHistogram(local.partials_q4_bar, symbol, params.Q4_bar[i], config_q);
          addValueToHistogram(local.partials_q6_bar, symbol, params.Q6_bar[i], config_q);
        }
      });

  // Reduce thread-local histograms
  ThreadLocalHist reduced;
  initAllPartials(reduced, element_symbols, configs);

  auto num_atoms_f = static_cast<real_t>(0.0);
  for (const auto &local : ets) {
    num_atoms_f += local.num_atoms_f;
    accumulateAllPartials(reduced, local);
  }

  if (num_atoms_f > static_cast<real_t>(0.0)) {
    normalizeHistogramMap(reduced.partials_q4, num_atoms_f * configs.step_q);
    normalizeHistogramMap(reduced.partials_q6, num_atoms_f * configs.step_q);
    normalizeHistogramMap(reduced.partials_w4, num_atoms_f * configs.step_w4);
    normalizeHistogramMap(reduced.partials_w6, num_atoms_f * configs.step_w6);
    normalizeHistogramMap(reduced.partials_q4_bar, num_atoms_f * configs.step_q);
    normalizeHistogramMap(reduced.partials_q6_bar, num_atoms_f * configs.step_q);
  }

  copyAllPartials(hists, reduced);
}

} // namespace

void SteinhardtCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {
#if defined(CORRELATION_USE_CUDA) || defined(CORRELATION_USE_HIP)
  static const GPUSteinhardtCalculator GPU_CALC;
  if (GPU_CALC.hasGPU() && dists.neighbors() != nullptr) {
    GPU_CALC.calculateFrame(dists, settings);
    return;
  }
#else
  (void)settings;
#endif
  auto histograms = calculate(dists.cell(), dists.neighbors());
  for (auto &[name, hist] : histograms) {
    dists.addHistogram(name, std::move(hist));
  }
}

SteinhardtCalculator::SteinhardtParams
SteinhardtCalculator::calculatePerAtom(const correlation::core::Cell &cell,
                                       const correlation::analysis::StructureAnalyzer *neighbors,
                                       SteinhardtOptions options) {
  if (neighbors == nullptr) {
    throw std::logic_error("Cannot calculate Steinhardt Parameters. Neighbor list has not been "
                           "computed.");
  }

  const auto &atoms = cell.atoms();
  const auto &neighbor_graph = neighbors->neighborGraph();
  size_t const num_atoms = atoms.size();

  // 1. Compute Q4, Q6, W4_hat, W6_hat for all atoms (Pass 1)
  SteinhardtParams params;
  params.Q4.resize(num_atoms, static_cast<real_t>(0.0));
  params.Q6.resize(num_atoms, static_cast<real_t>(0.0));
  params.W4_hat.resize(num_atoms, static_cast<real_t>(0.0));
  params.W6_hat.resize(num_atoms, static_cast<real_t>(0.0));
  params.Q4_bar.resize(num_atoms, static_cast<real_t>(0.0));
  params.Q6_bar.resize(num_atoms, static_cast<real_t>(0.0));

  if (options.keep_q6m) {
    params.q6m_normalized = std::vector<std::complex<real_t>>(
        num_atoms * 13, {static_cast<real_t>(0.0), static_cast<real_t>(0.0)});
  }

  std::vector<AtomHarmonicVectors> all_vecs(num_atoms);

  const auto global_q4_factor = static_cast<real_t>(std::sqrt(correlation::math::FOUR_PI / 9.0));
  const auto global_q6_factor = static_cast<real_t>(std::sqrt(correlation::math::FOUR_PI / 13.0));
  GlobalSteinhardtFactors const factors{
      .global_q4_factor = global_q4_factor,
      .global_q6_factor = global_q6_factor,
  };

  tbb::parallel_for(tbb::blocked_range<size_t>(0, num_atoms),
                    [&](const tbb::blocked_range<size_t> &range) {
                      for (size_t i = range.begin(); i != range.end(); ++i) {
                        all_vecs[i] = computeHarmonicVectors(i, neighbor_graph);
                        auto const res = computeSingleAtomInvariants(all_vecs[i], factors);
                        params.Q4[i] = res.Q4;
                        params.Q6[i] = res.Q6;
                        params.W4_hat[i] = res.W4_hat;
                        params.W6_hat[i] = res.W6_hat;

                        if (options.keep_q6m && params.q6m_normalized.has_value()) {
                          auto &q6m_norm = *params.q6m_normalized;
                          auto sum_sq = static_cast<real_t>(0.0);
                          for (size_t m_idx = 0; m_idx < 13; ++m_idx) {
                            sum_sq += std::norm(all_vecs[i].q6m.at(m_idx));
                          }
                          const real_t norm = std::sqrt(sum_sq);
                          const real_t inv_norm = (norm > static_cast<real_t>(1e-12))
                                                      ? (static_cast<real_t>(1.0) / norm)
                                                      : static_cast<real_t>(0.0);
                          for (size_t m_idx = 0; m_idx < 13; ++m_idx) {
                            q6m_norm[i * 13 + m_idx] = all_vecs[i].q6m.at(m_idx) * inv_norm;
                          }
                        }
                      }
                    });

  // 2. Lechner-Dellago local averaging (Pass 2)
  tbb::parallel_for(tbb::blocked_range<size_t>(0, num_atoms),
                    [&](const tbb::blocked_range<size_t> &range) {
                      for (size_t i = range.begin(); i != range.end(); ++i) {
                        auto const [q4_bar, q6_bar] =
                            computeLechnerDellagoAveraged(i, neighbor_graph, all_vecs, factors);
                        params.Q4_bar[i] = q4_bar;
                        params.Q6_bar[i] = q6_bar;
                      }
                    });

  return params;
}

std::map<std::string, correlation::analysis::Histogram>
SteinhardtCalculator::calculate(const correlation::core::Cell &cell,
                                const correlation::analysis::StructureAnalyzer *neighbors) {
  SteinhardtParams const params = calculatePerAtom(cell, neighbors);

  // 3. Initialize Histograms
  size_t const bins_q = 100;
  auto const q_max = static_cast<real_t>(1.0);
  real_t const d_q = q_max / static_cast<real_t>(bins_q);

  size_t const bins_w4 = 100;
  auto const w4_min = static_cast<real_t>(-0.5);
  auto const w4_max = static_cast<real_t>(0.5);
  real_t const d_w4 = (w4_max - w4_min) / static_cast<real_t>(bins_w4);

  size_t const bins_w6 = 100;
  auto const w6_min = static_cast<real_t>(-0.2);
  auto const w6_max = static_cast<real_t>(0.2);
  real_t const d_w6 = (w6_max - w6_min) / static_cast<real_t>(bins_w6);

  correlation::analysis::Histogram hist_q4;
  hist_q4.x_label = "Q4";
  hist_q4.title = "Steinhardt Q4 Interface Parameter";
  hist_q4.y_label = "Probability";
  hist_q4.x_unit = "dimensionless";
  hist_q4.y_unit = "counts";
  hist_q4.description = "Steinhardt Q4 Bond Orientational Order Parameter";
  hist_q4.file_suffix = "_Q4";
  hist_q4.bins.resize(bins_q);
  for (size_t bin_idx = 0; bin_idx < bins_q; ++bin_idx) {
    hist_q4.bins[bin_idx] = (static_cast<real_t>(bin_idx) + static_cast<real_t>(0.5)) * d_q;
  }

  correlation::analysis::Histogram hist_q6;
  hist_q6.x_label = "Q6";
  hist_q6.title = "Steinhardt Q6 Interface Parameter";
  hist_q6.y_label = "Probability";
  hist_q6.x_unit = "dimensionless";
  hist_q6.y_unit = "counts";
  hist_q6.description = "Steinhardt Q6 Bond Orientational Order Parameter";
  hist_q6.file_suffix = "_Q6";
  hist_q6.bins.resize(bins_q);
  for (size_t bin_idx = 0; bin_idx < bins_q; ++bin_idx) {
    hist_q6.bins[bin_idx] = (static_cast<real_t>(bin_idx) + static_cast<real_t>(0.5)) * d_q;
  }

  correlation::analysis::Histogram hist_w4;
  hist_w4.x_label = "W4_hat";
  hist_w4.title = "Steinhardt W4_hat Parameter";
  hist_w4.y_label = "Probability";
  hist_w4.x_unit = "dimensionless";
  hist_w4.y_unit = "counts";
  hist_w4.description = "Steinhardt Normalized W4 Bond Orientational Order Parameter";
  hist_w4.file_suffix = "_W4_hat";
  hist_w4.bins.resize(bins_w4);
  for (size_t bin_idx = 0; bin_idx < bins_w4; ++bin_idx) {
    hist_w4.bins[bin_idx] =
        w4_min + (static_cast<real_t>(bin_idx) + static_cast<real_t>(0.5)) * d_w4;
  }

  correlation::analysis::Histogram hist_w6;
  hist_w6.x_label = "W6_hat";
  hist_w6.title = "Steinhardt W6_hat Parameter";
  hist_w6.y_label = "Probability";
  hist_w6.x_unit = "dimensionless";
  hist_w6.y_unit = "counts";
  hist_w6.description = "Steinhardt Normalized W6 Bond Orientational Order Parameter";
  hist_w6.file_suffix = "_W6_hat";
  hist_w6.bins.resize(bins_w6);
  for (size_t bin_idx = 0; bin_idx < bins_w6; ++bin_idx) {
    hist_w6.bins[bin_idx] =
        w6_min + (static_cast<real_t>(bin_idx) + static_cast<real_t>(0.5)) * d_w6;
  }

  correlation::analysis::Histogram hist_q4_bar;
  hist_q4_bar.x_label = "Q4_bar";
  hist_q4_bar.title = "Lechner-Dellago Averaged Q4_bar Parameter";
  hist_q4_bar.y_label = "Probability";
  hist_q4_bar.x_unit = "dimensionless";
  hist_q4_bar.y_unit = "counts";
  hist_q4_bar.description = "Lechner-Dellago Locally Averaged Q4 Order Parameter";
  hist_q4_bar.file_suffix = "_Q4_bar";
  hist_q4_bar.bins.resize(bins_q);
  for (size_t bin_idx = 0; bin_idx < bins_q; ++bin_idx) {
    hist_q4_bar.bins[bin_idx] = (static_cast<real_t>(bin_idx) + static_cast<real_t>(0.5)) * d_q;
  }

  correlation::analysis::Histogram hist_q6_bar;
  hist_q6_bar.x_label = "Q6_bar";
  hist_q6_bar.title = "Lechner-Dellago Averaged Q6_bar Parameter";
  hist_q6_bar.y_label = "Probability";
  hist_q6_bar.x_unit = "dimensionless";
  hist_q6_bar.y_unit = "counts";
  hist_q6_bar.description = "Lechner-Dellago Locally Averaged Q6 Order Parameter";
  hist_q6_bar.file_suffix = "_Q6_bar";
  hist_q6_bar.bins.resize(bins_q);
  for (size_t bin_idx = 0; bin_idx < bins_q; ++bin_idx) {
    hist_q6_bar.bins[bin_idx] = (static_cast<real_t>(bin_idx) + static_cast<real_t>(0.5)) * d_q;
  }

  // 4. Populate Histograms
  HistogramConfigs const configs{
      .bins_q = bins_q,
      .q_max = q_max,
      .step_q = d_q,
      .bins_w4 = bins_w4,
      .w4_min = w4_min,
      .w4_max = w4_max,
      .step_w4 = d_w4,
      .bins_w6 = bins_w6,
      .w6_min = w6_min,
      .w6_max = w6_max,
      .step_w6 = d_w6,
  };
  SteinhardtHistograms const hists_bundle{
      .hist_q4 = &hist_q4,
      .hist_q6 = &hist_q6,
      .hist_w4 = &hist_w4,
      .hist_w6 = &hist_w6,
      .hist_q4_bar = &hist_q4_bar,
      .hist_q6_bar = &hist_q6_bar,
  };
  populateHistograms(cell, neighbors, params, configs, hists_bundle);

  std::map<std::string, correlation::analysis::Histogram> hists;
  hists["Q4"] = std::move(hist_q4);
  hists["Q6"] = std::move(hist_q6);
  hists["W4_hat"] = std::move(hist_w4);
  hists["W6_hat"] = std::move(hist_w6);
  hists["Q4_bar"] = std::move(hist_q4_bar);
  hists["Q6_bar"] = std::move(hist_q6_bar);

  return hists;
}

} // namespace correlation::calculators
