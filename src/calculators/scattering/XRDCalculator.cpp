/**
 * @file XRDCalculator.cpp
 * @brief Implementation of X-ray diffraction pattern calculations.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/scattering/XRDCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "math/Constants.hpp"
#include "math/FFTUtils.hpp"
#include "math/Precision.hpp"
#include "math/SIMDUtils.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <cmath>
#include <complex>
#include <span>
#include <stdexcept>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED = CalculatorFactory::registerTypeSafe<XRDCalculator>("XRDCalculator");

struct PartialInfoSq {
  std::string key;
  const std::vector<real_t> *data;
  std::string sym1;
  std::string sym2;
  bool is_identical;
  real_t c_i;
  real_t c_j;
};

struct QGrid {
  const std::vector<real_t> *bins{nullptr};
  real_t min{0.0};
  real_t max{0.0};
};

// Helper for linear interpolation of partial S_ij(Q)
real_t sampleSq(const QGrid &q_grid, const std::vector<real_t> &sq_data, real_t q_val) {
  if (sq_data.empty()) {
    return static_cast<real_t>(0.0);
  }
  if (q_val <= q_grid.min) {
    return sq_data.front();
  }
  if (q_val >= q_grid.max) {
    return sq_data.back();
  }
  const auto &bins = *q_grid.bins;
  const auto iterator = std::ranges::lower_bound(bins, q_val);
  const auto idx = static_cast<size_t>(std::distance(bins.begin(), iterator));
  if (idx == 0) {
    return sq_data[0];
  }
  if (idx >= bins.size() || idx >= sq_data.size()) {
    return sq_data.back();
  }
  const real_t q_0 = bins[idx - 1];
  const real_t q_1 = bins[idx];
  const real_t delta_q = q_1 - q_0;
  if (delta_q <= static_cast<real_t>(1e-12)) {
    return sq_data[idx - 1];
  }
  const real_t d_t = (q_val - q_0) / delta_q;
  return sq_data[idx - 1] + d_t * (sq_data[idx] - sq_data[idx - 1]);
}

std::vector<PartialInfoSq>
buildPartialSqList(const std::map<std::string, std::vector<real_t>> &partials,
                   const std::map<std::string, real_t> &concentrations) {
  std::vector<PartialInfoSq> partial_sq_list;
  for (const auto &[key, sq_data] : partials) {
    if (key == "Total") {
      continue;
    }
    const size_t dash_pos = key.find('-');
    if (dash_pos == std::string::npos) {
      continue;
    }
    const std::string sym1 = key.substr(0, dash_pos);
    const std::string sym2 = key.substr(dash_pos + 1);
    const real_t c_1 =
        concentrations.contains(sym1) ? concentrations.at(sym1) : static_cast<real_t>(0.0);
    const real_t c_2 =
        concentrations.contains(sym2) ? concentrations.at(sym2) : static_cast<real_t>(0.0);
    partial_sq_list.push_back({
        .key = key,
        .data = &sq_data,
        .sym1 = sym1,
        .sym2 = sym2,
        .is_identical = (sym1 == sym2),
        .c_i = c_1,
        .c_j = c_2,
    });
  }
  return partial_sq_list;
}

real_t calculateIntensityAtQ(real_t q_value, const std::map<std::string, real_t> &concentrations,
                             const std::vector<PartialInfoSq> &partial_sq_list,
                             const QGrid &q_grid) {
  if (q_value < 1e-6) {
    return 0.0;
  }

  correlation::KahanAccumulator<real_t> intensity_q;

  // 1. Self-scattering term: sum_i c_i * f_i(Q)^2
  for (const auto &[sym, concentration] : concentrations) {
    auto const form_factor = XRDCalculator::getAtomicFormFactor(sym, q_value);
    intensity_q.add(static_cast<real_t>(concentration) * form_factor * form_factor);
  }

  // 2. Inter-atomic interference term from partial S_ij(Q):
  // sum_{i <= j} (2 - delta_ij) * sqrt(c_i * c_j) * f_i(Q) * f_j(Q) * (S_ij(Q) - delta_ij)
  if (q_value >= q_grid.min && q_value <= q_grid.max) {
    for (const auto &p_sq : partial_sq_list) {
      const real_t sq_val = sampleSq(q_grid, *p_sq.data, q_value);
      const real_t f_1 = XRDCalculator::getAtomicFormFactor(p_sq.sym1, q_value);
      const real_t f_2 = XRDCalculator::getAtomicFormFactor(p_sq.sym2, q_value);
      const real_t factor = p_sq.is_identical ? static_cast<real_t>(1.0) : static_cast<real_t>(2.0);
      const real_t delta_ij =
          p_sq.is_identical ? static_cast<real_t>(1.0) : static_cast<real_t>(0.0);
      const real_t weight = factor * std::sqrt(p_sq.c_i * p_sq.c_j);

      intensity_q.add(weight * f_1 * f_2 * (sq_val - delta_ij));
    }
  }

  return std::max(static_cast<real_t>(0.0), intensity_q.value());
}
struct PartialXRD {
  const std::string *key;
  const std::vector<real_t> *integrand;
  real_t weight;
  size_t idx1{0};
  size_t idx2{0};
};

struct XrdSpeciesTable {
  std::vector<std::string> symbols;
  std::vector<real_t> concs;
  std::vector<PartialXRD> partials;
};

[[nodiscard]] XrdSpeciesTable
buildXrdSpeciesTable(const std::map<std::string, real_t> &concentrations,
                     const std::map<std::string, std::vector<real_t>> &partial_integrands,
                     const std::map<std::string, real_t> &ashcroft_weights) {
  XrdSpeciesTable table;
  std::map<std::string, size_t> symbol_to_idx;
  table.symbols.reserve(concentrations.size());
  table.concs.reserve(concentrations.size());
  for (const auto &[sym, conc] : concentrations) {
    symbol_to_idx[sym] = table.symbols.size();
    table.symbols.push_back(sym);
    table.concs.push_back(conc);
  }

  table.partials.reserve(partial_integrands.size());
  for (const auto &[key, integ] : partial_integrands) {
    const size_t dash_pos = key.find('-');
    if (dash_pos == std::string::npos) {
      continue;
    }
    const std::string sym1 = key.substr(0, dash_pos);
    const std::string sym2 = key.substr(dash_pos + 1);
    const auto it1 = symbol_to_idx.find(sym1);
    const auto it2 = symbol_to_idx.find(sym2);
    if (it1 == symbol_to_idx.end() || it2 == symbol_to_idx.end()) {
      continue;
    }
    const auto weight = static_cast<real_t>(ashcroft_weights.at(key));
    table.partials.push_back({
        .key = &key,
        .integrand = &integ,
        .weight = weight,
        .idx1 = it1->second,
        .idx2 = it2->second,
    });
  }
  return table;
}
} // namespace

void XRDCalculator::calculateFrame(correlation::analysis::DistributionFunctions &dists,
                                   const correlation::analysis::AnalysisSettings &settings) const {
  const real_t wavelength_val =
      (settings.xrd_params.lambda > 0.0) ? settings.xrd_params.lambda : static_cast<real_t>(1.5406);
  const real_t min_theta_val = (settings.xrd_params.theta_max > settings.xrd_params.theta_min)
                                   ? settings.xrd_params.theta_min
                                   : static_cast<real_t>(10.0);
  const real_t max_theta_val = (settings.xrd_params.theta_max > settings.xrd_params.theta_min)
                                   ? settings.xrd_params.theta_max
                                   : static_cast<real_t>(140.0);
  const real_t bin_width_val = (settings.xrd_params.bin_width > 0.0) ? settings.xrd_params.bin_width
                                                                     : static_cast<real_t>(0.05);

  const Wavelength wavelength{wavelength_val};
  const MinTheta min_theta{min_theta_val};
  const MaxTheta max_theta{max_theta_val};
  const BinWidth bin_width{bin_width_val};

  // Primary path: Use periodic S(Q) if available (avoid auto-dispatching finite-cluster GPU Debye)
  if (dists.getAllHistograms().contains("S_q")) {
    dists.addHistogram("XRD", calculateFromSq(dists.getHistogram("S_q"), dists.cell(),
                                              dists.getAshcroftWeights(), wavelength, min_theta,
                                              max_theta, bin_width));
    return;
  }

  // Fallback path: Use g(r)
  if (!dists.getAllHistograms().contains("g_r")) {
    const auto *rdf_calc = CalculatorFactory::instance().getCalculator("RDF");
    if (rdf_calc != nullptr) {
      rdf_calc->calculateFrame(dists, settings);
    }
  }
  if (dists.getAllHistograms().contains("g_r")) {
    dists.addHistogram("XRD",
                       calculate(dists.getHistogram("g_r"), dists.cell(),
                                 dists.getAshcroftWeights(), wavelength, min_theta, max_theta,
                                 bin_width, settings.xrd_params.use_lorch_modification));
  }
}

namespace {

[[nodiscard]] bool isUniformGrid(std::span<const real_t> r_bins, double delta_r) noexcept {
  if (r_bins.size() < 2 || delta_r <= 1e-12) {
    return false;
  }
  const double tol = std::max(1e-5, 1e-3 * delta_r);
  const auto r_start = static_cast<double>(r_bins[0]);
  for (size_t j = 1; j < r_bins.size(); ++j) {
    const double expected = r_start + static_cast<double>(j) * delta_r;
    if (std::abs(static_cast<double>(r_bins[j]) - expected) > tol) {
      return false;
    }
  }
  return true;
}

[[nodiscard]] std::vector<double> computeFftSineTransform(std::span<const real_t> integrand,
                                                          std::span<const real_t> r_bins,
                                                          double delta_r, size_t fft_len,
                                                          bool use_lorch) {
  const size_t r_count = std::min(integrand.size(), r_bins.size());
  const double r_max = (r_count > 0) ? static_cast<double>(r_bins[r_count - 1]) : 1.0;

  std::vector<std::complex<double>> buf(fft_len, std::complex<double>{0.0, 0.0});
  for (size_t j = 0; j < r_count; ++j) {
    auto val = static_cast<double>(integrand[j]);
    if (use_lorch && r_max > 1e-12) {
      const double arg = correlation::math::PI * static_cast<double>(r_bins[j]) / r_max;
      val *= (arg > 1e-12) ? (std::sin(arg) / arg) : 1.0;
    }
    buf[j] = std::complex<double>{val, 0.0};
  }

  correlation::math::computeFFT(buf, false);

  const size_t q_bins = (fft_len / 2U) + 1U;
  const double d_q = correlation::math::TWO_PI / (static_cast<double>(fft_len) * delta_r);
  const auto r_0 = static_cast<double>(r_bins[0]);
#if defined(CORRELATION_USE_FFTW3) || defined(CORRELATION_USE_MKL)
  constexpr double K_IMAG_SIGN = -1.0; // Forward DFT uses exp(-i 2pi k j / N)
#else
  constexpr double K_IMAG_SIGN = 1.0; // Built-in Cooley-Tukey uses exp(+i 2pi k j / N)
#endif
  std::vector<double> sine_table(q_bins, 0.0);
  for (size_t k = 0; k < q_bins; ++k) {
    const double q_k = static_cast<double>(k) * d_q;
    // sum f_j sin(q_k (r_0 + j dr)) = sin(q_k r_0) * Re(F_k) + sgn * cos(q_k r_0) * Im(F_k)
    const double phase = q_k * r_0;
    sine_table[k] = std::sin(phase) * buf[k].real() + K_IMAG_SIGN * std::cos(phase) * buf[k].imag();
  }
  return sine_table;
}

[[nodiscard]] double sampleCubicSineTable(std::span<const double> table, double pos) noexcept {
  if (table.empty()) {
    return 0.0;
  }
  if (pos <= 0.0) {
    return table.front();
  }
  const auto max_idx = static_cast<double>(table.size() - 1U);
  if (pos >= max_idx) {
    return table.back();
  }
  const auto idx = static_cast<size_t>(pos);
  const double frac = pos - static_cast<double>(idx);
  if (idx == 0U || idx + 2U >= table.size()) {
    return table[idx] + frac * (table[idx + 1U] - table[idx]);
  }
  // 4-point Catmull-Rom cubic interpolation on fine uniform Q-grid
  const double y_m1 = table[idx - 1U];
  const double y_0 = table[idx];
  const double y_1 = table[idx + 1U];
  const double y_2 = table[idx + 2U];
  const double a_0 = -0.5 * y_m1 + 1.5 * y_0 - 1.5 * y_1 + 0.5 * y_2;
  const double a_1 = y_m1 - 2.5 * y_0 + 2.0 * y_1 - 0.5 * y_2;
  const double a_2 = -0.5 * y_m1 + 0.5 * y_1;
  return ((a_0 * frac + a_1) * frac + a_2) * frac + y_0;
}

struct XrdFftContext {
  real_t lambda_val;
  real_t theta_min_val;
  real_t bin_width_val;
  real_t total_rho;
  double inv_dq;
  size_t num_bins;
};

void evaluateFftXrdPattern(const XrdFftContext &ctx,
                           const std::vector<std::string> &species_symbols,
                           const std::vector<real_t> &species_concs,
                           const std::vector<PartialXRD> &xrd_partials,
                           const std::vector<std::vector<double>> &partial_sine_tables,
                           std::vector<real_t> &bins_out, std::vector<real_t> &intensities) {
  const size_t num_species = species_symbols.size();
  const size_t num_xrd_partials = xrd_partials.size();
  tbb::enumerable_thread_specific<std::vector<real_t>> ff_ets(
      [num_species] { return std::vector<real_t>(num_species, static_cast<real_t>(0.0)); });

  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, ctx.num_bins), [&](const tbb::blocked_range<size_t> &range) {
        auto &form_factors = ff_ets.local();
        for (size_t i = range.begin(); i != range.end(); ++i) {
          auto const two_theta = ctx.theta_min_val + static_cast<real_t>(i) * ctx.bin_width_val;
          bins_out[i] = two_theta;

          auto const theta_rad =
              static_cast<real_t>((two_theta / 2.0) * correlation::math::DEG_TO_RAD);
          auto const q_value = static_cast<real_t>(correlation::math::FOUR_PI *
                                                   std::sin(theta_rad) / ctx.lambda_val);

          if (q_value < static_cast<real_t>(1e-6)) {
            intensities[i] = static_cast<real_t>(0.0);
            continue;
          }

          correlation::KahanAccumulator<real_t> intensity_q;
          for (size_t s_idx = 0; s_idx < num_species; ++s_idx) {
            const real_t form_factor =
                XRDCalculator::getAtomicFormFactor(species_symbols[s_idx], q_value);
            form_factors[s_idx] = form_factor;
            intensity_q.add(species_concs[s_idx] * form_factor * form_factor);
          }

          const double q_pos = static_cast<double>(q_value) * ctx.inv_dq;
          const real_t rho_prefactor = correlation::math::FOUR_PI * ctx.total_rho / q_value;
          for (size_t partial_idx = 0; partial_idx < num_xrd_partials; ++partial_idx) {
            const PartialXRD &partial_xrd = xrd_partials[partial_idx];
            const auto integral =
                static_cast<real_t>(sampleCubicSineTable(partial_sine_tables[partial_idx], q_pos));
            intensity_q.add(form_factors[partial_xrd.idx1] * form_factors[partial_xrd.idx2] *
                            rho_prefactor * integral);
          }
          intensities[i] = intensity_q.value();
        }
      });
}

} // namespace

correlation::analysis::Histogram XRDCalculator::calculate(
    const correlation::analysis::Histogram &g_r_hist, const correlation::core::Cell &cell,
    const std::map<std::string, real_t> &ashcroft_weights, Wavelength lambda, MinTheta theta_min,
    MaxTheta theta_max, BinWidth bin_width, bool use_lorch_modification) {
  real_t const lambda_val = lambda.value;
  real_t const theta_min_val = theta_min.value;
  real_t const theta_max_val = theta_max.value;
  real_t const bin_width_val = bin_width.value;

  if (bin_width_val <= 0) {
    throw std::invalid_argument("Bin width must be positive.");
  }
  if (g_r_hist.bins.size() < 2) {
    throw std::invalid_argument("g(r) histogram must contain at least 2 bins.");
  }
  if (lambda_val <= 0.0) {
    throw std::invalid_argument("Wavelength lambda must be strictly positive.");
  }
  if (theta_max_val < theta_min_val) {
    throw std::invalid_argument("theta_max must be >= theta_min.");
  }
  if (cell.volume() <= static_cast<real_t>(0.0)) {
    throw std::invalid_argument("Cell volume must be strictly positive.");
  }

  const auto &r_bins = g_r_hist.bins;
  const real_t delta_r = r_bins[1] - r_bins[0];
  const real_t total_rho = static_cast<real_t>(cell.atomCount()) / cell.volume();

  const size_t num_bins = static_cast<size_t>((theta_max_val - theta_min_val) / bin_width_val) + 1;
  correlation::analysis::Histogram xrd_hist;
  xrd_hist.x_label = "2θ";
  xrd_hist.title = "XRD Pattern";
  xrd_hist.y_label = "Intensity";
  xrd_hist.x_unit = "°";
  xrd_hist.y_unit = "Intensity";
  xrd_hist.description = "X-Ray Diffraction Pattern";
  xrd_hist.file_suffix = "_XRD";
  xrd_hist.bins.resize(num_bins);
  std::vector<real_t> intensities(num_bins, 0.0);

  const auto partial_integrands = calculatePartialIntegrands(g_r_hist, ashcroft_weights, delta_r);
  const auto concentrations = calculateConcentrations(cell);
  const auto xrd_table = buildXrdSpeciesTable(concentrations, partial_integrands, ashcroft_weights);
  const auto &species_symbols = xrd_table.symbols;
  const auto &species_concs = xrd_table.concs;
  const auto &xrd_partials = xrd_table.partials;
  const size_t num_xrd_partials = xrd_partials.size();
  const size_t num_species = species_symbols.size();

  const size_t r_count = r_bins.size();
  const auto delta_r_d = static_cast<double>(delta_r);
  const double q_max_theta =
      static_cast<double>(correlation::math::FOUR_PI) / static_cast<double>(lambda_val);
  const double q_nyquist = (delta_r_d > 1e-12) ? (correlation::math::PI / delta_r_d) : 0.0;
  const bool use_fft_path = isUniformGrid(r_bins, delta_r_d) && (q_max_theta < 0.95 * q_nyquist);

  if (use_fft_path) {
    // Zero-padded O(N_r log N_r) FFT sine transform per partial + O(1) cubic interpolation per 2θ
    const size_t fft_len =
        correlation::math::findNextGoodFFTSize(std::max<size_t>(16384U, r_count * 8U));
    const double inv_dq = (static_cast<double>(fft_len) * delta_r_d) / correlation::math::TWO_PI;

    std::vector<std::vector<double>> partial_sine_tables(num_xrd_partials);
    tbb::parallel_for(static_cast<size_t>(0), num_xrd_partials, [&](size_t partial_idx) {
      partial_sine_tables[partial_idx] = computeFftSineTransform(
          *xrd_partials[partial_idx].integrand, r_bins, delta_r_d, fft_len, use_lorch_modification);
    });

    evaluateFftXrdPattern(
        XrdFftContext{
            .lambda_val = lambda_val,
            .theta_min_val = theta_min_val,
            .bin_width_val = bin_width_val,
            .total_rho = total_rho,
            .inv_dq = inv_dq,
            .num_bins = num_bins,
        },
        species_symbols, species_concs, xrd_partials, partial_sine_tables, xrd_hist.bins,
        intensities);

    xrd_hist.partials["Total"] = std::move(intensities);
    return xrd_hist;
  }

  // Fallback direct SIMD path for non-uniform grids or extreme Q > Q_nyquist
  struct XrdThreadScratch {
    std::vector<real_t> sinqr;
    std::vector<real_t> form_factors;
  };
  tbb::enumerable_thread_specific<XrdThreadScratch> scratch_ets([&] {
    return XrdThreadScratch{
        .sinqr = std::vector<real_t>(r_count, static_cast<real_t>(0.0)),
        .form_factors = std::vector<real_t>(num_species, static_cast<real_t>(0.0)),
    };
  });

  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, num_bins), [&](const tbb::blocked_range<size_t> &range) {
        auto &scratch = scratch_ets.local();
        auto &sinqr = scratch.sinqr;
        auto &form_factors = scratch.form_factors;

        for (size_t i = range.begin(); i != range.end(); ++i) {
          auto const two_theta = theta_min_val + static_cast<real_t>(i) * bin_width_val;
          xrd_hist.bins[i] = two_theta;

          auto const theta_rad =
              static_cast<real_t>((two_theta / 2.0) * correlation::math::DEG_TO_RAD);
          auto const q_value =
              static_cast<real_t>(correlation::math::FOUR_PI * std::sin(theta_rad) / lambda_val);

          if (q_value < 1e-6) {
            intensities[i] = 0.0;
            continue;
          }

          correlation::KahanAccumulator<real_t> intensity_q;

          for (size_t s_idx = 0; s_idx < num_species; ++s_idx) {
            const real_t form_factor = getAtomicFormFactor(species_symbols[s_idx], q_value);
            form_factors[s_idx] = form_factor;
            intensity_q.add(species_concs[s_idx] * form_factor * form_factor);
          }

          // Precompute sin(Q*r) * optional Lorch window once per theta step (matching FFT path)
          const real_t r_max_val = r_bins.empty() ? static_cast<real_t>(0.0) : r_bins.back();
          for (size_t j = 0; j < r_count; ++j) {
            real_t lorch = static_cast<real_t>(1.0);
            if (use_lorch_modification && r_max_val > static_cast<real_t>(1e-12) &&
                r_bins[j] > static_cast<real_t>(1e-12)) {
              const real_t arg = static_cast<real_t>(correlation::math::PI) * r_bins[j] / r_max_val;
              lorch = std::sin(arg) / arg;
            }
            sinqr[j] = std::sin(q_value * r_bins[j]) * lorch;
          }

          const real_t rho_prefactor = correlation::math::FOUR_PI * total_rho / q_value;
          for (size_t partial_idx = 0; partial_idx < num_xrd_partials; ++partial_idx) {
            const PartialXRD &partial_xrd = xrd_partials[partial_idx];
            const size_t pcount = std::min(partial_xrd.integrand->size(), r_count);
            auto const integral = static_cast<real_t>(
                correlation::math::simdDot(partial_xrd.integrand->data(), sinqr.data(), pcount));
            intensity_q.add(form_factors[partial_xrd.idx1] * form_factors[partial_xrd.idx2] *
                            rho_prefactor * integral);
          }

          intensities[i] = intensity_q.value();
        }
      });

  xrd_hist.partials["Total"] = std::move(intensities);

  return xrd_hist;
}

real_t XRDCalculator::getAtomicFormFactor(const std::string &symbol, real_t q_value) {
  const auto &coeffs = correlation::physics::getAtomicFormFactors(symbol);
  const auto s_value = (q_value / correlation::math::FOUR_PI);
  const real_t s_squared = s_value * s_value;
  auto form_factor = static_cast<real_t>(coeffs.at(10));
  for (size_t i = 0; i < 5; ++i) {
    form_factor +=
        static_cast<real_t>(coeffs.at(2 * i) * std::exp(-coeffs.at((2 * i) + 1) * s_squared));
  }
  return form_factor;
}

std::map<std::string, real_t>
XRDCalculator::calculateConcentrations(const correlation::core::Cell &cell) {
  std::map<std::string, real_t> concentrations;
  const auto total_atoms = static_cast<real_t>(cell.atomCount());
  if (total_atoms == 0) {
    return concentrations;
  }
  for (const auto &elem : cell.elements()) {
    real_t count = 0;
    for (const auto &atom : cell.atoms()) {
      if (atom.element().symbol == elem.symbol) {
        count++;
      }
    }
    concentrations[elem.symbol] = count / total_atoms;
  }
  return concentrations;
}

correlation::analysis::Histogram XRDCalculator::calculateFromSq(
    const correlation::analysis::Histogram &s_q_hist, const correlation::core::Cell &cell,
    const std::map<std::string, real_t> & /*ashcroft_weights*/, Wavelength lambda,
    MinTheta theta_min, MaxTheta theta_max, BinWidth bin_width) {
  real_t const lambda_val = lambda.value;
  real_t const theta_min_val = theta_min.value;
  real_t const theta_max_val = theta_max.value;
  real_t const bin_width_val = bin_width.value;

  if (bin_width_val <= 0) {
    throw std::invalid_argument("Bin width must be positive.");
  }
  if (s_q_hist.bins.empty()) {
    throw std::invalid_argument("S(Q) histogram bins must not be empty.");
  }
  if (lambda_val <= 0.0) {
    throw std::invalid_argument("Wavelength lambda must be strictly positive.");
  }
  if (theta_max_val < theta_min_val) {
    throw std::invalid_argument("theta_max must be >= theta_min.");
  }

  const size_t num_bins = static_cast<size_t>((theta_max_val - theta_min_val) / bin_width_val) + 1;
  correlation::analysis::Histogram xrd_hist;
  xrd_hist.x_label = "2θ";
  xrd_hist.title = "XRD Pattern";
  xrd_hist.y_label = "Intensity";
  xrd_hist.x_unit = "°";
  xrd_hist.y_unit = "Intensity";
  xrd_hist.description = "X-Ray Diffraction Pattern (from S(Q))";
  xrd_hist.file_suffix = "_XRD";
  xrd_hist.bins.resize(num_bins);
  std::vector<real_t> intensities(num_bins, 0.0);

  auto concentrations = calculateConcentrations(cell);
  const auto &q_bins = s_q_hist.bins;
  real_t const q_min = q_bins.front();
  real_t const q_max = q_bins.back();

  QGrid q_grid{.bins = &q_bins, .min = q_min, .max = q_max};
  auto partial_sq_list = buildPartialSqList(s_q_hist.partials, concentrations);

  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, num_bins), [&](const tbb::blocked_range<size_t> &range) {
        for (size_t i = range.begin(); i != range.end(); ++i) {
          auto const two_theta = theta_min_val + static_cast<real_t>(i) * bin_width_val;
          xrd_hist.bins[i] = two_theta;

          auto const theta_rad =
              static_cast<real_t>((two_theta / 2.0) * correlation::math::DEG_TO_RAD);
          auto const q_value =
              static_cast<real_t>(correlation::math::FOUR_PI * std::sin(theta_rad) / lambda_val);

          intensities[i] = calculateIntensityAtQ(q_value, concentrations, partial_sq_list, q_grid);
        }
      });

  xrd_hist.partials["Total"] = std::move(intensities);
  return xrd_hist;
}

std::map<std::string, std::vector<real_t>>
XRDCalculator::calculatePartialIntegrands(const correlation::analysis::Histogram &g_r_hist,
                                          const std::map<std::string, real_t> &ashcroft_weights,
                                          real_t delta_r) {
  std::map<std::string, std::vector<real_t>> partial_integrands;
  const auto &r_bins = g_r_hist.bins;
  for (const auto &[key, g_partial] : g_r_hist.partials) {
    if (key == "Total") {
      continue;
    }
    real_t const weight = ashcroft_weights.at(key);
    partial_integrands[key].resize(g_partial.size());
    for (size_t k = 0; k < g_partial.size(); ++k) {
      partial_integrands[key][k] = r_bins[k] * (g_partial[k] - weight) * delta_r;
    }
  }
  return partial_integrands;
}

} // namespace correlation::calculators
