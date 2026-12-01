/**
 * @file LocalEntropyCalculator.cpp
 * @brief Implementation of the Local Entropic Fingerprint order parameter.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/LocalEntropyCalculator.hpp"
#include "analysis/StructureAnalyzer.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "math/Constants.hpp"
#include "math/LinearAlgebra.hpp"
#include "math/Precision.hpp"

#include <algorithm>
#include <cmath>
#include <map>
#include <string>
#include <vector>

#include <tbb/blocked_range.h>
#include <tbb/enumerable_thread_specific.h>
#include <tbb/parallel_for.h>

namespace correlation::calculators {

namespace {
// Static registration of the calculator in the factory
const bool REGISTERED =
    CalculatorFactory::registerTypeSafe<LocalEntropyCalculator>("LocalEntropyCalculator");

struct SearchGridConfig {
  int K_x = 1;
  int K_y = 1;
  int K_z = 1;
  int max_dx = 1;
  int max_dy = 1;
  int max_dz = 1;
};

[[nodiscard]] inline real_t wrapUnit(real_t val) noexcept {
  real_t const res = std::fmod(val, static_cast<real_t>(1.0));
  return (res < 0.0) ? res + static_cast<real_t>(1.0) : res;
}

[[nodiscard]] inline correlation::math::Vector3<real_t>
wrapFractional(const correlation::math::Vector3<real_t> &frac) noexcept {
  return {wrapUnit(frac.x()), wrapUnit(frac.y()), wrapUnit(frac.z())};
}

struct PeriodicShift {
  int wrap = 0;
  int shift = 0;
};

[[nodiscard]] inline PeriodicShift computePeriodicShift(int index, int grid_k) noexcept {
  int const shift = (index >= 0) ? (index / grid_k) : ((index - grid_k + 1) / grid_k);
  int const wrap = index - shift * grid_k;
  return {.wrap = wrap, .shift = shift};
}

/**
 * @brief Spatial cell-grid structure for dedicated geometric neighbor distance queries.
 */
struct MetricNeighborGrid {
  SearchGridConfig grid;
  std::vector<int> atom_bin;
  std::vector<size_t> bin_offsets;
  std::vector<size_t> bin_indices;
  std::vector<correlation::math::Vector3<real_t>> wrapped_positions;

  struct QueryContext {
    size_t atom_idx = 0;
    correlation::math::Vector3<real_t> pos_i;
    real_t cutoff_sq = 0.0;
    bool ignore_self_periodic = false;
  };

  void build(const correlation::core::Cell &cell, real_t cutoff) {
    const size_t num_atoms = cell.atomCount();
    atom_bin.resize(num_atoms);
    wrapped_positions.resize(num_atoms);
    if (num_atoms == 0 || cutoff <= 0.0) {
      return;
    }

    const auto &lattice = cell.latticeVectors();
    const auto &inv_lattice = cell.inverseLatticeVectors();

    real_t const vol = std::abs(cell.volume());
    const correlation::math::Vector3<real_t> &v_a = lattice[0];
    const correlation::math::Vector3<real_t> &v_b = lattice[1];
    const correlation::math::Vector3<real_t> &v_c = lattice[2];

    const correlation::math::Vector3<real_t> cross_bc = correlation::math::cross(v_b, v_c);
    const correlation::math::Vector3<real_t> cross_ca = correlation::math::cross(v_c, v_a);
    const correlation::math::Vector3<real_t> cross_ab = correlation::math::cross(v_a, v_b);

    real_t const norm_bc = correlation::math::norm(cross_bc);
    real_t const norm_ca = correlation::math::norm(cross_ca);
    real_t const norm_ab = correlation::math::norm(cross_ab);
    constexpr auto K_EPS = static_cast<real_t>(1e-12);
    if (vol <= K_EPS || norm_bc <= K_EPS || norm_ca <= K_EPS || norm_ab <= K_EPS) {
      return;
    }

    real_t const h_x = vol / norm_bc;
    real_t const h_y = vol / norm_ca;
    real_t const h_z = vol / norm_ab;

    grid.K_x = std::max(1, static_cast<int>(std::floor(h_x / cutoff)));
    grid.K_y = std::max(1, static_cast<int>(std::floor(h_y / cutoff)));
    grid.K_z = std::max(1, static_cast<int>(std::floor(h_z / cutoff)));

    grid.max_dx = static_cast<int>(std::ceil(cutoff / (h_x / static_cast<real_t>(grid.K_x))));
    grid.max_dy = static_cast<int>(std::ceil(cutoff / (h_y / static_cast<real_t>(grid.K_y))));
    grid.max_dz = static_cast<int>(std::ceil(cutoff / (h_z / static_cast<real_t>(grid.K_z))));

    const size_t total_bins = static_cast<size_t>(grid.K_x) * static_cast<size_t>(grid.K_y) *
                              static_cast<size_t>(grid.K_z);
    std::vector<size_t> bin_counts(total_bins, 0);

    const auto &atoms = cell.atoms();
    for (size_t i = 0; i < num_atoms; ++i) {
      correlation::math::Vector3<real_t> const frac =
          wrapFractional(inv_lattice * atoms[i].position());
      wrapped_positions[i] = lattice * frac;

      int const b_x =
          std::clamp(static_cast<int>(frac.x() * static_cast<real_t>(grid.K_x)), 0, grid.K_x - 1);
      int const b_y =
          std::clamp(static_cast<int>(frac.y() * static_cast<real_t>(grid.K_y)), 0, grid.K_y - 1);
      int const b_z =
          std::clamp(static_cast<int>(frac.z() * static_cast<real_t>(grid.K_z)), 0, grid.K_z - 1);

      int const bin_idx = b_x * (grid.K_y * grid.K_z) + b_y * grid.K_z + b_z;
      atom_bin[i] = bin_idx;
      bin_counts[bin_idx]++;
    }

    bin_offsets.resize(total_bins + 1, 0);
    for (size_t b_idx = 0; b_idx < total_bins; ++b_idx) {
      bin_offsets[b_idx + 1] = bin_offsets[b_idx] + bin_counts[b_idx];
    }

    bin_indices.resize(num_atoms);
    std::vector<size_t> current_offsets = bin_offsets;
    for (size_t atom_idx = 0; atom_idx < num_atoms; ++atom_idx) {
      int const bin_idx = atom_bin[atom_idx];
      bin_indices[current_offsets[bin_idx]++] = atom_idx;
    }
  }

  void scanBinDistances(const QueryContext &ctx, int bin_idx,
                        const correlation::math::Vector3<real_t> &disp, bool zero_disp,
                        std::vector<real_t> &distances_out) const {
    size_t const start = bin_offsets[bin_idx];
    size_t const end = bin_offsets[bin_idx + 1];

    for (size_t idx = start; idx < end; ++idx) {
      size_t const j_atom = bin_indices[idx];
      if (ctx.atom_idx == j_atom && (zero_disp || ctx.ignore_self_periodic)) {
        continue;
      }

      correlation::math::Vector3<real_t> const wrapped_pos_j = wrapped_positions[j_atom] + disp;
      correlation::math::Vector3<real_t> const r_vec = wrapped_pos_j - ctx.pos_i;
      real_t const d_sq = r_vec.x() * r_vec.x() + r_vec.y() * r_vec.y() + r_vec.z() * r_vec.z();

      if (d_sq <= ctx.cutoff_sq && d_sq > static_cast<real_t>(1e-12)) {
        distances_out.push_back(std::sqrt(d_sq));
      }
    }
  }

  void queryDistances(size_t atom_idx, const correlation::core::Cell &cell, real_t cutoff,
                      std::vector<real_t> &distances_out, bool ignore_self_periodic) const {
    distances_out.clear();
    if (bin_offsets.empty()) {
      return;
    }
    const auto &lattice = cell.latticeVectors();
    QueryContext const ctx = {
        .atom_idx = atom_idx,
        .pos_i = wrapped_positions[atom_idx],
        .cutoff_sq = cutoff * cutoff,
        .ignore_self_periodic = ignore_self_periodic,
    };

    int const center_x = atom_bin[atom_idx] / (grid.K_y * grid.K_z);
    int const center_y = (atom_bin[atom_idx] / grid.K_z) % grid.K_y;
    int const center_z = atom_bin[atom_idx] % grid.K_z;

    for (int dx = -grid.max_dx; dx <= grid.max_dx; ++dx) {
      auto const [wrap_x, shift_x] = computePeriodicShift(center_x + dx, grid.K_x);

      for (int dy = -grid.max_dy; dy <= grid.max_dy; ++dy) {
        auto const [wrap_y, shift_y] = computePeriodicShift(center_y + dy, grid.K_y);

        for (int dz = -grid.max_dz; dz <= grid.max_dz; ++dz) {
          auto const [wrap_z, shift_z] = computePeriodicShift(center_z + dz, grid.K_z);

          int const n_bin = wrap_x * (grid.K_y * grid.K_z) + wrap_y * grid.K_z + wrap_z;
          correlation::math::Vector3<real_t> const disp =
              lattice * correlation::math::Vector3<real_t>(static_cast<real_t>(shift_x),
                                                           static_cast<real_t>(shift_y),
                                                           static_cast<real_t>(shift_z));
          bool const zero_disp = (shift_x == 0 && shift_y == 0 && shift_z == 0);

          scanBinDistances(ctx, n_bin, disp, zero_disp, distances_out);
        }
      }
    }
  }
};

real_t computeSingleAtomEntropy(const std::vector<real_t> &atom_distances,
                                const correlation::core::Cell &cell,
                                const LocalEntropyParams &params,
                                std::vector<real_t> &g_accum) {
  real_t const cutoff = params.cutoff;
  real_t const sigma = params.sigma;

  real_t const vol = std::abs(cell.volume());
  if (vol <= 0.0 || cutoff <= 0.0 || sigma <= 0.0) {
    return 0.0;
  }
  real_t const density = static_cast<real_t>(cell.atomCount()) / vol;

  // Choose grid step <= min(0.02, sigma/5) dividing cutoff evenly so trapezoidal endpoint is exact.
  const real_t target_dr = std::min(static_cast<real_t>(0.02), sigma / static_cast<real_t>(5.0));
  const auto num_steps =
      std::max<size_t>(100U, static_cast<size_t>(std::ceil(cutoff / target_dr)));
  const real_t dr_val = cutoff / static_cast<real_t>(num_steps);

  real_t integral = 0.0;

  // Gaussian prefactor: 1 / sqrt(2 * pi * sigma^2)
  real_t const gaussian_prefactor =
      static_cast<real_t>(1.0) /
      (sigma * std::sqrt(static_cast<real_t>(2.0) * correlation::math::PI));

  // Pre-allocate local g(r) grid and invert loops: each neighbor r_ij only contributes
  // within ±5*sigma (outside which exp(-12.5) < 4e-6 is negligible).
  const real_t inv_two_sigma_sq =
      static_cast<real_t>(1.0) / (static_cast<real_t>(2.0) * sigma * sigma);
  const real_t window_radius = static_cast<real_t>(5.0) * sigma;
  const real_t inv_dr = static_cast<real_t>(1.0) / dr_val;

  g_accum.assign(num_steps + 1, static_cast<real_t>(0.0));
  for (const real_t r_ij : atom_distances) {
    const real_t r_lo = std::max(dr_val, r_ij - window_radius);
    const real_t r_hi = std::min(cutoff, r_ij + window_radius);
    const auto step_lo =
        static_cast<size_t>(std::max<long>(1L, static_cast<long>(std::ceil(r_lo * inv_dr))));
    const auto step_hi = std::min(num_steps, static_cast<size_t>(std::floor(r_hi * inv_dr)));

    for (size_t step = step_lo; step <= step_hi; ++step) {
      const real_t diff = static_cast<real_t>(step) * dr_val - r_ij;
      g_accum[step] += static_cast<real_t>(std::exp(-(diff * diff) * inv_two_sigma_sq));
    }

    // Mirror boundary term at r = 0 only contributes when r_ij < window_radius
    if (r_ij < window_radius) {
      const real_t mirror_hi = std::min(cutoff, window_radius - r_ij);
      const auto mirror_step_hi =
          std::min(num_steps, static_cast<size_t>(std::floor(mirror_hi * inv_dr)));
      for (size_t step = 1; step <= mirror_step_hi; ++step) {
        const real_t sum_r = static_cast<real_t>(step) * dr_val + r_ij;
        g_accum[step] += static_cast<real_t>(std::exp(-(sum_r * sum_r) * inv_two_sigma_sq));
      }
    }
  }

  const real_t inv_four_pi_density =
      static_cast<real_t>(1.0) / (static_cast<real_t>(4.0) * correlation::math::PI * density);

  for (size_t step = 1; step <= num_steps; ++step) {
    const real_t r_val = static_cast<real_t>(step) * dr_val;
    if (r_val > cutoff) {
      break;
    }

    const real_t r_sq = r_val * r_val;
    const real_t g_val =
        (r_sq > 0.0) ? (g_accum[step] * gaussian_prefactor * inv_four_pi_density / r_sq) : 0.0F;

    real_t integrand = r_sq;
    if (g_val > static_cast<real_t>(1e-10)) {
      integrand = (g_val * std::log(g_val) - g_val + static_cast<real_t>(1.0)) * r_sq;
    }

    const real_t weight = (step == num_steps) ? (static_cast<real_t>(0.5) * dr_val) : dr_val;
    integral += integrand * weight;
  }

  return static_cast<real_t>(-2.0) * correlation::math::PI * density * integral;
}

struct BinningConfig {
  real_t min_val;
  real_t max_val;
  real_t d_val;
};

void initHistogramMap(std::map<std::string, std::vector<real_t>> &partials,
                      const std::vector<std::string> &element_symbols, size_t bins) {
  for (const auto &sym : element_symbols) {
    partials[sym].assign(bins, 0.0);
  }
  partials["Total"].assign(bins, 0.0);
}

void addValueToHistogram(std::map<std::string, std::vector<real_t>> &partials,
                         const std::string &symbol, real_t val, BinningConfig config) {
  if (val >= config.min_val && val <= config.max_val) {
    auto bin_idx = static_cast<size_t>((val - config.min_val) / config.d_val);
    auto &sym_vec = partials[symbol];
    auto &tot_vec = partials["Total"];
    if (bin_idx == sym_vec.size() && !sym_vec.empty()) {
      bin_idx = sym_vec.size() - 1;
    }
    if (bin_idx < sym_vec.size()) {
      sym_vec[bin_idx] += static_cast<real_t>(1.0);
    }
    if (bin_idx < tot_vec.size()) {
      tot_vec[bin_idx] += static_cast<real_t>(1.0);
    }
  }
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

void normalizeHistogramMap(std::map<std::string, std::vector<real_t>> &partials, real_t factor) {
  if (factor <= 0.0) {
    return;
  }
  for (auto &[key, vec] : partials) {
    for (auto &val : vec) {
      val /= factor;
    }
  }
}

void copyPartialsToHistogram(correlation::analysis::Histogram &hist,
                             const std::map<std::string, std::vector<real_t>> &partials) {
  for (const auto &[key, vec] : partials) {
    hist.partials[key] = vec;
  }
}

} // namespace

void LocalEntropyCalculator::calculateFrame(
    correlation::analysis::DistributionFunctions &dists,
    const correlation::analysis::AnalysisSettings &settings) const {
  auto hist = calculate(dists.cell(), dists.neighbors(),
                        LocalEntropyParams{
                            .cutoff = settings.lef_cutoff,
                            .sigma = settings.lef_sigma,
                        });
  dists.addHistogram("LEF", std::move(hist));
}

std::vector<real_t>
LocalEntropyCalculator::calculatePerAtom(const correlation::core::Cell &cell,
                                         const correlation::analysis::StructureAnalyzer *neighbors,
                                         LocalEntropyParams params) {
  const auto &atoms = cell.atoms();
  size_t const num_atoms = atoms.size();
  if (num_atoms == 0 || params.cutoff <= 0.0 || params.sigma <= 0.0) {
    return {};
  }

  bool const ignore_self_periodic =
      (neighbors != nullptr) ? neighbors->getIgnorePeriodicSelfInteractions() : false;

  // Query neighbors out to R_c + 5*sigma so Gaussian tails near r = R_c are not truncated.
  const real_t query_cutoff = params.cutoff + static_cast<real_t>(5.0) * params.sigma;
  MetricNeighborGrid grid;
  grid.build(cell, query_cutoff);

  struct ThreadLocalScratch {
    std::vector<real_t> distances;
    std::vector<real_t> g_accum;
  };

  tbb::enumerable_thread_specific<ThreadLocalScratch> thread_scratch;

  std::vector<real_t> entropies(num_atoms, 0.0);
  tbb::parallel_for(
      tbb::blocked_range<size_t>(0, num_atoms), [&](const tbb::blocked_range<size_t> &range) {
        auto &scratch = thread_scratch.local();
        for (size_t i = range.begin(); i != range.end(); ++i) {
          grid.queryDistances(i, cell, query_cutoff, scratch.distances, ignore_self_periodic);
          entropies[i] = computeSingleAtomEntropy(scratch.distances, cell, params, scratch.g_accum);
        }
      });

  return entropies;
}

correlation::analysis::Histogram
LocalEntropyCalculator::calculate(const correlation::core::Cell &cell,
                                  const correlation::analysis::StructureAnalyzer *neighbors,
                                  LocalEntropyParams params) {
  const auto &atoms = cell.atoms();
  size_t const num_atoms = atoms.size();
  if (num_atoms == 0 || params.cutoff <= 0.0 || params.sigma <= 0.0) {
    return {};
  }

  const std::vector<real_t> entropies = calculatePerAtom(cell, neighbors, params);
  if (entropies.empty()) {
    return {};
  }

  // Setup histogram configuration (expand lower bound for highly ordered crystals with s_i < -15)
  size_t const bins = 150;
  const real_t min_entropy = *std::ranges::min_element(entropies);
  real_t const min_val =
      std::min(static_cast<real_t>(-15.0), std::floor(min_entropy) - static_cast<real_t>(1.0));
  real_t const max_val = 0.0;
  real_t const d_val = (max_val - min_val) / static_cast<real_t>(bins);

  correlation::analysis::Histogram hist;
  hist.title = "Local Entropic Fingerprint";
  hist.x_label = "Local Entropy (s_i / k_B)";
  hist.y_label = "Probability";
  hist.x_unit = "k_B";
  hist.y_unit = "probability";
  hist.description = "Local Entropic Fingerprint order parameter distribution";
  hist.file_suffix = "_lef";
  hist.bins.resize(bins);
  for (size_t i = 0; i < bins; ++i) {
    hist.bins[i] = min_val + (static_cast<real_t>(i) + static_cast<real_t>(0.5)) * d_val;
  }

  // Pre-size thread-local maps for element symbols
  std::vector<std::string> element_symbols;
  for (const auto &elem : cell.elements()) {
    element_symbols.push_back(elem.symbol);
  }

  struct ThreadLocalHist {
    std::map<std::string, std::vector<real_t>> partials;
    real_t num_atoms_f = 0.0;
  };

  tbb::enumerable_thread_specific<ThreadLocalHist> ets([&] {
    ThreadLocalHist local;
    initHistogramMap(local.partials, element_symbols, bins);
    return local;
  });

  tbb::parallel_for(tbb::blocked_range<size_t>(0, num_atoms),
                    [&](const tbb::blocked_range<size_t> &range) {
                      auto &local = ets.local();
                      for (size_t i = range.begin(); i != range.end(); ++i) {
                        local.num_atoms_f += static_cast<real_t>(1.0);
                        const std::string &symbol = atoms[i].element().symbol;
                        addValueToHistogram(local.partials, symbol, entropies[i],
                                            {
                                                .min_val = min_val,
                                                .max_val = max_val,
                                                .d_val = d_val,
                                            });
                      }
                    });

  // Reduce thread-local histograms
  std::map<std::string, std::vector<real_t>> partials;
  initHistogramMap(partials, element_symbols, bins);
  real_t total_atoms_f = 0.0;

  for (const auto &local_hist : ets) {
    accumulateHistogramMap(partials, local_hist.partials);
    total_atoms_f += local_hist.num_atoms_f;
  }

  // Normalize histograms to get probability distribution
  normalizeHistogramMap(partials, total_atoms_f);
  copyPartialsToHistogram(hist, partials);

  return hist;
}

} // namespace correlation::calculators
