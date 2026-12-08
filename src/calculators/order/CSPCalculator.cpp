/**
 * @file CSPCalculator.cpp
 * @brief Implementation of the Kelchner-Plimpton-Hamilton Centrosymmetry Parameter (CSP).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/CSPCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace correlation::calculators {

namespace {

const bool CSP_REGISTERED = CalculatorFactory::registerTypeSafe<CSPCalculator>("CSPCalculator");

struct NeighborVec {
  double dx{0.0};
  double dy{0.0};
  double dz{0.0};
  double dist_sq{0.0};
};

[[nodiscard]] std::array<int, 3> computeImageShellRange(const core::Cell &cell,
                                                        std::size_t target_neighbors) noexcept {
  if (cell.volume() <= static_cast<real_t>(1e-9)) {
    return {0, 0, 0};
  }
  const std::size_t n_atoms = cell.atomCount();
  if (n_atoms >= target_neighbors * 8U) {
    return {0, 0, 0};
  }
  const int reps = (n_atoms < target_neighbors + 1U) ? 2 : 1;
  return {reps, reps, reps};
}

void appendImageVectors(const math::Vector3<real_t> &base_diff, const math::Matrix3<real_t> &lat,
                        const std::array<int, 3> &image_range, bool skip_origin,
                        std::vector<NeighborVec> &out) {
  for (int sh_a = -image_range[0]; sh_a <= image_range[0]; ++sh_a) {
    for (int sh_b = -image_range[1]; sh_b <= image_range[1]; ++sh_b) {
      for (int sh_c = -image_range[2]; sh_c <= image_range[2]; ++sh_c) {
        if (skip_origin && sh_a == 0 && sh_b == 0 && sh_c == 0) {
          continue;
        }
        const math::Vector3<real_t> shift = (lat[0] * static_cast<real_t>(sh_a)) +
                                            (lat[1] * static_cast<real_t>(sh_b)) +
                                            (lat[2] * static_cast<real_t>(sh_c));
        const math::Vector3<real_t> diff = base_diff + shift;
        const auto diff_x = static_cast<double>(diff.x());
        const auto diff_y = static_cast<double>(diff.y());
        const auto diff_z = static_cast<double>(diff.z());
        out.push_back(
            NeighborVec{.dx = diff_x,
                        .dy = diff_y,
                        .dz = diff_z,
                        .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z)});
      }
    }
  }
}

void findKNearestPeriodic(const core::Cell &cell, std::size_t atom_idx, std::size_t k_neighbors,
                          const std::array<int, 3> &image_range,
                          std::vector<NeighborVec> &out_neighbors) {
  out_neighbors.clear();
  const auto &atoms = cell.atoms();
  const auto &pos_i = atoms[atom_idx].position();
  const auto &lat = cell.latticeVectors();
  const bool has_pbc = cell.volume() > static_cast<real_t>(1e-9);
  const bool use_images =
      has_pbc && (image_range[0] > 0 || image_range[1] > 0 || image_range[2] > 0);

  for (std::size_t idx_j = 0U; idx_j < atoms.size(); ++idx_j) {
    const math::Vector3<real_t> raw_diff = atoms[idx_j].position() - pos_i;
    if (use_images) {
      appendImageVectors(cell.minimumImage(raw_diff), lat, image_range, idx_j == atom_idx,
                         out_neighbors);
      continue;
    }
    if (idx_j == atom_idx) {
      continue;
    }
    const math::Vector3<real_t> diff = has_pbc ? cell.minimumImage(raw_diff) : raw_diff;
    const auto diff_x = static_cast<double>(diff.x());
    const auto diff_y = static_cast<double>(diff.y());
    const auto diff_z = static_cast<double>(diff.z());
    out_neighbors.push_back(
        NeighborVec{.dx = diff_x,
                    .dy = diff_y,
                    .dz = diff_z,
                    .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z)});
  }

  if (out_neighbors.size() > k_neighbors) {
    const auto mid = out_neighbors.begin() + static_cast<std::ptrdiff_t>(k_neighbors);
    std::nth_element(out_neighbors.begin(), mid, out_neighbors.end(),
                     [](const NeighborVec &lhs, const NeighborVec &rhs) noexcept {
                       return lhs.dist_sq < rhs.dist_sq;
                     });
    out_neighbors.resize(k_neighbors);
  }
}

struct PairWeight {
  std::size_t idx_a{0U};
  std::size_t idx_b{0U};
  double weight{0.0};
};

[[nodiscard]] double computeSingleAtomCsp(const std::vector<NeighborVec> &neighbors) {
  const std::size_t count = neighbors.size();
  if (count < 2U || (count % 2U) != 0U) {
    return 0.0;
  }

  std::vector<PairWeight> pairs;
  pairs.reserve((count * (count - 1U)) / 2U);
  for (std::size_t idx_a = 0U; idx_a < count; ++idx_a) {
    for (std::size_t idx_b = idx_a + 1U; idx_b < count; ++idx_b) {
      const double sum_x = neighbors[idx_a].dx + neighbors[idx_b].dx;
      const double sum_y = neighbors[idx_a].dy + neighbors[idx_b].dy;
      const double sum_z = neighbors[idx_a].dz + neighbors[idx_b].dz;
      pairs.push_back(PairWeight{.idx_a = idx_a,
                                 .idx_b = idx_b,
                                 .weight = (sum_x * sum_x) + (sum_y * sum_y) + (sum_z * sum_z)});
    }
  }

  std::ranges::sort(pairs, [](const PairWeight &lhs, const PairWeight &rhs) noexcept {
    return lhs.weight < rhs.weight;
  });

  std::vector<std::uint8_t> used(count, 0U);
  double csp_sum = 0.0;
  std::size_t matched_pairs = 0U;
  const std::size_t target_pairs = count / 2U;

  for (const auto &pair : pairs) {
    if (used[pair.idx_a] != 0U || used[pair.idx_b] != 0U) {
      continue;
    }
    used[pair.idx_a] = 1U;
    used[pair.idx_b] = 1U;
    csp_sum += pair.weight;
    ++matched_pairs;
    if (matched_pairs == target_pairs) {
      break;
    }
  }

  return csp_sum;
}

} // namespace

void CSPCalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                   const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("CSP", calculate(dists.cell()));
}

std::vector<real_t> CSPCalculator::calculatePerAtom(const core::Cell &cell, CSPParams params) {
  if (params.num_neighbors < 2U || (params.num_neighbors % 2U) != 0U) {
    throw std::invalid_argument("CSP num_neighbors must be a positive even integer");
  }

  const std::size_t n_atoms = cell.atomCount();
  std::vector<real_t> results(n_atoms, static_cast<real_t>(0.0));
  if (n_atoms == 0U) {
    return results;
  }

  const std::array<int, 3> image_range = computeImageShellRange(cell, params.num_neighbors);
  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, n_atoms),
                    [&](const tbb::blocked_range<std::size_t> &range) {
                      std::vector<NeighborVec> scratch;
                      scratch.reserve(params.num_neighbors * 2U);
                      for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                        findKNearestPeriodic(cell, idx, params.num_neighbors, image_range, scratch);
                        results[idx] = static_cast<real_t>(computeSingleAtomCsp(scratch));
                      }
                    });
  return results;
}

void CSPCalculator::writeToPropertyTable(core::Cell &cell, CSPParams params) {
  const auto values = calculatePerAtom(cell, params);
  auto &col =
      cell.properties().addColumn("csp", core::PropertyType::Float32, values.size(), {}, "A^2");
  const auto dst = col.asFloat32();
  for (std::size_t idx = 0U; idx < values.size(); ++idx) {
    dst[idx] = static_cast<float>(values[idx]);
  }
}

analysis::Histogram CSPCalculator::calculate(const core::Cell &cell, CSPParams params) {
  const auto values = calculatePerAtom(cell, params);
  const std::size_t num_bins = std::max<std::size_t>(params.num_bins, 1U);
  const double max_dom = std::max(static_cast<double>(params.max_domain), 1e-6);
  const double bin_width = max_dom / static_cast<double>(num_bins);

  analysis::Histogram hist;
  hist.title = "Centrosymmetry Parameter";
  hist.x_label = "CSP";
  hist.x_unit = "A^2";
  hist.y_label = "Count";
  hist.y_unit = "atoms";
  hist.bins.resize(num_bins);
  std::vector<real_t> counts(num_bins, static_cast<real_t>(0.0));

  for (std::size_t bin = 0U; bin < num_bins; ++bin) {
    hist.bins[bin] = static_cast<real_t>((static_cast<double>(bin) + 0.5) * bin_width);
  }
  for (const real_t val : values) {
    const auto bin = static_cast<std::size_t>(std::clamp(
        std::floor(static_cast<double>(val) / bin_width), 0.0, static_cast<double>(num_bins - 1U)));
    counts[bin] += static_cast<real_t>(1.0);
  }
  hist.partials["Total"] = std::move(counts);
  return hist;
}

} // namespace correlation::calculators
