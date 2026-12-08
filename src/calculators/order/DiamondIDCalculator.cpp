/**
 * @file DiamondIDCalculator.cpp
 * @brief Implementation of the Maras et al. (CPC 2016) Identify Diamond Structure algorithm.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/DiamondIDCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <vector>

namespace correlation::calculators {

namespace {

const bool DIAMOND_REGISTERED =
    CalculatorFactory::registerTypeSafe<DiamondIDCalculator>("DiamondIDCalculator");

struct BondedNeighbor {
  std::size_t atom_idx{0U};
  double dx{0.0};
  double dy{0.0};
  double dz{0.0};
  double dist_sq{0.0};
};

[[nodiscard]] std::array<int, 3> computeDiamondImageRange(const core::Cell &cell) noexcept {
  if (cell.volume() <= static_cast<real_t>(1e-9)) {
    return {0, 0, 0};
  }
  const std::size_t n_atoms = cell.atomCount();
  if (n_atoms >= 64U) {
    return {0, 0, 0};
  }
  const int reps = (n_atoms < 12U) ? 2 : 1;
  return {reps, reps, reps};
}

void appendDiamondImages(std::size_t idx_j, const math::Vector3<real_t> &base,
                         const math::Matrix3<real_t> &lat, const std::array<int, 3> &image_range,
                         bool skip_origin, std::vector<BondedNeighbor> &out) {
  for (int sh_a = -image_range[0]; sh_a <= image_range[0]; ++sh_a) {
    for (int sh_b = -image_range[1]; sh_b <= image_range[1]; ++sh_b) {
      for (int sh_c = -image_range[2]; sh_c <= image_range[2]; ++sh_c) {
        if (skip_origin && sh_a == 0 && sh_b == 0 && sh_c == 0) {
          continue;
        }
        const math::Vector3<real_t> shift = (lat[0] * static_cast<real_t>(sh_a)) +
                                            (lat[1] * static_cast<real_t>(sh_b)) +
                                            (lat[2] * static_cast<real_t>(sh_c));
        const math::Vector3<real_t> diff = base + shift;
        const auto diff_x = static_cast<double>(diff.x());
        const auto diff_y = static_cast<double>(diff.y());
        const auto diff_z = static_cast<double>(diff.z());
        out.push_back(BondedNeighbor{.atom_idx = idx_j,
                                     .dx = diff_x,
                                     .dy = diff_y,
                                     .dz = diff_z,
                                     .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) +
                                                (diff_z * diff_z)});
      }
    }
  }
}

void findFourNearest(const core::Cell &cell, std::size_t atom_idx,
                     const std::array<int, 3> &image_range, std::vector<BondedNeighbor> &scratch,
                     std::array<BondedNeighbor, 4> &out_four, std::size_t &out_count) {
  scratch.clear();
  const auto &atoms = cell.atoms();
  const auto &pos_i = atoms[atom_idx].position();
  const auto &lat = cell.latticeVectors();
  const bool has_pbc = cell.volume() > static_cast<real_t>(1e-9);
  const bool use_images = has_pbc && (image_range[0] > 0 || image_range[1] > 0 || image_range[2] > 0);

  for (std::size_t idx_j = 0U; idx_j < atoms.size(); ++idx_j) {
    const math::Vector3<real_t> raw = atoms[idx_j].position() - pos_i;
    if (use_images) {
      appendDiamondImages(idx_j, cell.minimumImage(raw), lat, image_range, idx_j == atom_idx,
                          scratch);
      continue;
    }
    if (idx_j == atom_idx) {
      continue;
    }
    const math::Vector3<real_t> diff = has_pbc ? cell.minimumImage(raw) : raw;
    const auto diff_x = static_cast<double>(diff.x());
    const auto diff_y = static_cast<double>(diff.y());
    const auto diff_z = static_cast<double>(diff.z());
    scratch.push_back(BondedNeighbor{.atom_idx = idx_j,
                                     .dx = diff_x,
                                     .dy = diff_y,
                                     .dz = diff_z,
                                     .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) +
                                                (diff_z * diff_z)});
  }

  out_count = std::min<std::size_t>(scratch.size(), 4U);
  if (scratch.size() > 4U) {
    std::nth_element(scratch.begin(), scratch.begin() + 4, scratch.end(),
                     [](const BondedNeighbor &lhs, const BondedNeighbor &rhs) noexcept {
                       return lhs.dist_sq < rhs.dist_sq;
                     });
  }
  for (std::size_t idx = 0U; idx < out_count; ++idx) {
    out_four.at(idx) = scratch[idx];
  }
}

[[nodiscard]] bool gatherSecondShell(std::size_t atom_idx,
                                     const std::vector<std::array<BondedNeighbor, 4>> &first_shells,
                                     const std::vector<std::size_t> &first_counts,
                                     std::array<std::array<double, 3>, 12> &out_vecs) noexcept {
  if (first_counts[atom_idx] < 4U) {
    return false;
  }
  std::size_t out_idx = 0U;
  for (std::size_t idx1 = 0U; idx1 < 4U; ++idx1) {
    const auto &nb1 = first_shells[atom_idx].at(idx1);
    if (first_counts[nb1.atom_idx] < 4U) {
      return false;
    }
    for (std::size_t idx2 = 0U; idx2 < 4U; ++idx2) {
      const auto &nb2 = first_shells[nb1.atom_idx].at(idx2);
      const double sum_x = nb1.dx + nb2.dx;
      const double sum_y = nb1.dy + nb2.dy;
      const double sum_z = nb1.dz + nb2.dz;
      // Skip the return vector back to atom_idx
      if ((sum_x * sum_x) + (sum_y * sum_y) + (sum_z * sum_z) < 1e-6) {
        continue;
      }
      if (out_idx >= 12U) {
        return false;
      }
      out_vecs.at(out_idx++) = {sum_x, sum_y, sum_z};
    }
  }
  return out_idx == 12U;
}

[[nodiscard]] int longestChainLength(std::uint16_t common_mask,
                                     const std::array<std::uint16_t, 12> &adj) noexcept {
  int max_chain = 0;
  for (unsigned start = 0U; start < 12U; ++start) {
    const auto start_bit = static_cast<std::uint16_t>(1U << start);
    if ((common_mask & start_bit) == 0U) {
      continue;
    }
    std::uint16_t visited = start_bit;
    std::uint16_t frontier = start_bit;
    int edge_twice = 0;
    while (frontier != 0U) {
      const auto cur = static_cast<std::size_t>(std::countr_zero(frontier));
      frontier = static_cast<std::uint16_t>(frontier & (frontier - 1U));
      const auto nb_in_common = static_cast<std::uint16_t>(adj.at(cur) & common_mask);
      edge_twice += std::popcount(nb_in_common);
      const auto unvisited =
          static_cast<std::uint16_t>(nb_in_common & (~static_cast<unsigned>(visited)));
      visited = static_cast<std::uint16_t>(visited | unvisited);
      frontier = static_cast<std::uint16_t>(frontier | unvisited);
    }
    max_chain = std::max(max_chain, edge_twice / 2);
  }
  return max_chain;
}

[[nodiscard]] DiamondStructureType
classifySecondShellCna(const std::array<std::array<double, 3>, 12> &vecs) noexcept {
  double sum_dist = 0.0;
  for (const auto &vec : vecs) {
    sum_dist += std::sqrt((vec[0] * vec[0]) + (vec[1] * vec[1]) + (vec[2] * vec[2]));
  }
  const double mean_r = sum_dist / 12.0;
  if (mean_r <= 1e-8) {
    return DiamondStructureType::Other;
  }
  // Adaptive CNA FCC/HCP cutoff: ((1 + sqrt(2)) / 2) * mean_r ≈ 1.20710678 * mean_r
  const double cutoff_sq = (1.2071067811865475 * mean_r) * (1.2071067811865475 * mean_r);

  std::array<std::uint16_t, 12> adj{};
  for (std::size_t idx_a = 0U; idx_a < 12U; ++idx_a) {
    for (std::size_t idx_b = idx_a + 1U; idx_b < 12U; ++idx_b) {
      const double diff_x = vecs.at(idx_a)[0] - vecs.at(idx_b)[0];
      const double diff_y = vecs.at(idx_a)[1] - vecs.at(idx_b)[1];
      const double diff_z = vecs.at(idx_a)[2] - vecs.at(idx_b)[2];
      if ((diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z) < cutoff_sq) {
        adj.at(idx_a) = static_cast<std::uint16_t>(adj.at(idx_a) | (1U << idx_b));
        adj.at(idx_b) = static_cast<std::uint16_t>(adj.at(idx_b) | (1U << idx_a));
      }
    }
  }

  int count_421 = 0;
  int count_422 = 0;
  for (std::size_t idx_a = 0U; idx_a < 12U; ++idx_a) {
    const std::uint16_t common = adj.at(idx_a);
    if (std::popcount(common) != 4) {
      return DiamondStructureType::Other;
    }
    int bond_count_twice = 0;
    for (std::size_t bit = 0U; bit < 12U; ++bit) {
      if ((common & (1U << bit)) != 0U) {
        bond_count_twice += std::popcount(static_cast<std::uint16_t>(adj.at(bit) & common));
      }
    }
    if (bond_count_twice != 4) {
      return DiamondStructureType::Other;
    }
    const int chain = longestChainLength(common, adj);
    if (chain == 1) {
      ++count_421;
    } else if (chain == 2) {
      ++count_422;
    } else {
      return DiamondStructureType::Other;
    }
  }

  if (count_421 == 12) {
    return DiamondStructureType::CubicDiamond;
  }
  if (count_421 == 6 && count_422 == 6) {
    return DiamondStructureType::HexDiamond;
  }
  return DiamondStructureType::Other;
}

struct ShellLabelRule {
  DiamondStructureType src_cubic{DiamondStructureType::CubicDiamond};
  DiamondStructureType dst_cubic{DiamondStructureType::CubicDiamondFirstNeighbor};
  DiamondStructureType src_hex{DiamondStructureType::HexDiamond};
  DiamondStructureType dst_hex{DiamondStructureType::HexDiamondFirstNeighbor};
};

void propagateShellLabels(const std::vector<std::array<BondedNeighbor, 4>> &first_shells,
                          const std::vector<std::size_t> &first_counts, const ShellLabelRule &rule,
                          std::vector<DiamondStructureType> &labels) {
  std::vector<DiamondStructureType> next = labels;
  for (std::size_t idx = 0U; idx < labels.size(); ++idx) {
    if (labels[idx] != DiamondStructureType::Other) {
      continue;
    }
    for (std::size_t nb = 0U; nb < first_counts[idx]; ++nb) {
      const auto nb_label = labels[first_shells[idx].at(nb).atom_idx];
      if (nb_label == rule.src_cubic) {
        next[idx] = rule.dst_cubic;
        break;
      }
      if (nb_label == rule.src_hex) {
        next[idx] = rule.dst_hex;
      }
    }
  }
  labels = std::move(next);
}

} // namespace

void DiamondIDCalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                         const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("DiamondID", calculate(dists.cell()));
}

std::vector<DiamondStructureType> DiamondIDCalculator::calculatePerAtom(const core::Cell &cell) {
  const std::size_t n_atoms = cell.atomCount();
  std::vector<DiamondStructureType> labels(n_atoms, DiamondStructureType::Other);
  if (n_atoms < 2U) {
    return labels;
  }

  const std::array<int, 3> image_range = computeDiamondImageRange(cell);
  std::vector<std::array<BondedNeighbor, 4>> first_shells(n_atoms);
  std::vector<std::size_t> first_counts(n_atoms, 0U);

  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, n_atoms),
                    [&](const tbb::blocked_range<std::size_t> &range) {
                      std::vector<BondedNeighbor> scratch;
                      scratch.reserve(32U);
                      for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                        findFourNearest(cell, idx, image_range, scratch, first_shells[idx],
                                        first_counts[idx]);
                      }
                    });

  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, n_atoms),
                    [&](const tbb::blocked_range<std::size_t> &range) {
                      std::array<std::array<double, 3>, 12> second_vecs{};
                      for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                        if (gatherSecondShell(idx, first_shells, first_counts, second_vecs)) {
                          labels[idx] = classifySecondShellCna(second_vecs);
                        }
                      }
                    });

  propagateShellLabels(
      first_shells, first_counts,
      ShellLabelRule{.src_cubic = DiamondStructureType::CubicDiamond,
                     .dst_cubic = DiamondStructureType::CubicDiamondFirstNeighbor,
                     .src_hex = DiamondStructureType::HexDiamond,
                     .dst_hex = DiamondStructureType::HexDiamondFirstNeighbor},
      labels);
  propagateShellLabels(
      first_shells, first_counts,
      ShellLabelRule{.src_cubic = DiamondStructureType::CubicDiamondFirstNeighbor,
                     .dst_cubic = DiamondStructureType::CubicDiamondSecondNeighbor,
                     .src_hex = DiamondStructureType::HexDiamondFirstNeighbor,
                     .dst_hex = DiamondStructureType::HexDiamondSecondNeighbor},
      labels);

  return labels;
}

void DiamondIDCalculator::writeToPropertyTable(core::Cell &cell) {
  const auto labels = calculatePerAtom(cell);
  auto &col = cell.properties().addColumn("diamond.structure_type", core::PropertyType::UInt8,
                                          labels.size());
  const auto dst = col.asUInt8();
  for (std::size_t idx = 0U; idx < labels.size(); ++idx) {
    dst[idx] = static_cast<std::uint8_t>(labels[idx]);
  }
}

analysis::Histogram DiamondIDCalculator::calculate(const core::Cell &cell) {
  const auto labels = calculatePerAtom(cell);
  analysis::Histogram hist;
  hist.title = "Diamond Structure Identification";
  hist.x_label = "DiamondType (0=Other,1-3=Cubic,4-6=Hex)";
  hist.x_unit = "id";
  hist.y_label = "Count";
  hist.y_unit = "atoms";
  hist.bins.resize(7U);
  std::vector<real_t> counts(7U, static_cast<real_t>(0.0));
  for (std::size_t bin = 0U; bin < 7U; ++bin) {
    hist.bins[bin] = static_cast<real_t>(bin);
  }
  for (const auto label : labels) {
    const auto idx = static_cast<std::size_t>(label);
    if (idx < counts.size()) {
      counts[idx] += static_cast<real_t>(1.0);
    }
  }
  hist.partials["Total"] = std::move(counts);
  return hist;
}

} // namespace correlation::calculators
