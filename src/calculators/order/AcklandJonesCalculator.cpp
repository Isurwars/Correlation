/**
 * @file AcklandJonesCalculator.cpp
 * @brief Implementation of the Ackland-Jones bond-angle crystal structure classifier (PRB 2006).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/AcklandJonesCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <vector>

namespace correlation::calculators {

namespace {

const bool AJ_REGISTERED =
    CalculatorFactory::registerTypeSafe<AcklandJonesCalculator>("AcklandJonesCalculator");

struct AjNeighbor {
  double dx{0.0};
  double dy{0.0};
  double dz{0.0};
  double dist_sq{0.0};
};

[[nodiscard]] std::array<int, 3> computeAjImageRange(const core::Cell &cell) noexcept {
  if (cell.volume() <= static_cast<real_t>(1e-9)) {
    return {0, 0, 0};
  }
  const std::size_t n_atoms = cell.atomCount();
  if (n_atoms >= 128U) {
    return {0, 0, 0};
  }
  const int reps = (n_atoms < 16U) ? 2 : 1;
  return {reps, reps, reps};
}

void appendAjImages(const math::Vector3<real_t> &base, const math::Matrix3<real_t> &lat,
                    const std::array<int, 3> &image_range, bool skip_origin,
                    std::vector<AjNeighbor> &out) {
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
        out.push_back(AjNeighbor{.dx = diff_x,
                                 .dy = diff_y,
                                 .dz = diff_z,
                                 .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) +
                                            (diff_z * diff_z)});
      }
    }
  }
}

void findNearest14(const core::Cell &cell, std::size_t atom_idx,
                   const std::array<int, 3> &image_range, std::vector<AjNeighbor> &out) {
  out.clear();
  const auto &atoms = cell.atoms();
  const auto &pos_i = atoms[atom_idx].position();
  const auto &lat = cell.latticeVectors();
  const bool has_pbc = cell.volume() > static_cast<real_t>(1e-9);
  const bool use_images = has_pbc && (image_range[0] > 0 || image_range[1] > 0 || image_range[2] > 0);

  for (std::size_t idx_j = 0U; idx_j < atoms.size(); ++idx_j) {
    const math::Vector3<real_t> raw = atoms[idx_j].position() - pos_i;
    if (use_images) {
      appendAjImages(cell.minimumImage(raw), lat, image_range, idx_j == atom_idx, out);
      continue;
    }
    if (idx_j == atom_idx) {
      continue;
    }
    const math::Vector3<real_t> diff = has_pbc ? cell.minimumImage(raw) : raw;
    const auto diff_x = static_cast<double>(diff.x());
    const auto diff_y = static_cast<double>(diff.y());
    const auto diff_z = static_cast<double>(diff.z());
    out.push_back(AjNeighbor{.dx = diff_x,
                             .dy = diff_y,
                             .dz = diff_z,
                             .dist_sq = (diff_x * diff_x) + (diff_y * diff_y) +
                                        (diff_z * diff_z)});
  }

  constexpr std::size_t K_MAX_NEIGH = 14U;
  if (out.size() > K_MAX_NEIGH) {
    const auto mid = out.begin() + static_cast<std::ptrdiff_t>(K_MAX_NEIGH);
    std::nth_element(out.begin(), mid, out.end(),
                     [](const AjNeighbor &lhs, const AjNeighbor &rhs) noexcept {
                       return lhs.dist_sq < rhs.dist_sq;
                     });
    out.resize(K_MAX_NEIGH);
  }
  std::ranges::sort(out, [](const AjNeighbor &lhs, const AjNeighbor &rhs) noexcept {
    return lhs.dist_sq < rhs.dist_sq;
  });
}

void accumulateAngleBins(const std::vector<AjNeighbor> &neighbors, std::size_t n_shell,
                         std::array<int, 8> &chi) noexcept {
  chi.fill(0);
  for (std::size_t idx_a = 0U; idx_a < n_shell; ++idx_a) {
    const double inv_la = 1.0 / std::sqrt(std::max(neighbors[idx_a].dist_sq, 1e-18));
    for (std::size_t idx_b = idx_a + 1U; idx_b < n_shell; ++idx_b) {
      const double inv_lb = 1.0 / std::sqrt(std::max(neighbors[idx_b].dist_sq, 1e-18));
      const double dot = (neighbors[idx_a].dx * neighbors[idx_b].dx) +
                         (neighbors[idx_a].dy * neighbors[idx_b].dy) +
                         (neighbors[idx_a].dz * neighbors[idx_b].dz);
      const double cos_th = std::clamp(dot * inv_la * inv_lb, -1.0, 1.0);
      if (cos_th < -0.945) {
        ++chi[0];
      } else if (cos_th < -0.915) {
        ++chi[1];
      } else if (cos_th < -0.755) {
        ++chi[2];
      } else if (cos_th < -0.195) {
        ++chi[3];
      } else if (cos_th < 0.195) {
        ++chi[4];
      } else if (cos_th < 0.245) {
        ++chi[5];
      } else if (cos_th < 0.795) {
        ++chi[6];
      } else {
        ++chi[7];
      }
    }
  }
}

[[nodiscard]] AcklandJonesType classifyFromChi(const std::array<int, 8> &chi,
                                               std::size_t n_shell, std::size_t n_total,
                                               const std::vector<AjNeighbor> &neighbors,
                                               double r0_sq) noexcept {
  const double delta_bcc = 0.35 * static_cast<double>(chi[4]) /
                           static_cast<double>(std::max(chi[5] + chi[6] - chi[4], 1));
  const double delta_cp = std::abs(1.0 - (static_cast<double>(chi[6]) / 24.0));
  const double delta_fcc = 0.61 * (std::abs(static_cast<double>(chi[0] + chi[1] - 6)) +
                                   static_cast<double>(chi[2])) /
                           6.0;
  const double delta_hcp = (std::abs(static_cast<double>(chi[0]) - 3.0) +
                            std::abs(static_cast<double>(chi[0] + chi[1] + chi[2] + chi[3]) - 9.0)) /
                           12.0;

  if (chi[0] == 7) {
    return AcklandJonesType::BCC;
  }
  if (chi[0] == 6) {
    return AcklandJonesType::FCC;
  }
  if (chi[0] <= 3) {
    return AcklandJonesType::HCP;
  }
  if (chi[7] > 0) {
    return AcklandJonesType::Other;
  }
  if (chi[4] < 3) {
    return (n_shell > 13U || n_total > 13U) ? AcklandJonesType::Other : AcklandJonesType::ICO;
  }
  if (delta_bcc <= delta_cp) {
    if (n_total < 11U) {
      return AcklandJonesType::Other;
    }
    return AcklandJonesType::BCC;
  }
  if (n_shell < 11U || (n_shell > 12U && neighbors[12].dist_sq < 1.55 * r0_sq)) {
    return AcklandJonesType::Other;
  }
  return (delta_fcc < delta_hcp) ? AcklandJonesType::FCC : AcklandJonesType::HCP;
}

[[nodiscard]] AcklandJonesType classifyAtom(const std::vector<AjNeighbor> &neighbors) noexcept {
  if (neighbors.size() < 6U) {
    return AcklandJonesType::Other;
  }
  double r0_sq = 0.0;
  for (std::size_t idx = 0U; idx < 6U; ++idx) {
    r0_sq += neighbors[idx].dist_sq;
  }
  r0_sq /= 6.0;
  if (r0_sq <= 1e-12) {
    return AcklandJonesType::Other;
  }

  const double shell_cut_sq = 1.45 * r0_sq;
  std::size_t n_shell = 0U;
  while (n_shell < neighbors.size() && neighbors[n_shell].dist_sq < shell_cut_sq) {
    ++n_shell;
  }
  if (n_shell < 6U) {
    return AcklandJonesType::Other;
  }

  std::array<int, 8> chi{};
  accumulateAngleBins(neighbors, n_shell, chi);
  return classifyFromChi(chi, n_shell, neighbors.size(), neighbors, r0_sq);
}

} // namespace

void AcklandJonesCalculator::calculateFrame(analysis::DistributionFunctions &dists,
                                            const analysis::AnalysisSettings & /*settings*/) const {
  dists.addHistogram("AcklandJones", calculate(dists.cell()));
}

std::vector<AcklandJonesType> AcklandJonesCalculator::calculatePerAtom(const core::Cell &cell) {
  const std::size_t n_atoms = cell.atomCount();
  std::vector<AcklandJonesType> results(n_atoms, AcklandJonesType::Other);
  if (n_atoms == 0U) {
    return results;
  }

  const std::array<int, 3> image_range = computeAjImageRange(cell);
  tbb::parallel_for(tbb::blocked_range<std::size_t>(0U, n_atoms),
                    [&](const tbb::blocked_range<std::size_t> &range) {
                      std::vector<AjNeighbor> scratch;
                      scratch.reserve(32U);
                      for (std::size_t idx = range.begin(); idx < range.end(); ++idx) {
                        findNearest14(cell, idx, image_range, scratch);
                        results[idx] = classifyAtom(scratch);
                      }
                    });
  return results;
}

void AcklandJonesCalculator::writeToPropertyTable(core::Cell &cell) {
  const auto labels = calculatePerAtom(cell);
  auto &col = cell.properties().addColumn("aj.structure_type", core::PropertyType::UInt8,
                                          labels.size());
  const auto dst = col.asUInt8();
  for (std::size_t idx = 0U; idx < labels.size(); ++idx) {
    dst[idx] = static_cast<std::uint8_t>(labels[idx]);
  }
}

analysis::Histogram AcklandJonesCalculator::calculate(const core::Cell &cell) {
  const auto labels = calculatePerAtom(cell);
  analysis::Histogram hist;
  hist.title = "Ackland-Jones Structure Types";
  hist.x_label = "StructureType (0=Other,1=FCC,2=HCP,3=BCC,4=ICO)";
  hist.x_unit = "id";
  hist.y_label = "Count";
  hist.y_unit = "atoms";
  hist.bins = {static_cast<real_t>(0), static_cast<real_t>(1), static_cast<real_t>(2),
               static_cast<real_t>(3), static_cast<real_t>(4)};
  std::vector<real_t> counts(5U, static_cast<real_t>(0.0));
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
