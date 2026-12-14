/**
 * @file WignerSeitzCalculator.cpp
 * @brief Implementation of Wigner-Seitz reference-frame point-defect analysis.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "calculators/order/WignerSeitzCalculator.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "core/PropertyTable.hpp"

#include <tbb/blocked_range.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <vector>

namespace correlation::calculators {

namespace {

const bool WS_REGISTERED =
    CalculatorFactory::registerTypeSafe<WignerSeitzCalculator>("WignerSeitzCalculator");

struct ReferenceSpatialGrid {
  std::array<int, 3> dims{1, 1, 1};
  std::vector<std::size_t> head;
  std::vector<std::size_t> next;
  static constexpr std::size_t K_INVALID = std::numeric_limits<std::size_t>::max();

  [[nodiscard]] std::size_t binIndex(int bin_x, int bin_y, int bin_z) const noexcept {
    const int wrap_x = ((bin_x % dims[0]) + dims[0]) % dims[0];
    const int wrap_y = ((bin_y % dims[1]) + dims[1]) % dims[1];
    const int wrap_z = ((bin_z % dims[2]) + dims[2]) % dims[2];
    return (((static_cast<std::size_t>(wrap_z) * static_cast<std::size_t>(dims[1])) +
             static_cast<std::size_t>(wrap_y)) *
            static_cast<std::size_t>(dims[0])) +
           static_cast<std::size_t>(wrap_x);
  }
};

[[nodiscard]] std::array<int, 3> fracToBin(const math::Vector3<real_t> &frac,
                                           const std::array<int, 3> &dims) noexcept {
  const auto wrap_bin = [](double f_val, int dim) noexcept -> int {
    const double wrapped = f_val - std::floor(f_val);
    return std::clamp(static_cast<int>(std::floor(wrapped * static_cast<double>(dim))), 0, dim - 1);
  };
  return {wrap_bin(static_cast<double>(frac.x()), dims[0]),
          wrap_bin(static_cast<double>(frac.y()), dims[1]),
          wrap_bin(static_cast<double>(frac.z()), dims[2])};
}

[[nodiscard]] ReferenceSpatialGrid buildReferenceGrid(const core::Cell &ref_cell) {
  ReferenceSpatialGrid grid;
  const std::size_t n_sites = ref_cell.atomCount();
  const auto target_side =
      std::clamp(static_cast<int>(std::cbrt(static_cast<double>(n_sites) / 4.0)), 2, 32);
  grid.dims = {target_side, target_side, target_side};
  const std::size_t total_bins = static_cast<std::size_t>(target_side) *
                                 static_cast<std::size_t>(target_side) *
                                 static_cast<std::size_t>(target_side);
  grid.head.assign(total_bins, ReferenceSpatialGrid::K_INVALID);
  grid.next.assign(n_sites, ReferenceSpatialGrid::K_INVALID);

  const auto &inv_lat = ref_cell.inverseLatticeVectors();
  const auto &atoms = ref_cell.atoms();
  for (std::size_t idx = 0U; idx < n_sites; ++idx) {
    const auto bin = fracToBin(inv_lat * atoms[idx].position(), grid.dims);
    const std::size_t flat = grid.binIndex(bin[0], bin[1], bin[2]);
    grid.next[idx] = grid.head[flat];
    grid.head[flat] = idx;
  }
  return grid;
}

[[nodiscard]] math::Vector3<real_t> mapToReferenceFrame(const math::Vector3<real_t> &cur_pos,
                                                        const core::Cell &ref_cell,
                                                        const core::Cell &cur_cell,
                                                        bool use_affine) noexcept {
  if (!use_affine || ref_cell.volume() <= static_cast<real_t>(1e-9) ||
      cur_cell.volume() <= static_cast<real_t>(1e-9)) {
    return cur_pos;
  }
  const math::Vector3<real_t> frac = cur_cell.inverseLatticeVectors() * cur_pos;
  return ref_cell.latticeVectors() * frac;
}

[[nodiscard]] std::size_t findNearestDirect(const math::Vector3<real_t> &pos,
                                            const core::Cell &ref_cell, bool has_pbc) noexcept {
  const auto &ref_atoms = ref_cell.atoms();
  std::size_t best_site = 0U;
  double best_dist_sq = std::numeric_limits<double>::max();
  for (std::size_t site = 0U; site < ref_atoms.size(); ++site) {
    const math::Vector3<real_t> raw = pos - ref_atoms[site].position();
    const math::Vector3<real_t> diff = has_pbc ? ref_cell.minimumImage(raw) : raw;
    const auto diff_x = static_cast<double>(diff.x());
    const auto diff_y = static_cast<double>(diff.y());
    const auto diff_z = static_cast<double>(diff.z());
    const double d_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z);
    if (d_sq < best_dist_sq) {
      best_dist_sq = d_sq;
      best_site = site;
    }
  }
  return best_site;
}

[[nodiscard]] std::size_t findNearestGrid(const math::Vector3<real_t> &pos,
                                          const core::Cell &ref_cell,
                                          const ReferenceSpatialGrid &grid) noexcept {
  const auto &ref_atoms = ref_cell.atoms();
  const auto center_bin = fracToBin(ref_cell.inverseLatticeVectors() * pos, grid.dims);
  std::size_t best_site = ReferenceSpatialGrid::K_INVALID;
  double best_dist_sq = std::numeric_limits<double>::max();

  for (int dz_bin = -1; dz_bin <= 1; ++dz_bin) {
    for (int dy_bin = -1; dy_bin <= 1; ++dy_bin) {
      for (int dx_bin = -1; dx_bin <= 1; ++dx_bin) {
        const std::size_t flat =
            grid.binIndex(center_bin[0] + dx_bin, center_bin[1] + dy_bin, center_bin[2] + dz_bin);
        for (std::size_t site = grid.head[flat]; site != ReferenceSpatialGrid::K_INVALID;
             site = grid.next[site]) {
          const math::Vector3<real_t> diff =
              ref_cell.minimumImage(pos - ref_atoms[site].position());
          const auto diff_x = static_cast<double>(diff.x());
          const auto diff_y = static_cast<double>(diff.y());
          const auto diff_z = static_cast<double>(diff.z());
          const double d_sq = (diff_x * diff_x) + (diff_y * diff_y) + (diff_z * diff_z);
          if (d_sq < best_dist_sq) {
            best_dist_sq = d_sq;
            best_site = site;
          }
        }
      }
    }
  }

  if (best_site == ReferenceSpatialGrid::K_INVALID) {
    return findNearestDirect(pos, ref_cell, true);
  }
  return best_site;
}

void tallyDefectSummary(const core::Cell &reference_cell, const core::Cell &current_cell,
                        WignerSeitzResult &result) noexcept {
  const std::size_t n_sites = reference_cell.atomCount();
  std::vector<std::size_t> single_occupant(n_sites, 0U);

  for (std::size_t atom_idx = 0U; atom_idx < result.atom_assigned_site.size(); ++atom_idx) {
    const auto site = static_cast<std::size_t>(result.atom_assigned_site[atom_idx]);
    ++result.site_occupancy[site];
    single_occupant[site] = atom_idx;
  }

  for (std::size_t site = 0U; site < n_sites; ++site) {
    const std::int32_t occ = result.site_occupancy[site];
    if (occ == 0) {
      ++result.vacancy_count;
    } else if (occ > 1) {
      result.interstitial_count += static_cast<std::size_t>(occ - 1);
    } else {
      const auto &ref_sym = reference_cell.atoms()[site].element().symbol;
      const auto &cur_sym = current_cell.atoms()[single_occupant[site]].element().symbol;
      if (ref_sym != cur_sym) {
        result.site_antisite[site] = 1U;
        ++result.antisite_count;
      }
    }
  }
}

} // namespace

void WignerSeitzCalculator::calculateTrajectory(
    analysis::DistributionFunctions &dists, const core::Trajectory &traj,
    const analysis::AnalysisSettings & /*settings*/) const {
  if (traj.getFrameCount() < 2U) {
    return;
  }
  dists.addHistogram("WignerSeitz",
                     calculate(traj.getFrame(0U), traj.getFrame(traj.getFrameCount() - 1U)));
}

WignerSeitzResult WignerSeitzCalculator::calculatePerSite(const core::Cell &reference_cell,
                                                          const core::Cell &current_cell,
                                                          WignerSeitzParams params) {
  const std::size_t n_sites = reference_cell.atomCount();
  const std::size_t n_atoms = current_cell.atomCount();
  WignerSeitzResult result;
  result.site_occupancy.assign(n_sites, 0);
  result.site_antisite.assign(n_sites, 0U);
  result.atom_assigned_site.assign(n_atoms, -1);

  if (n_sites == 0U || n_atoms == 0U) {
    result.vacancy_count = n_sites;
    return result;
  }

  const bool ref_pbc = reference_cell.volume() > static_cast<real_t>(1e-9);
  const bool use_grid = ref_pbc && (n_sites > 512U);
  const ReferenceSpatialGrid grid =
      use_grid ? buildReferenceGrid(reference_cell) : ReferenceSpatialGrid{};

  tbb::parallel_for(
      tbb::blocked_range<std::size_t>(0U, n_atoms),
      [&](const tbb::blocked_range<std::size_t> &range) {
        for (std::size_t atom_idx = range.begin(); atom_idx < range.end(); ++atom_idx) {
          const math::Vector3<real_t> mapped =
              mapToReferenceFrame(current_cell.atoms()[atom_idx].position(), reference_cell,
                                  current_cell, params.use_affine_mapping);
          const std::size_t best = use_grid ? findNearestGrid(mapped, reference_cell, grid)
                                            : findNearestDirect(mapped, reference_cell, ref_pbc);
          result.atom_assigned_site[atom_idx] = static_cast<std::int32_t>(best);
        }
      });

  tallyDefectSummary(reference_cell, current_cell, result);
  return result;
}

WignerSeitzResult WignerSeitzCalculator::writeToPropertyTable(const core::Cell &reference_cell,
                                                              core::Cell &current_cell,
                                                              WignerSeitzParams params) {
  auto result = calculatePerSite(reference_cell, current_cell, params);
  const std::size_t n_atoms = current_cell.atomCount();
  auto &props = current_cell.properties();
  auto &site_col = props.addColumn("ws.site_index", core::PropertyType::Int32, n_atoms);
  auto &occ_col = props.addColumn("ws.site_occupancy", core::PropertyType::Int32, n_atoms);

  const auto site_dst = site_col.asInt32();
  const auto occ_dst = occ_col.asInt32();
  for (std::size_t idx = 0U; idx < n_atoms; ++idx) {
    const std::int32_t site = result.atom_assigned_site[idx];
    site_dst[idx] = site;
    occ_dst[idx] = (site >= 0 && static_cast<std::size_t>(site) < result.site_occupancy.size())
                       ? result.site_occupancy[static_cast<std::size_t>(site)]
                       : 0;
  }
  return result;
}

core::Cell WignerSeitzCalculator::buildDefectCell(const core::Cell &reference_cell,
                                                  const WignerSeitzResult &result) {
  core::Cell defects(reference_cell.latticeVectors()[0], reference_cell.latticeVectors()[1],
                     reference_cell.latticeVectors()[2]);
  std::vector<std::int32_t> defect_occs;
  for (std::size_t site = 0U;
       site < reference_cell.atomCount() && site < result.site_occupancy.size(); ++site) {
    const std::int32_t occ = result.site_occupancy[site];
    if (occ == 1) {
      continue;
    }
    const auto &atom = reference_cell.atoms()[site];
    defects.addAtom(atom.element().symbol, atom.position());
    defect_occs.push_back(occ);
  }
  if (!defect_occs.empty()) {
    auto &occ_col = defects.properties().addColumn("ws.occupancy", core::PropertyType::Int32,
                                                   defect_occs.size());
    std::ranges::copy(defect_occs, occ_col.asInt32().begin());
  }
  return defects;
}

analysis::Histogram WignerSeitzCalculator::calculate(const core::Cell &reference_cell,
                                                     const core::Cell &current_cell,
                                                     WignerSeitzParams params) {
  const auto result = calculatePerSite(reference_cell, current_cell, params);
  analysis::Histogram hist;
  hist.title = "Wigner-Seitz Site Occupancy";
  hist.x_label = "Occupancy (0=Vacancy,1=Normal,2=Interstitial,3+=Multi)";
  hist.x_unit = "atoms/site";
  hist.y_label = "Count";
  hist.y_unit = "sites";
  hist.bins = {static_cast<real_t>(0), static_cast<real_t>(1), static_cast<real_t>(2),
               static_cast<real_t>(3)};
  std::vector<real_t> counts(4U, static_cast<real_t>(0.0));
  for (const std::int32_t occ : result.site_occupancy) {
    const auto bin = static_cast<std::size_t>(std::clamp(occ, 0, 3));
    counts[bin] += static_cast<real_t>(1.0);
  }
  hist.partials["Total"] = std::move(counts);
  return hist;
}

} // namespace correlation::calculators
