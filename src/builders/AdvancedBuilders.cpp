/**
 * @file AdvancedBuilders.cpp
 * @brief Implementation of InterfaceBuilder, AdsorptionBuilder, DisorderBuilder, and NebPathBuilder.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "builders/AdvancedBuilders.hpp"
#include "builders/StructureBuilders.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <random>
#include <utility>
#include <vector>

namespace correlation::builders {

namespace {

struct LatticeMatch1D {
  int mult_bot{1};
  int mult_top{1};
  double strain{0.0};
};

[[nodiscard]] LatticeMatch1D findBestLatticeMultipliers(double len_bot, double len_top,
                                                        int max_mult) noexcept {
  LatticeMatch1D best{};
  if (!(len_bot > 0.0) || !(len_top > 0.0) || max_mult < 1) {
    return best;
  }
  double best_strain = 1.0e308;
  for (int n_bot = 1; n_bot <= max_mult; ++n_bot) {
    const double base = static_cast<double>(n_bot) * len_bot;
    for (int n_top = 1; n_top <= max_mult; ++n_top) {
      const double strain = std::abs(((static_cast<double>(n_top) * len_top) - base) / base);
      if (strain < best_strain) {
        best_strain = strain;
        best.mult_bot = n_bot;
        best.mult_top = n_top;
        best.strain = strain;
      }
    }
  }
  return best;
}

[[nodiscard]] std::array<double, 3>
interpolateMinimumImageFractional(const std::array<double, 3> &frac_start,
                                  const std::array<double, 3> &frac_end, double tau) noexcept {
  std::array<double, 3> result{};
  for (std::size_t idx = 0U; idx < frac_start.size(); ++idx) {
    const double offset = frac_end.at(idx) - frac_start.at(idx);
    const double delta = offset - std::round(offset);
    const double target = frac_start.at(idx) + (tau * delta);
    result.at(idx) = target - std::floor(target);
  }
  return result;
}

[[nodiscard]] std::vector<std::size_t> selectSubstitutionIndices(std::vector<std::size_t> candidates,
                                                                 std::size_t target_count,
                                                                 std::uint64_t seed) {
  std::mt19937_64 engine{seed};
  std::ranges::shuffle(candidates, engine);
  const std::size_t take_count = std::min(target_count, candidates.size());
  candidates.resize(take_count);
  std::ranges::sort(candidates);
  return candidates;
}

[[nodiscard]] std::pair<double, double> zRange(const core::Cell &cell) {
  double z_min = std::numeric_limits<double>::infinity();
  double z_max = -std::numeric_limits<double>::infinity();
  for (const auto &atom : cell.atomSpan()) {
    const auto z_val = static_cast<double>(atom.position().z());
    z_min = std::min(z_min, z_val);
    z_max = std::max(z_max, z_val);
  }
  return {z_min, z_max};
}

} // namespace

std::expected<InterfaceResult, std::string>
InterfaceBuilder::build(const core::Cell &bottom_slab, const core::Cell &top_slab,
                        const InterfaceSpec &spec) {
  if (bottom_slab.isEmpty() || top_slab.isEmpty()) {
    return std::unexpected("InterfaceBuilder: both slabs must be non-empty.");
  }
  const auto &bot_lp = bottom_slab.latticeParameters();
  const auto &top_lp = top_slab.latticeParameters();
  const auto match_a = findBestLatticeMultipliers(static_cast<double>(bot_lp[0]),
                                                  static_cast<double>(top_lp[0]),
                                                  spec.max_supercell_mult);
  const auto match_b = findBestLatticeMultipliers(static_cast<double>(bot_lp[1]),
                                                  static_cast<double>(top_lp[1]),
                                                  spec.max_supercell_mult);

  const auto bot_super = SupercellBuilder::build(
      bottom_slab, {{{match_a.mult_bot, 0, 0}, {0, match_b.mult_bot, 0}, {0, 0, 1}}});
  const auto top_super = SupercellBuilder::build(
      top_slab, {{{match_a.mult_top, 0, 0}, {0, match_b.mult_top, 0}, {0, 0, 1}}});
  if (!bot_super || !top_super) {
    return std::unexpected("InterfaceBuilder: failed building tiled supercells.");
  }

  const auto [bot_zmin, bot_zmax] = zRange(*bot_super);
  const auto [top_zmin, top_zmax] = zRange(*top_super);
  const double bot_thick = bot_zmax - bot_zmin;
  const double top_thick = top_zmax - top_zmin;
  const double total_c = bot_thick + spec.gap_a + top_thick + spec.vacuum_a;

  const auto &bot_lat = bot_super->latticeVectors();
  const math::Vector3<real_t> vec_a{bot_lat[0][0], bot_lat[0][1], bot_lat[0][2]};
  const math::Vector3<real_t> vec_b{bot_lat[1][0], bot_lat[1][1], bot_lat[1][2]};
  const math::Vector3<real_t> vec_c{static_cast<real_t>(0.0), static_cast<real_t>(0.0),
                                    static_cast<real_t>(total_c)};
  core::Cell combined(vec_a, vec_b, vec_c);

  for (const auto &atom : bot_super->atomSpan()) {
    const auto &pos = atom.position();
    combined.addAtom(atom.element().symbol,
                     {pos.x(), pos.y(), static_cast<real_t>(static_cast<double>(pos.z()) - bot_zmin)});
  }

  const auto &top_inv = top_super->inverseLatticeVectors();
  const double z_shift = bot_thick + spec.gap_a - top_zmin;
  for (const auto &atom : top_super->atomSpan()) {
    const auto frac = top_inv * atom.position();
    const auto mapped_xy = (vec_a * frac.x()) + (vec_b * frac.y());
    const auto mapped_z = static_cast<real_t>(static_cast<double>(atom.position().z()) + z_shift);
    combined.addAtom(atom.element().symbol, {mapped_xy.x(), mapped_xy.y(), mapped_z});
  }

  return InterfaceResult{
      .cell = std::move(combined),
      .strain_a = match_a.strain,
      .strain_b = match_b.strain,
      .mult_bot_a = match_a.mult_bot,
      .mult_bot_b = match_b.mult_bot,
      .mult_top_a = match_a.mult_top,
      .mult_top_b = match_b.mult_top,
  };
}

std::expected<core::Cell, std::string>
AdsorptionBuilder::placeAdsorbate(const core::Cell &slab, const core::Cell &adsorbate,
                                  const AdsorbateSpec &spec) {
  if (slab.isEmpty() || adsorbate.isEmpty()) {
    return std::unexpected("AdsorptionBuilder: slab and adsorbate must be non-empty.");
  }
  const auto [slab_zmin, slab_zmax] = zRange(slab);
  (void)slab_zmin;

  std::vector<std::size_t> top_indices;
  for (std::size_t idx = 0U; idx < slab.atomCount(); ++idx) {
    if (static_cast<double>(slab.atoms()[idx].position().z()) >= slab_zmax - 0.75) {
      top_indices.push_back(idx);
    }
  }
  if (top_indices.empty()) {
    return std::unexpected("AdsorptionBuilder: failed detecting top surface layer.");
  }

  const std::size_t anchor_idx = top_indices[spec.site_index % top_indices.size()];
  const auto &anchor = slab.atoms()[anchor_idx].position();
  auto target_x = static_cast<double>(anchor.x());
  auto target_y = static_cast<double>(anchor.y());

  if ((spec.site == AdsorptionSiteKind::Bridge || spec.site == AdsorptionSiteKind::Hollow) &&
      top_indices.size() >= 2U) {
    std::vector<std::pair<double, std::size_t>> dists;
    for (const std::size_t idx : top_indices) {
      if (idx == anchor_idx) {
        continue;
      }
      const auto &pos = slab.atoms()[idx].position();
      const double dx_val = static_cast<double>(pos.x()) - target_x;
      const double dy_val = static_cast<double>(pos.y()) - target_y;
      dists.emplace_back((dx_val * dx_val) + (dy_val * dy_val), idx);
    }
    std::ranges::sort(dists);
    const std::size_t neighbors =
        (spec.site == AdsorptionSiteKind::Hollow && dists.size() >= 2U) ? 2U : 1U;
    double sum_x = target_x;
    double sum_y = target_y;
    for (std::size_t idx = 0U; idx < neighbors; ++idx) {
      const auto &pos = slab.atoms()[dists[idx].second].position();
      sum_x += static_cast<double>(pos.x());
      sum_y += static_cast<double>(pos.y());
    }
    const auto denom = static_cast<double>(neighbors + 1U);
    target_x = sum_x / denom;
    target_y = sum_y / denom;
  }

  const auto [ads_zmin, ads_zmax] = zRange(adsorbate);
  (void)ads_zmax;
  double ads_cx = 0.0;
  double ads_cy = 0.0;
  for (const auto &atom : adsorbate.atomSpan()) {
    ads_cx += static_cast<double>(atom.position().x());
    ads_cy += static_cast<double>(atom.position().y());
  }
  ads_cx /= static_cast<double>(adsorbate.atomCount());
  ads_cy /= static_cast<double>(adsorbate.atomCount());

  core::Cell result = slab;
  const double shift_x = target_x - ads_cx;
  const double shift_y = target_y - ads_cy;
  const double shift_z = (slab_zmax + spec.height_a) - ads_zmin;
  for (const auto &atom : adsorbate.atomSpan()) {
    const auto &pos = atom.position();
    result.addAtom(atom.element().symbol,
                   {static_cast<real_t>(static_cast<double>(pos.x()) + shift_x),
                    static_cast<real_t>(static_cast<double>(pos.y()) + shift_y),
                    static_cast<real_t>(static_cast<double>(pos.z()) + shift_z)});
  }
  return result;
}

std::expected<core::Cell, std::string>
DisorderBuilder::substituteRandom(const core::Cell &cell, std::string_view host_symbol,
                                  std::string_view dopant_symbol, double fraction,
                                  std::uint64_t seed) {
  if (cell.isEmpty() || fraction <= 0.0 || fraction > 1.0) {
    return std::unexpected("DisorderBuilder: cell must be non-empty and fraction in (0, 1].");
  }
  std::vector<std::size_t> host_indices;
  for (std::size_t idx = 0U; idx < cell.atomCount(); ++idx) {
    if (cell.atoms()[idx].element().symbol == host_symbol) {
      host_indices.push_back(idx);
    }
  }
  if (host_indices.empty()) {
    return std::unexpected("DisorderBuilder: host species not found in cell.");
  }
  const auto target_count = std::max<std::size_t>(
      1U, static_cast<std::size_t>(std::llround(fraction * static_cast<double>(host_indices.size()))));
  const auto chosen = selectSubstitutionIndices(std::move(host_indices), target_count, seed);

  core::Cell result = cell;
  for (const std::size_t idx : chosen) {
    auto replaced = DefectBuilder::substituteAtom(result, idx, dopant_symbol);
    if (!replaced) {
      return std::unexpected(replaced.error());
    }
    result = std::move(*replaced);
  }
  return result;
}

std::expected<std::vector<core::Cell>, std::string>
NebPathBuilder::interpolate(const core::Cell &reactant, const core::Cell &product,
                            int num_intermediate_images) {
  if (reactant.isEmpty() || reactant.atomCount() != product.atomCount()) {
    return std::unexpected("NebPathBuilder: reactant and product must have matching non-zero atom counts.");
  }
  if (num_intermediate_images < 1) {
    return std::unexpected("NebPathBuilder: num_intermediate_images must be >= 1.");
  }
  const auto &inv_r = reactant.inverseLatticeVectors();
  const auto &inv_p = product.inverseLatticeVectors();
  const auto &lat_r = reactant.latticeVectors();
  const math::Vector3<real_t> vec_a{lat_r[0][0], lat_r[0][1], lat_r[0][2]};
  const math::Vector3<real_t> vec_b{lat_r[1][0], lat_r[1][1], lat_r[1][2]};
  const math::Vector3<real_t> vec_c{lat_r[2][0], lat_r[2][1], lat_r[2][2]};

  const int total_images = num_intermediate_images + 2;
  std::vector<core::Cell> frames;
  frames.reserve(static_cast<std::size_t>(total_images));
  frames.push_back(reactant);

  for (int img = 1; img <= num_intermediate_images; ++img) {
    const double tau = static_cast<double>(img) / static_cast<double>(total_images - 1);
    core::Cell frame(vec_a, vec_b, vec_c);
    for (std::size_t idx = 0U; idx < reactant.atomCount(); ++idx) {
      const auto fr_r = inv_r * reactant.atoms()[idx].position();
      const auto fr_p = inv_p * product.atoms()[idx].position();
      const auto interp = interpolateMinimumImageFractional(
          {static_cast<double>(fr_r.x()), static_cast<double>(fr_r.y()),
           static_cast<double>(fr_r.z())},
          {static_cast<double>(fr_p.x()), static_cast<double>(fr_p.y()),
           static_cast<double>(fr_p.z())},
          tau);
      const auto cart = (vec_a * static_cast<real_t>(interp[0])) +
                        (vec_b * static_cast<real_t>(interp[1])) +
                        (vec_c * static_cast<real_t>(interp[2]));
      frame.addAtom(reactant.atoms()[idx].element().symbol, cart);
    }
    frames.push_back(std::move(frame));
  }
  frames.push_back(product);
  return frames;
}

} // namespace correlation::builders
