/**
 * @file AdvancedBuilders.hpp
 * @brief Advanced parametric atomistic builders: Interface/Heterostructure stacking,
 *        Adsorption site docking (Top/Bridge/Hollow), Substitutional Disorder, and
 *        PBC-aware Minimum-Image NEB Path interpolation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"

#include <cstdint>
#include <expected>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::builders {

/**
 * @brief Parameters for stacking two periodic slabs into a coherent heterostructure interface.
 */
struct InterfaceSpec {
  int max_supercell_mult{4}; ///< Maximum lateral tiling multiplier along a and b.
  double gap_a{2.2};         ///< Interfacial separation along c in Angstroms.
  double vacuum_a{12.0};     ///< Vacuum padding above the top slab in Angstroms.
};

/**
 * @brief Output of InterfaceBuilder including achieved lateral mismatch strains.
 */
struct InterfaceResult {
  core::Cell cell;
  double strain_a{0.0};
  double strain_b{0.0};
  int mult_bot_a{1};
  int mult_bot_b{1};
  int mult_top_a{1};
  int mult_top_b{1};
};

/**
 * @brief Builds lattice-matched slab heterostructure interfaces.
 */
class InterfaceBuilder {
public:
  /**
   * @brief Tiles and stacks `top_slab` onto `bottom_slab` minimizing lateral mismatch strain.
   */
  [[nodiscard]] static std::expected<InterfaceResult, std::string>
  build(const core::Cell &bottom_slab, const core::Cell &top_slab,
        const InterfaceSpec &spec = {});
};

/**
 * @brief High-symmetry surface adsorption site type.
 */
enum class AdsorptionSiteKind : std::uint8_t {
  Top,
  Bridge,
  Hollow,
};

/**
 * @brief Parameters for docking an adsorbate molecule onto a surface slab.
 */
struct AdsorbateSpec {
  AdsorptionSiteKind site{AdsorptionSiteKind::Top};
  double height_a{2.0};        ///< Height above top surface plane in Angstroms.
  std::size_t site_index{0U};  ///< Index among detected top-surface atoms.
};

/**
 * @brief Docks an adsorbate Cell onto Top, Bridge, or Hollow sites of a periodic slab.
 */
class AdsorptionBuilder {
public:
  /**
   * @brief Places `adsorbate` onto `slab` at the requested high-symmetry site.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  placeAdsorbate(const core::Cell &slab, const core::Cell &adsorbate,
                 const AdsorbateSpec &spec = {});
};

/**
 * @brief Deterministic substitutional solid-solution / alloy disorder generator.
 */
class DisorderBuilder {
public:
  /**
   * @brief Replaces `fraction` (in (0, 1]) of `host_symbol` atoms with `dopant_symbol`.
   */
  [[nodiscard]] static std::expected<core::Cell, std::string>
  substituteRandom(const core::Cell &cell, std::string_view host_symbol,
                   std::string_view dopant_symbol, double fraction, std::uint64_t seed = 42U);
};

/**
 * @brief PBC minimum-image NEB reaction path interpolator.
 */
class NebPathBuilder {
public:
  /**
   * @brief Generates `num_intermediate_images + 2` frames from `reactant` to `product`.
   */
  [[nodiscard]] static std::expected<std::vector<core::Cell>, std::string>
  interpolate(const core::Cell &reactant, const core::Cell &product,
              int num_intermediate_images = 5);
};

} // namespace correlation::builders
