/**
 * @file CalculatorGroups.hpp
 * @brief Canonical calculator group taxonomy, deterministic ordering, and CLI alias resolution.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include <array>
#include <cctype>
#include <cstddef>
#include <string_view>
#include <utility>

namespace correlation::calculators::groups {

/// @brief Canonical UI display names for the 7 calculator groups.
inline constexpr std::string_view kDistributions = "Distributions & Correlations";
inline constexpr std::string_view kScattering = "Scattering & Diffraction";
inline constexpr std::string_view kLocalOrder = "Local Order & Coordination";
inline constexpr std::string_view kCrystalsDefects = "Crystals & Defects";
inline constexpr std::string_view kTopologyPorosity = "Topology & Porosity";
inline constexpr std::string_view kDynamicsVibrations = "Dynamics & Vibrations";
inline constexpr std::string_view kElectronicML = "Electronic & ML";

/**
 * @brief Metadata describing a canonical calculator group.
 */
struct GroupDescriptor {
  std::string_view display_name; ///< Human-readable UI group header.
  std::string_view cli_slug;     ///< Canonical lowercase slug for CLI --disable-groups.
  size_t sort_order;             ///< Deterministic UI display rank (0-based).
};

/// @brief Ordered catalog of all canonical calculator groups.
inline constexpr std::array<GroupDescriptor, 7> kCanonicalGroups = {{
    {.display_name = kDistributions, .cli_slug = "distributions", .sort_order = 0},
    {.display_name = kScattering, .cli_slug = "scattering", .sort_order = 1},
    {.display_name = kLocalOrder, .cli_slug = "local-order", .sort_order = 2},
    {.display_name = kCrystalsDefects, .cli_slug = "crystals", .sort_order = 3},
    {.display_name = kTopologyPorosity, .cli_slug = "topology", .sort_order = 4},
    {.display_name = kDynamicsVibrations, .cli_slug = "dynamics", .sort_order = 5},
    {.display_name = kElectronicML, .cli_slug = "electronic", .sort_order = 6},
}};

/// @brief Legacy and convenience CLI group slugs mapped to canonical group display names.
inline constexpr std::array<std::pair<std::string_view, std::string_view>, 20> kCliGroupAliases = {{
    {"radial", kDistributions},          {"angular", kDistributions},
    {"spatial", kDistributions},         {"advanced", kDistributions},
    {"diffraction", kScattering},        {"local_order", kLocalOrder},
    {"local order", kLocalOrder},        {"order", kLocalOrder},
    {"structural", kLocalOrder},         {"structural", kCrystalsDefects},
    {"defects", kCrystalsDefects},       {"crystals-defects", kCrystalsDefects},
    {"rings", kTopologyPorosity},        {"porosity", kTopologyPorosity},
    {"dynamic", kDynamicsVibrations},    {"dynamical", kDynamicsVibrations},
    {"vibrations", kDynamicsVibrations}, {"ml", kElectronicML},
    {"machine-learning", kElectronicML}, {"machine learning", kElectronicML},
}};

/**
 * @brief Returns the canonical UI sort order for @p group_name.
 *
 * Unknown/custom groups (e.g., Python plugins or tests) receive `kCanonicalGroups.size()`
 * so they sort deterministically after all canonical groups.
 *
 * @param[in] group_name Group display name returned by BaseCalculator::getGroup().
 * @return Zero-based canonical rank, or `kCanonicalGroups.size()` if non-canonical.
 */
[[nodiscard]] constexpr size_t groupSortOrder(std::string_view group_name) noexcept {
  for (const auto &desc : kCanonicalGroups) {
    if (desc.display_name == group_name) {
      return desc.sort_order;
    }
  }
  return kCanonicalGroups.size();
}

/**
 * @brief Case-insensitive ASCII equality helper for group matching.
 * @param[in] lhs First string.
 * @param[in] rhs Second string.
 * @return true when both strings match ignoring ASCII letter case.
 */
[[nodiscard]] constexpr bool equalsAsciiIgnoreCase(std::string_view lhs,
                                                   std::string_view rhs) noexcept {
  if (lhs.size() != rhs.size()) {
    return false;
  }
  for (size_t idx = 0; idx < lhs.size(); ++idx) {
    const auto left_ch = static_cast<unsigned char>(lhs[idx]);
    const auto right_ch = static_cast<unsigned char>(rhs[idx]);
    const auto left_low = (left_ch >= 'A' && left_ch <= 'Z') ? (left_ch - 'A' + 'a') : left_ch;
    const auto right_low = (right_ch >= 'A' && right_ch <= 'Z') ? (right_ch - 'A' + 'a') : right_ch;
    if (left_low != right_low) {
      return false;
    }
  }
  return true;
}

/**
 * @brief Tests whether a lowercase CLI group token matches a calculator's group.
 *
 * Matches against the exact display name (case-insensitive), the canonical CLI slug,
 * and backwards-compatible legacy aliases (e.g., `radial`, `dynamic`, `rings`, `structural`).
 *
 * @param[in] calc_group Group display name from BaseCalculator::getGroup().
 * @param[in] lower_token Lowercase, trimmed CLI group token.
 * @return true if the token refers to @p calc_group.
 */
[[nodiscard]] constexpr bool matchesGroupToken(std::string_view calc_group,
                                               std::string_view lower_token) noexcept {
  if (equalsAsciiIgnoreCase(calc_group, lower_token)) {
    return true;
  }
  for (const auto &desc : kCanonicalGroups) {
    if (desc.display_name == calc_group && desc.cli_slug == lower_token) {
      return true;
    }
  }
  for (const auto &[alias, target_group] : kCliGroupAliases) {
    if (alias == lower_token && target_group == calc_group) {
      return true;
    }
  }
  return false;
}

} // namespace correlation::calculators::groups
