/**
 * @file PhaseInternalHelpers.hpp
 * @brief Shared descriptor lookup and capability helpers for PhaseSearchService TUs.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/StructureAnalyzer.hpp"
#include "app/viewmodel/PhaseSearchTypes.hpp"
#include "core/Cell.hpp"
#include <vector>

#include <cstddef>
#include <span>

namespace correlation::app::phase_detail {

inline constexpr std::size_t K_LUT_SIZE = 256;
inline constexpr std::size_t K_PARALLEL_ATOM_THRESHOLD = 2048;
inline constexpr std::size_t K_CACHE_MEMORY_BUDGET_BYTES = 256UL * 1024UL * 1024UL;
inline constexpr std::size_t K_BYTES_PER_ATOM_ESTIMATE = 72UL;
inline constexpr std::size_t K_MIN_CACHE_FRAMES = 32UL;
inline constexpr std::size_t K_MAX_CACHE_FRAMES = 512UL;

inline std::span<const real_t> extractDescriptorValues(const FramePhaseDescriptors &descriptors,
                                                       PhaseDescriptor descriptor) noexcept {
  switch (descriptor) {
  case PhaseDescriptor::Q6Bar:
    return descriptors.steinhardt ? descriptors.steinhardt->Q6_bar : std::span<const real_t>{};
  case PhaseDescriptor::Q4Bar:
    return descriptors.steinhardt ? descriptors.steinhardt->Q4_bar : std::span<const real_t>{};
  case PhaseDescriptor::Q6:
    return descriptors.steinhardt ? descriptors.steinhardt->Q6 : std::span<const real_t>{};
  case PhaseDescriptor::Q4:
    return descriptors.steinhardt ? descriptors.steinhardt->Q4 : std::span<const real_t>{};
  case PhaseDescriptor::W6Hat:
    return descriptors.steinhardt ? descriptors.steinhardt->W6_hat : std::span<const real_t>{};
  case PhaseDescriptor::W4Hat:
    return descriptors.steinhardt ? descriptors.steinhardt->W4_hat : std::span<const real_t>{};
  case PhaseDescriptor::LocalEntropy:
    return descriptors.local_entropy;
  case PhaseDescriptor::TwfNconn:
    return descriptors.twf_nconn;
  case PhaseDescriptor::QTet:
    return descriptors.q_tet;
  case PhaseDescriptor::Displacement:
    return descriptors.displacement;
  case PhaseDescriptor::D2Min:
    return descriptors.d2_min;
  case PhaseDescriptor::FermiLDOS:
    return descriptors.fermi_ldos;
  }
  return {};
}

[[nodiscard]] inline bool isSteinhardtDescriptor(PhaseDescriptor descriptor) noexcept {
  return descriptor == PhaseDescriptor::Q6Bar || descriptor == PhaseDescriptor::Q4Bar ||
         descriptor == PhaseDescriptor::Q6 || descriptor == PhaseDescriptor::Q4 ||
         descriptor == PhaseDescriptor::W6Hat || descriptor == PhaseDescriptor::W4Hat ||
         descriptor == PhaseDescriptor::TwfNconn;
}

[[nodiscard]] inline bool hasSingleDescriptor(const FramePhaseDescriptors &desc,
                                              PhaseDescriptor descriptor) noexcept {
  if (isSteinhardtDescriptor(descriptor)) {
    if (descriptor == PhaseDescriptor::TwfNconn) {
      return !desc.twf_nconn.empty();
    }
    return desc.steinhardt != nullptr;
  }
  if (descriptor == PhaseDescriptor::LocalEntropy) {
    return !desc.local_entropy.empty();
  }
  if (descriptor == PhaseDescriptor::QTet) {
    return !desc.q_tet.empty();
  }
  if (descriptor == PhaseDescriptor::Displacement) {
    return !desc.displacement.empty();
  }
  if (descriptor == PhaseDescriptor::D2Min) {
    return !desc.d2_min.empty();
  }
  if (descriptor == PhaseDescriptor::FermiLDOS) {
    return !desc.fermi_ldos.empty();
  }
  return false;
}

[[nodiscard]] inline bool hasRequiredDescriptors(const FramePhaseDescriptors &desc,
                                                 const PhaseSearchSettings &settings) noexcept {
  if (!hasSingleDescriptor(desc, settings.descriptor)) {
    return false;
  }
  if (settings.is_2d_mode && !hasSingleDescriptor(desc, settings.descriptor_y)) {
    return false;
  }
  return true;
}

[[nodiscard]] analysis::BondCutoffMatrix buildCellBondCutoffs(const core::Cell &cell);
[[nodiscard]] real_t computeMaxBondDistance(const analysis::BondCutoffMatrix &matrix,
                                            std::size_t num_elements);
[[nodiscard]] std::vector<real_t> computePerAtomFermiLdos(const core::Cell &target_cell);

} // namespace correlation::app::phase_detail
