/**
 * @file PhaseDescriptorEngine.cpp
 * @brief Per-atom order, Steinhardt, and electronic descriptor computation.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "analysis/StructureAnalyzer.hpp"
#include "app/viewmodel/PhaseSearchService.hpp"
#include "app/viewmodel/phase/PhaseInternalHelpers.hpp"
#include "calculators/order/LocalEntropyCalculator.hpp"
#include "calculators/order/SteinhardtCalculator.hpp"
#include "calculators/order/TenWoldeFrenkelCalculator.hpp"
#include "calculators/order/TetrahedralCalculator.hpp"
#include "calculators/scattering/TDOSCalculator.hpp"
#include "core/Cell.hpp"
#include "core/Trajectory.hpp"
#include "mlip/OrbV3GNNModel.hpp"
#include "physics/PhysicalData.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace correlation::app {

using phase_detail::buildCellBondCutoffs;
using phase_detail::computeMaxBondDistance;
using phase_detail::hasRequiredDescriptors;
using phase_detail::isSteinhardtDescriptor;
using phase_detail::K_BYTES_PER_ATOM_ESTIMATE;
using phase_detail::K_CACHE_MEMORY_BUDGET_BYTES;
using phase_detail::K_MAX_CACHE_FRAMES;
using phase_detail::K_MIN_CACHE_FRAMES;

namespace phase_detail {

namespace {
real_t getElementCovalentRadius(const std::string &symbol) {
  try {
    return physics::getCovalentRadius(symbol);
  } catch (const std::out_of_range &) {
    return static_cast<real_t>(1.5);
  }
}

} // namespace

analysis::BondCutoffMatrix buildCellBondCutoffs(const core::Cell &cell) {
  const auto &elements = cell.elements();
  const std::size_t num_elements = elements.size();
  analysis::BondCutoffMatrix matrix(num_elements);

  for (std::size_t i = 0; i < num_elements; ++i) {
    const real_t radius_a = getElementCovalentRadius(elements[i].symbol);
    for (std::size_t j = i; j < num_elements; ++j) {
      const real_t radius_b = getElementCovalentRadius(elements[j].symbol);
      const real_t sum_radii = radius_a + radius_b;
      const real_t min_bond_dist = sum_radii * static_cast<real_t>(0.6);
      const real_t max_bond_dist = sum_radii * static_cast<real_t>(1.3);
      matrix[i][j] = analysis::BondCutoffRange{
          .min_sq = min_bond_dist * min_bond_dist,
          .max_sq = max_bond_dist * max_bond_dist,
      };
      matrix[j][i] = matrix[i][j];
    }
  }
  return matrix;
}

real_t computeMaxBondDistance(const analysis::BondCutoffMatrix &matrix, std::size_t num_elements) {
  real_t max_dist = 0.0;
  for (std::size_t i = 0; i < num_elements; ++i) {
    for (std::size_t j = i; j < num_elements; ++j) {
      max_dist = std::max(max_dist, static_cast<real_t>(std::sqrt(matrix[i][j].max_sq)));
    }
  }
  return max_dist;
}

[[nodiscard]] std::vector<real_t> computePerAtomFermiLdos(const core::Cell &target_cell) {
  std::vector<real_t> values(target_cell.atomCount(), static_cast<real_t>(0.0));
  const auto model_path = mlip::OrbV3GNNModel::findDefaultModelPath();
  if (model_path.empty()) {
    return values;
  }
  try {
    const mlip::OrbV3GNNModel model(model_path);
    if (!model.isLoaded()) {
      return values;
    }
    calculators::TDOSParams tdos_params;
    tdos_params.model = &model;
    tdos_params.compute_idos = false;
    const auto detailed = calculators::TDOSCalculator::calculateDetailed(target_cell, tdos_params);
    if (detailed.diagnostics.per_atom_fermi_dos.size() == target_cell.atomCount()) {
      return detailed.diagnostics.per_atom_fermi_dos;
    }
  } catch (const std::exception &err) {
    values.assign(target_cell.atomCount(), static_cast<real_t>(0.0));
    std::cerr << "[PhaseSearchService] Fermi-LDOS evaluation skipped: " << err.what() << '\n';
  }
  return values;
}

} // namespace phase_detail

namespace {

[[nodiscard]] std::size_t computeAdaptiveCacheCapacity(std::size_t atom_count) noexcept {
  const std::size_t per_frame_bytes =
      std::max<std::size_t>(1UL, atom_count * K_BYTES_PER_ATOM_ESTIMATE);
  return std::clamp(K_CACHE_MEMORY_BUDGET_BYTES / per_frame_bytes, K_MIN_CACHE_FRAMES,
                    K_MAX_CACHE_FRAMES);
}

void populateMissingDescriptors(FramePhaseDescriptors &descriptors, const core::Cell &target_cell,
                                const PhaseSearchSettings &settings) {
  const auto &analyzer = *descriptors.analyzer;
  const auto active_desc = settings.descriptor;
  const bool is_2d = settings.is_2d_mode;
  const auto active_desc_y = settings.descriptor_y;

  const bool need_twf = (active_desc == PhaseDescriptor::TwfNconn) ||
                        (is_2d && active_desc_y == PhaseDescriptor::TwfNconn);
  const bool need_steinhardt =
      isSteinhardtDescriptor(active_desc) || (is_2d && isSteinhardtDescriptor(active_desc_y));

  if (need_steinhardt && (!descriptors.steinhardt ||
                          (need_twf && !descriptors.steinhardt->q6m_normalized.has_value()))) {
    const calculators::SteinhardtCalculator::SteinhardtOptions steinhardt_opts{
        .keep_q6m = need_twf,
    };
    auto computed = calculators::SteinhardtCalculator::calculatePerAtom(target_cell, &analyzer,
                                                                        steinhardt_opts);
    descriptors.steinhardt =
        std::make_shared<const calculators::SteinhardtCalculator::SteinhardtParams>(
            std::move(computed));
  }

  const bool need_entropy = (active_desc == PhaseDescriptor::LocalEntropy) ||
                            (is_2d && active_desc_y == PhaseDescriptor::LocalEntropy);
  if (need_entropy && descriptors.local_entropy.empty()) {
    descriptors.local_entropy =
        calculators::LocalEntropyCalculator::calculatePerAtom(target_cell, &analyzer);
  }

  if (need_twf && descriptors.twf_nconn.empty()) {
    const calculators::TenWoldeFrenkelParams twf_params{};
    descriptors.twf_nconn = calculators::TenWoldeFrenkelCalculator::calculatePerAtom(
        target_cell, &analyzer, twf_params, descriptors.steinhardt.get());
  }

  const bool need_qtet =
      (active_desc == PhaseDescriptor::QTet) || (is_2d && active_desc_y == PhaseDescriptor::QTet);
  if (need_qtet && descriptors.q_tet.empty()) {
    descriptors.q_tet =
        calculators::TetrahedralCalculator::calculatePerAtom(target_cell, &analyzer);
  }
}

} // namespace

std::shared_ptr<const FramePhaseDescriptors>
PhaseSearchService::computeDescriptorsSync(std::size_t frame_index) {
  if (!cell_provider_) {
    return nullptr;
  }

  auto maybe_cell_and_cutoffs = cell_provider_(frame_index);
  if (!maybe_cell_and_cutoffs) {
    return nullptr;
  }

  auto [target_cell, cutoffs] = std::move(*maybe_cell_and_cutoffs);
  if (target_cell.isEmpty() || target_cell.atomCount() == 0) {
    return nullptr;
  }

  PhaseSearchSettings active_settings;
  {
    const std::scoped_lock lock(phase_mutex_);
    active_settings = phase_settings_;
  }

  const auto existing = lru_cache_.peek(frame_index);
  auto descriptors = existing ? std::make_shared<FramePhaseDescriptors>(*existing)
                              : std::make_shared<FramePhaseDescriptors>();

  try {
    GpuDescriptorEvaluator gpu_eval;
    {
      const std::scoped_lock lock(phase_mutex_);
      gpu_eval = gpu_evaluator_;
    }

    if (cutoffs.empty() || cutoffs.size() != target_cell.elements().size()) {
      cutoffs = buildCellBondCutoffs(target_cell);
    }
    const real_t max_dist = computeMaxBondDistance(cutoffs, target_cell.elements().size());

    // GPU-accelerated pre-bake for large cells (>= 4k atoms) on scalar GPU-supported descriptors
    constexpr std::size_t K_GPU_PREBAKE_THRESHOLD = 4096;
    if (gpu_eval && target_cell.atomCount() >= K_GPU_PREBAKE_THRESHOLD) {
      const auto try_gpu = [&](PhaseDescriptor desc) {
        std::vector<real_t> vals;
        if (desc == PhaseDescriptor::LocalEntropy && descriptors->local_entropy.empty() &&
            gpu_eval(target_cell, desc, max_dist, vals) && vals.size() == target_cell.atomCount()) {
          descriptors->local_entropy = std::move(vals);
        } else if (desc == PhaseDescriptor::QTet && descriptors->q_tet.empty() &&
                   gpu_eval(target_cell, desc, max_dist, vals) &&
                   vals.size() == target_cell.atomCount()) {
          descriptors->q_tet = std::move(vals);
        } else if (desc == PhaseDescriptor::TwfNconn && descriptors->twf_nconn.empty() &&
                   gpu_eval(target_cell, desc, max_dist, vals) &&
                   vals.size() == target_cell.atomCount()) {
          descriptors->twf_nconn = std::move(vals);
        }
      };
      try_gpu(active_settings.descriptor);
      if (active_settings.is_2d_mode) {
        try_gpu(active_settings.descriptor_y);
      }
    }

    if (!hasRequiredDescriptors(*descriptors, active_settings)) {
      if (!descriptors->analyzer) {
        // Pass r_bin_width = 0.0 to skip allocating/filling unused RDF raw_histograms_ tensor
        descriptors->analyzer = std::make_shared<const analysis::StructureAnalyzer>(
            target_cell, max_dist, cutoffs, false, static_cast<real_t>(0.0));
      }
      populateMissingDescriptors(*descriptors, target_cell, active_settings);
      populateDeformationDescriptors(*descriptors, frame_index, target_cell, active_settings);
    }

    // Release heavy StructureAnalyzer neighbor graphs so scalar descriptors fit 32..512 frames
    descriptors->analyzer.reset();
    lru_cache_.setCapacity(computeAdaptiveCacheCapacity(target_cell.atomCount()));
    return descriptors;
  } catch (const std::exception &) {
    return nullptr;
  }
}

std::shared_ptr<const FramePhaseDescriptors>
PhaseSearchService::getOrComputeDescriptors(std::size_t frame_index) {
  auto cached = lru_cache_.get(frame_index);
  PhaseSearchSettings active_settings;
  {
    const std::scoped_lock lock(phase_mutex_);
    active_settings = phase_settings_;
  }
  if (cached && hasRequiredDescriptors(*cached, active_settings)) {
    return cached;
  }
  auto computed = computeDescriptorsSync(frame_index);
  if (computed) {
    lru_cache_.put(frame_index, computed);
  }
  return computed;
}

std::shared_ptr<const calculators::SteinhardtCalculator::SteinhardtParams>
PhaseSearchService::getOrComputeSteinhardt(std::size_t frame_index) {
  const auto descriptors = getOrComputeDescriptors(frame_index);
  return descriptors ? descriptors->steinhardt : nullptr;
}

} // namespace correlation::app
