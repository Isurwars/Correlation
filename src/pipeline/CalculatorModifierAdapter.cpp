/**
 * @file CalculatorModifierAdapter.cpp
 * @brief Pipeline modifier implementations wrapping Correlation's CalculatorFactory and Phase 1
 * structural, defect, surface, porous, and DXA calculators.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/CalculatorModifierAdapter.hpp"
#include "analysis/DistributionFunctions.hpp"
#include "calculators/CalculatorFactory.hpp"
#include "calculators/order/AcklandJonesCalculator.hpp"
#include "calculators/order/DiamondIDCalculator.hpp"

#include <cstdint>
#include <stdexcept>
#include <utility>

namespace correlation::pipeline {

namespace {

[[nodiscard]] std::uint64_t hashBool(std::uint64_t seed, bool flag) noexcept {
  return hashCombine64(seed, flag ? 1ULL : 0ULL);
}

[[nodiscard]] std::uint64_t
hashCustomRadii(std::uint64_t seed,
                const std::unordered_map<std::string, float> &radii) noexcept {
  std::uint64_t acc = 0ULL;
  for (const auto &[sym, rad] : radii) {
    acc ^= hashFloat(fnv1a64(sym), rad);
  }
  return hashCombine64(seed, acc);
}

[[nodiscard]] const core::Cell *resolveReferenceCell(const EvalContext &ctx) noexcept {
  if (ctx.reference_cell != nullptr) {
    return ctx.reference_cell;
  }
  if (ctx.trajectory != nullptr && !ctx.trajectory->getFrames().empty()) {
    return &ctx.trajectory->getFrames().front();
  }
  return nullptr;
}

[[nodiscard]] std::uint64_t hashPtmParams(std::uint64_t seed,
                                          const calculators::PTMParams &params) noexcept {
  seed = hashFloat(seed, params.rmsd_cutoff);
  seed = hashBool(seed, params.enable_fcc);
  seed = hashBool(seed, params.enable_hcp);
  seed = hashBool(seed, params.enable_bcc);
  seed = hashBool(seed, params.enable_ico);
  seed = hashBool(seed, params.enable_sc);
  seed = hashBool(seed, params.enable_cubic_diamond);
  seed = hashBool(seed, params.enable_hex_diamond);
  seed = hashFloat(seed, params.ipf_axis[0]);
  seed = hashFloat(seed, params.ipf_axis[1]);
  seed = hashFloat(seed, params.ipf_axis[2]);
  return seed;
}

} // namespace

GenericCalculatorModifier::GenericCalculatorModifier(std::string calculator_name)
    : calculator_name_(std::move(calculator_name)), display_name_("Calculator: " + calculator_name_) {
}

std::uint64_t GenericCalculatorModifier::paramHash() const noexcept {
  return hashCombine64(fnv1a64(typeId()), fnv1a64(calculator_name_));
}

void GenericCalculatorModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  const auto *calc = calculators::CalculatorFactory::instance().getCalculator(calculator_name_);
  if (calc == nullptr) {
    throw std::invalid_argument("Unknown calculator in GenericCalculatorModifier: " +
                                calculator_name_);
  }
  analysis::DistributionFunctions dists(state.sharedCell());
  calc->calculateFrame(dists, ctx.analysis_settings);
  auto &out_hists = state.mutableHistograms();
  for (const auto &[name, hist] : dists.getAllHistograms()) {
    out_hists.insert_or_assign(name, hist);
  }
}

std::uint64_t CSPModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.num_neighbors));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.num_bins));
  seed = hashDouble(seed, static_cast<double>(params_.max_domain));
  return seed;
}

void CSPModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  calculators::CSPCalculator::writeToPropertyTable(state.mutableCell(), params_);
}

std::uint64_t AcklandJonesModifier::paramHash() const noexcept { return fnv1a64(typeId()); }

void AcklandJonesModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  calculators::AcklandJonesCalculator::writeToPropertyTable(state.mutableCell());
}

std::uint64_t DiamondIDModifier::paramHash() const noexcept { return fnv1a64(typeId()); }

void DiamondIDModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  calculators::DiamondIDCalculator::writeToPropertyTable(state.mutableCell());
}

std::uint64_t AtomicStrainModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashDouble(seed, static_cast<double>(params_.cutoff));
  seed = hashBool(seed, params_.use_affine_mapping);
  return seed;
}

void AtomicStrainModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  const core::Cell *ref_cell = resolveReferenceCell(ctx);
  if (ref_cell == nullptr) {
    return;
  }
  (void)calculators::AtomicStrainCalculator::writeToPropertyTable(*ref_cell, state.mutableCell(),
                                                                  params_);
}

std::uint64_t WignerSeitzModifier::paramHash() const noexcept {
  return hashBool(fnv1a64(typeId()), params_.use_affine_mapping);
}

void WignerSeitzModifier::apply(PipelineState &state, const EvalContext &ctx) const {
  const core::Cell *ref_cell = resolveReferenceCell(ctx);
  if (ref_cell == nullptr) {
    return;
  }
  const auto res = calculators::WignerSeitzCalculator::writeToPropertyTable(
      *ref_cell, state.mutableCell(), params_);
  state.setAttribute("ws.vacancy_count", static_cast<std::int64_t>(res.vacancy_count));
  state.setAttribute("ws.interstitial_count", static_cast<std::int64_t>(res.interstitial_count));
  state.setAttribute("ws.antisite_count", static_cast<std::int64_t>(res.antisite_count));
}

std::uint64_t PTMModifier::paramHash() const noexcept {
  return hashPtmParams(fnv1a64(typeId()), params_);
}

void PTMModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const auto res = calculators::PTMCalculator::writeToPropertyTable(state.mutableCell(), params_);
  std::int64_t fcc_count = 0;
  std::int64_t hcp_count = 0;
  std::int64_t bcc_count = 0;
  std::int64_t other_count = 0;
  for (const auto stype : res.structure_types) {
    if (stype == calculators::PTMStructureType::FCC) {
      ++fcc_count;
    } else if (stype == calculators::PTMStructureType::HCP) {
      ++hcp_count;
    } else if (stype == calculators::PTMStructureType::BCC) {
      ++bcc_count;
    } else {
      ++other_count;
    }
  }
  state.setAttribute("ptm.fcc_count", fcc_count);
  state.setAttribute("ptm.hcp_count", hcp_count);
  state.setAttribute("ptm.bcc_count", bcc_count);
  state.setAttribute("ptm.other_count", other_count);
}

std::uint64_t GrainSegmentationModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashFloat(seed, params_.neighbor_cutoff);
  seed = hashFloat(seed, params_.misorientation_deg);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.min_grain_size));
  return hashPtmParams(seed, params_.ptm_params);
}

void GrainSegmentationModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  const auto res =
      calculators::GrainSegmentationCalculator::writeToPropertyTable(state.mutableCell(), params_);
  state.setAttribute("grain.count", static_cast<std::int64_t>(res.grains.size()));
}

std::uint64_t SurfaceMeshModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.mode));
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.probe_gas));
  seed = hashFloat(seed, params_.probe_radius);
  seed = hashFloat(seed, params_.grid_spacing);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.max_grid_dim));
  seed = hashFloat(seed, params_.radius_scale);
  seed = hashFloat(seed, params_.gaussian_isolevel);
  seed = hashFloat(seed, params_.mesh_opacity);
  seed = hashBool(seed, params_.extract_mesh);
  return hashCustomRadii(seed, params_.custom_radii);
}

void SurfaceMeshModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto res = calculators::SurfaceMeshCalculator::analyze(state.cell(), params_);
  if (!res.mesh.vertices.empty()) {
    state.mutableMeshes().push_back(std::move(res.mesh));
  }
  state.setAttribute("surface.area_ang2", res.surface_area_ang2);
  state.setAttribute("surface.total_porosity", res.total_porosity);
  state.setAttribute("surface.open_porosity", res.open_porosity);
  state.setAttribute("surface.closed_porosity", res.closed_porosity);
  state.setAttribute("surface.bulk_density_gcm3", res.bulk_density_gcm3);
  state.setAttribute("surface.skeletal_density_gcm3", res.skeletal_density_gcm3);
}

std::uint64_t PorousAnalyzerModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.probe_gas));
  seed = hashFloat(seed, params_.probe_radius);
  seed = hashFloat(seed, params_.grid_spacing);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.max_grid_dim));
  seed = hashFloat(seed, params_.radius_scale);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.psd_bins));
  seed = hashBool(seed, params_.compute_psd);
  seed = hashBool(seed, params_.compute_tortuosity);
  return hashCustomRadii(seed, params_.custom_radii);
}

void PorousAnalyzerModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto res = calculators::PorousAnalyzer::analyze(state.cell(), params_);
  if (!res.channel_skeleton.empty()) {
    auto &arrows = state.mutableArrows();
    arrows.insert(arrows.end(), res.channel_skeleton.begin(), res.channel_skeleton.end());
  }
  if (!res.psd_histogram.bins.empty()) {
    state.mutableHistograms().insert_or_assign("PSD", std::move(res.psd_histogram));
  }
  if (!res.cumulative_psd_histogram.bins.empty()) {
    state.mutableHistograms().insert_or_assign("CumulativePSD",
                                               std::move(res.cumulative_psd_histogram));
  }
  state.setAttribute("porous.lcd_ang", res.lcd_ang);
  state.setAttribute("porous.pld_ang", res.pld_ang);
  state.setAttribute("porous.dif_ang", res.dif_ang);
  state.setAttribute("porous.dimensionality",
                     static_cast<std::int64_t>(res.channel_dimensionality));
}

std::uint64_t DXAModifier::paramHash() const noexcept {
  std::uint64_t seed = fnv1a64(typeId());
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.crystal_structure));
  seed = hashFloat(seed, params_.ptm_rmsd_cutoff);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.max_trial_circuit_size));
  seed = hashFloat(seed, params_.line_smoothing_factor);
  seed = hashCombine64(seed, static_cast<std::uint64_t>(params_.smoothing_iterations));
  seed = hashFloat(seed, params_.tube_radius);
  return seed;
}

void DXAModifier::apply(PipelineState &state, const EvalContext & /*ctx*/) const {
  auto res = calculators::DXACalculator::analyzeAndWriteProperties(state.mutableCell(), params_);
  if (!res.dislocation_tubes.empty()) {
    auto &arrows = state.mutableArrows();
    arrows.insert(arrows.end(), res.dislocation_tubes.begin(), res.dislocation_tubes.end());
  }
  state.setAttribute("dxa.segment_count", static_cast<std::int64_t>(res.segments.size()));
  state.setAttribute("dxa.total_line_length_ang", res.total_line_length_ang);
  state.setAttribute("dxa.dislocation_density_m2", res.dislocation_density_m2);
}

} // namespace correlation::pipeline
