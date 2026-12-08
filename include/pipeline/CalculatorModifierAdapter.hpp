/**
 * @file CalculatorModifierAdapter.hpp
 * @brief Adapters wrapping Correlation's CalculatorFactory calculators and Phase 1 structural,
 * defect, surface, porous, and DXA calculators as composable IModifier nodes.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "calculators/order/AtomicStrainCalculator.hpp"
#include "calculators/order/CSPCalculator.hpp"
#include "calculators/order/DXACalculator.hpp"
#include "calculators/order/GrainSegmentationCalculator.hpp"
#include "calculators/order/PTMCalculator.hpp"
#include "calculators/order/WignerSeitzCalculator.hpp"
#include "calculators/spatial/PorousAnalyzer.hpp"
#include "calculators/spatial/SurfaceMeshCalculator.hpp"
#include "pipeline/IModifier.hpp"

#include <string>

namespace correlation::pipeline {

/**
 * @class GenericCalculatorModifier
 * @brief Wraps any frame calculator registered in CalculatorFactory by name or short name.
 */
class GenericCalculatorModifier final : public IModifier {
public:
  explicit GenericCalculatorModifier(std::string calculator_name);

  [[nodiscard]] std::string_view typeId() const noexcept override { return "calculator.generic"; }
  [[nodiscard]] std::string_view displayName() const override { return display_name_; }
  [[nodiscard]] const std::string &calculatorName() const noexcept { return calculator_name_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::string calculator_name_;
  std::string display_name_;
};

/**
 * @class CSPModifier
 * @brief Pipeline modifier executing Centro-Symmetry Parameter (CSP) analysis.
 */
class CSPModifier final : public IModifier {
public:
  explicit CSPModifier(calculators::CSPParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "calculator.csp"; }
  [[nodiscard]] std::string_view displayName() const override { return "Centro-Symmetry (CSP)"; }
  [[nodiscard]] calculators::CSPParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::CSPParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::CSPParams params_;
};

/**
 * @class AcklandJonesModifier
 * @brief Pipeline modifier executing Ackland-Jones local crystal classification.
 */
class AcklandJonesModifier final : public IModifier {
public:
  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "calculator.ackland_jones";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Ackland-Jones Analysis"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
};

/**
 * @class DiamondIDModifier
 * @brief Pipeline modifier executing Cubic/Hexagonal Diamond identification.
 */
class DiamondIDModifier final : public IModifier {
public:
  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "calculator.diamond_id";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Identify Diamond"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
};

/**
 * @class AtomicStrainModifier
 * @brief Pipeline modifier computing atomic Green-Lagrange strain and D^2_min vs reference frame.
 */
class AtomicStrainModifier final : public IModifier {
public:
  explicit AtomicStrainModifier(calculators::AtomicStrainParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "calculator.atomic_strain";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Atomic Strain"; }
  [[nodiscard]] calculators::AtomicStrainParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::AtomicStrainParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::AtomicStrainParams params_;
};

/**
 * @class WignerSeitzModifier
 * @brief Pipeline modifier executing Wigner-Seitz point-defect analysis vs reference frame.
 */
class WignerSeitzModifier final : public IModifier {
public:
  explicit WignerSeitzModifier(calculators::WignerSeitzParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "calculator.wigner_seitz";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Wigner-Seitz Defects"; }
  [[nodiscard]] calculators::WignerSeitzParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::WignerSeitzParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::WignerSeitzParams params_;
};

/**
 * @class PTMModifier
 * @brief Pipeline modifier executing Polyhedral Template Matching (PTM).
 */
class PTMModifier final : public IModifier {
public:
  explicit PTMModifier(calculators::PTMParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "calculator.ptm"; }
  [[nodiscard]] std::string_view displayName() const override {
    return "Polyhedral Template Matching";
  }
  [[nodiscard]] calculators::PTMParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::PTMParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::PTMParams params_;
};

/**
 * @class GrainSegmentationModifier
 * @brief Pipeline modifier executing PTM-based crystalline grain segmentation.
 */
class GrainSegmentationModifier final : public IModifier {
public:
  explicit GrainSegmentationModifier(calculators::GrainSegmentationParams params = {})
      : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "calculator.grain_segmentation";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Grain Segmentation"; }
  [[nodiscard]] calculators::GrainSegmentationParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::GrainSegmentationParams &params() const noexcept {
    return params_;
  }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::GrainSegmentationParams params_;
};

/**
 * @class SurfaceMeshModifier
 * @brief Pipeline modifier constructing Connolly SES/SAS or Gaussian surface meshes.
 */
class SurfaceMeshModifier final : public IModifier {
public:
  explicit SurfaceMeshModifier(calculators::SurfaceMeshParams params = {})
      : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "calculator.surface_mesh";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Construct Surface Mesh"; }
  [[nodiscard]] calculators::SurfaceMeshParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::SurfaceMeshParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::SurfaceMeshParams params_;
};

/**
 * @class PorousAnalyzerModifier
 * @brief Pipeline modifier computing LCD/PLD, Gelb-Gubbins PSD, dimensionality, and tortuosity.
 */
class PorousAnalyzerModifier final : public IModifier {
public:
  explicit PorousAnalyzerModifier(calculators::PorousAnalysisParams params = {})
      : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "calculator.porous"; }
  [[nodiscard]] std::string_view displayName() const override { return "Porous Network Analysis"; }
  [[nodiscard]] calculators::PorousAnalysisParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::PorousAnalysisParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::PorousAnalysisParams params_;
};

/**
 * @class DXAModifier
 * @brief Pipeline modifier running Dislocation Extraction Analysis (DXA).
 */
class DXAModifier final : public IModifier {
public:
  explicit DXAModifier(calculators::DXAParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "calculator.dxa"; }
  [[nodiscard]] std::string_view displayName() const override {
    return "Dislocation Analysis (DXA)";
  }
  [[nodiscard]] calculators::DXAParams &params() noexcept { return params_; }
  [[nodiscard]] const calculators::DXAParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  calculators::DXAParams params_;
};

} // namespace correlation::pipeline
