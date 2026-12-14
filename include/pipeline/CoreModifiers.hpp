/**
 * @file CoreModifiers.hpp
 * @brief Core OVITO-parity selection, property computation, color-coding, geometric transform,
 * PBC wrap/unwrap, slicing, and dataset-combination modifiers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "core/Cell.hpp"
#include "pipeline/IModifier.hpp"
#include "render3d/Scene3D.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace correlation::pipeline {

/**
 * @class ExpressionSelectionModifier
 * @brief Selects atoms matching an ExpressionVM boolean/numeric expression into "Selection".
 */
class ExpressionSelectionModifier final : public IModifier {
public:
  explicit ExpressionSelectionModifier(std::string expression = "true")
      : expression_(std::move(expression)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.expression_selection";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Expression Selection"; }
  [[nodiscard]] const std::string &expression() const noexcept { return expression_; }
  void setExpression(std::string expr) { expression_ = std::move(expr); }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::string expression_;
};

/**
 * @class SelectTypeModifier
 * @brief Selects atoms whose element symbol matches any entry in element_symbols.
 */
class SelectTypeModifier final : public IModifier {
public:
  explicit SelectTypeModifier(std::vector<std::string> element_symbols = {})
      : element_symbols_(std::move(element_symbols)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "modifier.select_type"; }
  [[nodiscard]] std::string_view displayName() const override { return "Select Type"; }
  [[nodiscard]] const std::vector<std::string> &elementSymbols() const noexcept {
    return element_symbols_;
  }
  void setElementSymbols(std::vector<std::string> symbols) {
    element_symbols_ = std::move(symbols);
  }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::vector<std::string> element_symbols_;
};

/**
 * @class ExpandSelectionModifier
 * @brief Expands the current "Selection" across periodic neighbors within cutoff_radius.
 */
class ExpandSelectionModifier final : public IModifier {
public:
  explicit ExpandSelectionModifier(double cutoff_radius = 3.2, std::size_t num_iterations = 1U)
      : cutoff_radius_(cutoff_radius), num_iterations_(num_iterations) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.expand_selection";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Expand Selection"; }
  [[nodiscard]] double cutoffRadius() const noexcept { return cutoff_radius_; }
  void setCutoffRadius(double rad) noexcept { cutoff_radius_ = rad; }
  [[nodiscard]] std::size_t numIterations() const noexcept { return num_iterations_; }
  void setNumIterations(std::size_t iters) noexcept { num_iterations_ = iters; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  double cutoff_radius_{3.2};
  std::size_t num_iterations_{1U};
};

/**
 * @class InvertSelectionModifier
 * @brief Inverts the binary "Selection" property column (0 <-> 1).
 */
class InvertSelectionModifier final : public IModifier {
public:
  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.invert_selection";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Invert Selection"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
};

/**
 * @class DeleteSelectedModifier
 * @brief Removes all atoms where "Selection" != 0, compacting atoms, velocities, and properties.
 */
class DeleteSelectedModifier final : public IModifier {
public:
  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.delete_selected";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Delete Selected"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
};

/**
 * @class ComputePropertyModifier
 * @brief Evaluates an ExpressionVM formula and stores the per-atom result in output_property.
 */
class ComputePropertyModifier final : public IModifier {
public:
  ComputePropertyModifier(std::string output_property = "computed", std::string expression = "0",
                          bool only_selected = false)
      : output_property_(std::move(output_property)), expression_(std::move(expression)),
        only_selected_(only_selected) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.compute_property";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Compute Property"; }
  [[nodiscard]] const std::string &outputProperty() const noexcept { return output_property_; }
  [[nodiscard]] const std::string &expression() const noexcept { return expression_; }
  [[nodiscard]] bool onlySelected() const noexcept { return only_selected_; }
  void setOutputProperty(std::string name) { output_property_ = std::move(name); }
  void setExpression(std::string expr) { expression_ = std::move(expr); }
  void setOnlySelected(bool only_sel) noexcept { only_selected_ = only_sel; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::string output_property_;
  std::string expression_;
  bool only_selected_{false};
};

/**
 * @struct ColorCodingParams
 * @brief Parameters for mapping a scalar property column to per-atom RGB "Color".
 */
struct ColorCodingParams {
  std::string source_property{"csp"};
  std::size_t component{0U};
  double min_value{0.0};
  double max_value{1.0};
  bool auto_range{true};
  std::string colormap{"viridis"}; ///< "viridis", "plasma", "coolwarm", or "grayscale".
};

/**
 * @class ColorCodingModifier
 * @brief Maps a PropertyTable column to a Vec3f "Color" column in [0, 1]^3.
 */
class ColorCodingModifier final : public IModifier {
public:
  explicit ColorCodingModifier(ColorCodingParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.color_coding";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Color Coding"; }
  [[nodiscard]] ColorCodingParams &params() noexcept { return params_; }
  [[nodiscard]] const ColorCodingParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  ColorCodingParams params_;
};

/**
 * @class AssignColorModifier
 * @brief Assigns a constant RGB color in [0, 1]^3 to all (or selected) atoms in "Color".
 */
class AssignColorModifier final : public IModifier {
public:
  explicit AssignColorModifier(std::array<float, 3> color = {0.2F, 0.6F, 0.95F},
                               bool only_selected = false)
      : color_(color), only_selected_(only_selected) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.assign_color";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Assign Color"; }
  [[nodiscard]] std::array<float, 3> color() const noexcept { return color_; }
  void setColor(std::array<float, 3> rgb) noexcept { color_ = rgb; }
  [[nodiscard]] bool onlySelected() const noexcept { return only_selected_; }
  void setOnlySelected(bool only_sel) noexcept { only_selected_ = only_sel; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::array<float, 3> color_{0.2F, 0.6F, 0.95F};
  bool only_selected_{false};
};

/**
 * @class FreezePropertyModifier
 * @brief Copies a named PropertyTable column from ctx.reference_cell into the current frame.
 */
class FreezePropertyModifier final : public IModifier {
public:
  FreezePropertyModifier(std::string source_property = "ptm.structure_type",
                         std::string destination_property = "")
      : source_property_(std::move(source_property)),
        destination_property_(std::move(destination_property)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.freeze_property";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Freeze Property"; }
  [[nodiscard]] const std::string &sourceProperty() const noexcept { return source_property_; }
  [[nodiscard]] const std::string &destinationProperty() const noexcept {
    return destination_property_;
  }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::string source_property_;
  std::string destination_property_;
};

/**
 * @struct AffineTransformParams
 * @brief 3x3 linear matrix and 3D translation for AffineTransformModifier.
 */
struct AffineTransformParams {
  std::array<std::array<double, 3>, 3> matrix{{{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}};
  std::array<double, 3> translation{0.0, 0.0, 0.0};
  bool transform_atoms{true};
  bool transform_box{true};
  bool only_selected{false};
};

/**
 * @class AffineTransformModifier
 * @brief Applies a 3x3 affine transformation and translation to atom positions and/or simulation
 * box.
 */
class AffineTransformModifier final : public IModifier {
public:
  explicit AffineTransformModifier(AffineTransformParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.affine_transform";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Affine Transformation"; }
  [[nodiscard]] AffineTransformParams &params() noexcept { return params_; }
  [[nodiscard]] const AffineTransformParams &params() const noexcept { return params_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  AffineTransformParams params_;
};

/**
 * @class ReplicateModifier
 * @brief Replicates the simulation cell and all PropertyTable columns by (nx, ny, nz).
 */
class ReplicateModifier final : public IModifier {
public:
  explicit ReplicateModifier(std::size_t rep_x = 1U, std::size_t rep_y = 1U, std::size_t rep_z = 1U)
      : rep_x_(rep_x), rep_y_(rep_y), rep_z_(rep_z) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "modifier.replicate"; }
  [[nodiscard]] std::string_view displayName() const override { return "Replicate"; }
  [[nodiscard]] std::size_t repX() const noexcept { return rep_x_; }
  [[nodiscard]] std::size_t repY() const noexcept { return rep_y_; }
  [[nodiscard]] std::size_t repZ() const noexcept { return rep_z_; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  std::size_t rep_x_{1U};
  std::size_t rep_y_{1U};
  std::size_t rep_z_{1U};
};

/**
 * @enum PbcWrapMode
 * @brief Operation mode for WrapUnwrapPBCModifier.
 */
enum class PbcWrapMode : std::uint8_t {
  Wrap = 0,   ///< Fold all atoms into the primary [0, 1)^3 fractional cell.
  Unwrap = 1, ///< Unwrap atomic positions relative to ctx.reference_cell via minimum image.
};

/**
 * @class WrapUnwrapPBCModifier
 * @brief Wraps atoms into the primary periodic box or unwraps trajectories against reference_cell.
 */
class WrapUnwrapPBCModifier final : public IModifier {
public:
  explicit WrapUnwrapPBCModifier(PbcWrapMode mode = PbcWrapMode::Wrap) : mode_(mode) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.wrap_unwrap_pbc";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Wrap / Unwrap PBC"; }
  [[nodiscard]] PbcWrapMode mode() const noexcept { return mode_; }
  void setMode(PbcWrapMode mode) noexcept { mode_ = mode; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  PbcWrapMode mode_{PbcWrapMode::Wrap};
};

/**
 * @class SlicePlaneModifier
 * @brief Sets an oblique viewport SlicePlaneConfig or physically deletes atoms outside the slice.
 */
class SlicePlaneModifier final : public IModifier {
public:
  explicit SlicePlaneModifier(render3d::SlicePlaneConfig config = {}, bool delete_outside = false)
      : config_(config), delete_outside_(delete_outside) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "modifier.slice_plane"; }
  [[nodiscard]] std::string_view displayName() const override { return "Slice"; }
  [[nodiscard]] render3d::SlicePlaneConfig &config() noexcept { return config_; }
  [[nodiscard]] const render3d::SlicePlaneConfig &config() const noexcept { return config_; }
  [[nodiscard]] bool deleteOutside() const noexcept { return delete_outside_; }
  void setDeleteOutside(bool del) noexcept { delete_outside_ = del; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  render3d::SlicePlaneConfig config_;
  bool delete_outside_{false};
};

/**
 * @class CombineDatasetsModifier
 * @brief Appends all atoms from a secondary Cell into the active PipelineState, tagging
 * "dataset.id" (0 = primary, 1 = secondary).
 */
class CombineDatasetsModifier final : public IModifier {
public:
  explicit CombineDatasetsModifier(core::Cell secondary_cell = core::Cell())
      : secondary_cell_(std::move(secondary_cell)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.combine_datasets";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Combine Datasets"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

private:
  core::Cell secondary_cell_;
};

} // namespace correlation::pipeline
