/**
 * @file Phase3Modifiers.hpp
 * @brief Phase 3 OVITO-Pro parity pipeline modifiers: SmoothTrajectory, CoordinationAnalysis,
 *        TrajectoryLines, and ManualSelection with schema-driven parameter descriptors.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "pipeline/IModifier.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <string_view>
#include <vector>

namespace correlation::pipeline {

/**
 * @brief Parameters for SmoothTrajectoryModifier.
 */
struct SmoothTrajectoryParams {
  int window_size{3}; ///< Number of frames in sliding average window (odd >= 1).
  bool use_pbc{true}; ///< Use minimum-image convention when averaging across PBC.
};

/**
 * @class SmoothTrajectoryModifier
 * @brief Averages atomic positions over a sliding frame window to suppress thermal noise.
 */
class SmoothTrajectoryModifier final : public IModifier {
public:
  explicit SmoothTrajectoryModifier(SmoothTrajectoryParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.smooth_trajectory";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Smooth Trajectory"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
  [[nodiscard]] std::vector<ModifierParamDescriptor> describeParams() const override;
  bool setParam(std::string_view key, const ModifierParamDescriptor &value) override;

  [[nodiscard]] const SmoothTrajectoryParams &params() const noexcept { return params_; }
  [[nodiscard]] SmoothTrajectoryParams &params() noexcept { return params_; }

private:
  SmoothTrajectoryParams params_;
};

/**
 * @brief Parameters for CoordinationAnalysisModifier.
 */
struct CoordinationAnalysisParams {
  double cutoff{3.2};
  int num_bins{50};
  std::string table_name{"coordination_rdf"};
};

/**
 * @class CoordinationAnalysisModifier
 * @brief Computes per-atom coordination numbers within cutoff and a pairwise RDF DataTable.
 */
class CoordinationAnalysisModifier final : public IModifier {
public:
  explicit CoordinationAnalysisModifier(CoordinationAnalysisParams params = {})
      : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.coordination_analysis";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Coordination Analysis"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
  [[nodiscard]] std::vector<ModifierParamDescriptor> describeParams() const override;
  bool setParam(std::string_view key, const ModifierParamDescriptor &value) override;

  [[nodiscard]] const CoordinationAnalysisParams &params() const noexcept { return params_; }
  [[nodiscard]] CoordinationAnalysisParams &params() noexcept { return params_; }

private:
  CoordinationAnalysisParams params_;
};

/**
 * @brief Parameters for TrajectoryLinesModifier.
 */
struct TrajectoryLinesParams {
  int start_frame{0};
  int end_frame{-1};
  int stride{1};
  bool only_selected{false};
  float tube_radius{0.05F};
};

/**
 * @class TrajectoryLinesModifier
 * @brief Emits continuous unwrapped 3D path tube segments tracing atoms across trajectory frames.
 */
class TrajectoryLinesModifier final : public IModifier {
public:
  explicit TrajectoryLinesModifier(TrajectoryLinesParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.trajectory_lines";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Trajectory Lines"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
  [[nodiscard]] std::vector<ModifierParamDescriptor> describeParams() const override;
  bool setParam(std::string_view key, const ModifierParamDescriptor &value) override;

  [[nodiscard]] const TrajectoryLinesParams &params() const noexcept { return params_; }
  [[nodiscard]] TrajectoryLinesParams &params() noexcept { return params_; }

private:
  TrajectoryLinesParams params_;
};

/**
 * @class ManualSelectionModifier
 * @brief Applies an explicit list of user-picked atom indices (e.g. from 3D viewport RayPicker)
 *        into the binary "Selection" PropertyTable column.
 */
class ManualSelectionModifier final : public IModifier {
public:
  explicit ManualSelectionModifier(std::vector<std::size_t> atom_indices = {});

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.manual_selection";
  }
  [[nodiscard]] std::string_view displayName() const override { return "Manual Selection"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
  [[nodiscard]] std::vector<ModifierParamDescriptor> describeParams() const override;
  bool setParam(std::string_view key, const ModifierParamDescriptor &value) override;

  [[nodiscard]] const std::vector<std::size_t> &atomIndices() const noexcept {
    return atom_indices_;
  }
  void setAtomIndices(std::vector<std::size_t> indices);
  void addIndex(std::size_t index);
  void removeIndex(std::size_t index);
  void clear() noexcept { atom_indices_.clear(); }

private:
  std::vector<std::size_t> atom_indices_;
};

} // namespace correlation::pipeline
