/**
 * @file AnalysisModifiers.hpp
 * @brief OVITO-parity analysis, bonding, binning, unwrapping, and time-series pipeline modifiers.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "pipeline/IModifier.hpp"

#include <cstdint>
#include <string>
#include <string_view>

namespace correlation::pipeline {

/**
 * @brief Parameters for DisplacementVectorsModifier.
 */
struct DisplacementVectorsParams {
  int reference_frame{0};
  bool use_pbc{true};
  bool affine_mapping{false};
  bool emit_arrows{true};
  float arrow_scale{1.0F};
  float min_magnitude{0.0F};
};

/**
 * @class DisplacementVectorsModifier
 * @brief Computes per-atom displacement vectors relative to a reference frame with MIC/affine
 * options.
 */
class DisplacementVectorsModifier final : public IModifier {
public:
  explicit DisplacementVectorsModifier(DisplacementVectorsParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.displacement_vectors";
  }
  [[nodiscard]] std::string_view displayName() const noexcept override {
    return "Displacement Vectors";
  }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const DisplacementVectorsParams &params() const noexcept { return params_; }
  [[nodiscard]] DisplacementVectorsParams &params() noexcept { return params_; }

private:
  DisplacementVectorsParams params_;
};

/**
 * @brief Parameters for CreateBondsModifier.
 */
struct CreateBondsParams {
  double uniform_cutoff{3.0};
  bool use_element_radii{false};
  double radius_scale{1.2};
};

/**
 * @class CreateBondsModifier
 * @brief Computes pairwise bonds via uniform or covalent-radius cutoffs and writes per-atom Bond
 * Count.
 */
class CreateBondsModifier final : public IModifier {
public:
  explicit CreateBondsModifier(CreateBondsParams params = {}) : params_(params) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.create_bonds";
  }
  [[nodiscard]] std::string_view displayName() const noexcept override { return "Create Bonds"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const CreateBondsParams &params() const noexcept { return params_; }
  [[nodiscard]] CreateBondsParams &params() noexcept { return params_; }

private:
  CreateBondsParams params_;
};

/**
 * @brief Parameters for HistogramModifier.
 */
struct HistogramModifierParams {
  std::string property_name{"Displacement Magnitude"};
  int component{-1};
  int num_bins{50};
  bool fix_range{false};
  double range_min{0.0};
  double range_max{1.0};
  bool only_selected{false};
  std::string table_name{"histogram"};
};

/**
 * @class HistogramModifier
 * @brief Computes a 1D histogram DataTable of any per-atom PropertyTable column.
 */
class HistogramModifier final : public IModifier {
public:
  explicit HistogramModifier(HistogramModifierParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "analysis.histogram"; }
  [[nodiscard]] std::string_view displayName() const noexcept override { return "Histogram"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const HistogramModifierParams &params() const noexcept { return params_; }
  [[nodiscard]] HistogramModifierParams &params() noexcept { return params_; }

private:
  HistogramModifierParams params_;
};

/**
 * @brief Parameters for SpatialBinningModifier.
 */
struct SpatialBinningParams {
  std::string property_name{"Displacement Magnitude"};
  int component{-1};
  int axis{2};
  int num_bins{20};
  std::string table_name{"spatial_binning"};
};

/**
 * @class SpatialBinningModifier
 * @brief Bins a per-atom property (or number density) along a crystallographic axis into a
 * DataTable.
 */
class SpatialBinningModifier final : public IModifier {
public:
  explicit SpatialBinningModifier(SpatialBinningParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.spatial_binning";
  }
  [[nodiscard]] std::string_view displayName() const noexcept override { return "Spatial Binning"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const SpatialBinningParams &params() const noexcept { return params_; }
  [[nodiscard]] SpatialBinningParams &params() noexcept { return params_; }

private:
  SpatialBinningParams params_;
};

/**
 * @class UnwrapTrajectoriesModifier
 * @brief Unwraps continuous atomic trajectories across periodic boundaries from frame 0 to
 * frame_index.
 */
class UnwrapTrajectoriesModifier final : public IModifier {
public:
  UnwrapTrajectoriesModifier() = default;

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.unwrap_trajectories";
  }
  [[nodiscard]] std::string_view displayName() const noexcept override {
    return "Unwrap Trajectories";
  }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;
};

/**
 * @brief Parameters for TimeAveragingModifier.
 */
struct TimeAveragingParams {
  std::string property_name{"Energy"};
  int start_frame{0};
  int end_frame{-1};
  int stride{1};
  std::string output_property{"TimeAveraged"};
};

/**
 * @class TimeAveragingModifier
 * @brief Averages a per-atom property or per-frame scalar quantity over a trajectory frame range.
 */
class TimeAveragingModifier final : public IModifier {
public:
  explicit TimeAveragingModifier(TimeAveragingParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "analysis.time_averaging";
  }
  [[nodiscard]] std::string_view displayName() const noexcept override { return "Time Averaging"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const TimeAveragingParams &params() const noexcept { return params_; }
  [[nodiscard]] TimeAveragingParams &params() noexcept { return params_; }

private:
  TimeAveragingParams params_;
};

/**
 * @brief Parameters for TimeSeriesModifier.
 */
struct TimeSeriesParams {
  std::string quantity{"Energy"};
  int start_frame{0};
  int end_frame{-1};
  int stride{1};
  std::string table_name{"time_series"};
};

/**
 * @class TimeSeriesModifier
 * @brief Extracts a per-frame scalar quantity across the parent trajectory into a DataTable.
 */
class TimeSeriesModifier final : public IModifier {
public:
  explicit TimeSeriesModifier(TimeSeriesParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "analysis.time_series"; }
  [[nodiscard]] std::string_view displayName() const noexcept override { return "Time Series"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const TimeSeriesParams &params() const noexcept { return params_; }
  [[nodiscard]] TimeSeriesParams &params() noexcept { return params_; }

private:
  TimeSeriesParams params_;
};

/**
 * @brief Parameters for VoronoiAnalysisModifier.
 */
struct VoronoiAnalysisParams {
  bool use_radical{false};
  std::string table_name{"voronoi"};
};

/**
 * @class VoronoiAnalysisModifier
 * @brief Computes per-atom Voronoi cell volume, coordination number, and sphericity, plus a
 *        per-atom summary DataTable.
 */
class VoronoiAnalysisModifier final : public IModifier {
public:
  explicit VoronoiAnalysisModifier(VoronoiAnalysisParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "analysis.voronoi"; }
  [[nodiscard]] std::string_view displayName() const override { return "Voronoi Analysis"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const VoronoiAnalysisParams &params() const noexcept { return params_; }
  [[nodiscard]] VoronoiAnalysisParams &params() noexcept { return params_; }

private:
  VoronoiAnalysisParams params_;
};

/**
 * @brief Parameters for ClusterAnalysisModifier.
 */
struct ClusterAnalysisParams {
  double cutoff{3.2};
  bool sort_by_size{true};
  bool only_selected{false};
  std::string table_name{"clusters"};
};

/**
 * @class ClusterAnalysisModifier
 * @brief Groups connected atoms within cutoff into clusters, writing per-atom Cluster ID / Size
 *        columns and a cluster summary DataTable (size, COM, radius of gyration).
 */
class ClusterAnalysisModifier final : public IModifier {
public:
  explicit ClusterAnalysisModifier(ClusterAnalysisParams params = {}) : params_(std::move(params)) {}

  [[nodiscard]] std::string_view typeId() const noexcept override { return "analysis.cluster"; }
  [[nodiscard]] std::string_view displayName() const override { return "Cluster Analysis"; }
  [[nodiscard]] std::uint64_t paramHash() const noexcept override;
  void apply(PipelineState &state, const EvalContext &ctx) const override;

  [[nodiscard]] const ClusterAnalysisParams &params() const noexcept { return params_; }
  [[nodiscard]] ClusterAnalysisParams &params() noexcept { return params_; }

private:
  ClusterAnalysisParams params_;
};

} // namespace correlation::pipeline
