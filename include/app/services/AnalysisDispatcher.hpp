/**
 * @file AnalysisDispatcher.hpp
 * @brief Service coordinating correlation analysis execution and file export.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#pragma once

#include "analysis/DistributionFunctions.hpp"
#include "app/core/AppOptions.hpp"
#include "core/Trajectory.hpp"

#include <atomic>
#include <expected>
#include <functional>
#include <map>
#include <memory>
#include <shared_mutex>
#include <string>
#include <thread>
#include <vector>

namespace correlation::app {

/**
 * @class AnalysisDispatcher
 * @brief Dispatches analysis workflows to CorrelationEngine, handles cancellation, and exports
 * data.
 */
class AnalysisDispatcher {
public:
  using ProgressCallback = std::function<void(float, const std::string &)>;

  AnalysisDispatcher() = default;
  ~AnalysisDispatcher();

  AnalysisDispatcher(const AnalysisDispatcher &) = delete;
  AnalysisDispatcher &operator=(const AnalysisDispatcher &) = delete;
  AnalysisDispatcher(AnalysisDispatcher &&) = delete;
  AnalysisDispatcher &operator=(AnalysisDispatcher &&) = delete;

  /**
   * @brief Executes analysis for the given trajectory and options.
   * @param[in] trajectory Source trajectory with structures to analyze.
   * @param[in] options Analytical configuration parameters.
   * @return Success or error message.
   */
  std::expected<void, std::string> runAnalysis(correlation::core::Trajectory *trajectory,
                                               const ProgramOptions &options);

  /**
   * @brief Executes analysis for the given trajectory reference and options.
   * @param[in] trajectory Source trajectory reference with structures to analyze.
   * @param[in] options Analytical configuration parameters.
   * @return Success or error message.
   */
  std::expected<void, std::string> runAnalysis(correlation::core::Trajectory &trajectory,
                                               const ProgramOptions &options);

  /**
   * @brief Executes a rapid single-frame RDF calculation for fast live calibration preview.
   * @param[in] trajectory Source trajectory reference with structures to analyze.
   * @param[in] options Analytical configuration parameters.
   * @return Success or error message.
   */
  std::expected<void, std::string> runFastPreviewRDF(correlation::core::Trajectory *trajectory,
                                                     const ProgramOptions &options);

  /**
   * @brief Selectively recalculates only bond-dependent algorithms when bond cutoffs change.
   * Preserves already calculated distance-based distributions (RDF, S(Q), XRD) and dynamic
   * properties. If no previous results exist, falls back to full analysis.
   * @param[in] trajectory Source trajectory with structures to analyze.
   * @param[in] options Analytical configuration parameters with updated bond cutoffs.
   * @return Success or error message.
   */
  std::expected<void, std::string>
  runSelectiveRecalculation(correlation::core::Trajectory *trajectory,
                            const ProgramOptions &options);

  /**
   * @brief Selectively recalculates only bond-dependent algorithms when bond cutoffs change.
   * @param[in] trajectory Source trajectory reference with structures to analyze.
   * @param[in] options Analytical configuration parameters with updated bond cutoffs.
   * @return Success or error message.
   */
  std::expected<void, std::string>
  runSelectiveRecalculation(correlation::core::Trajectory &trajectory,
                            const ProgramOptions &options);

  /**
   * @brief Queries whether a calculator depends on bond cutoffs.
   * @param[in] calc_id Name or abbreviation of calculator.
   * @return True if calculator depends on bond cutoffs, false otherwise.
   */
  [[nodiscard]] static bool isBondDependentCalculator(std::string_view calc_id) noexcept;

  /**
   * @brief Gets all canonical calculator names that depend on bond cutoffs.
   * @return Vector of canonical calculator name strings.
   */
  [[nodiscard]] static std::vector<std::string> getBondDependentCalculatorNames();

  /**
   * @brief Validates analysis configuration before execution.
   * @param[in] options Options to validate.
   * @return Success (void) or error message string.
   */
  [[nodiscard]] static std::expected<void, std::string>
  validateOptions(const ProgramOptions &options);

  /**
   * @brief Writes analytical results to disk (CSV, HDF5, Parquet).
   * @param[in] options Configuration specifying output formats and destination.
   * @return Success or error message.
   */
  std::expected<void, std::string> writeFiles(const ProgramOptions &options) const;

  /**
   * @brief Signals running analysis to abort at next cancellation checkpoint.
   */
  void cancelAnalysis() noexcept {
    cancel_flag_ = true;
    prebake_cancel_.store(true, std::memory_order_release);
  }

  /**
   * @brief Checks if cancellation was requested.
   */
  [[nodiscard]] bool isCancelled() const noexcept { return cancel_flag_; }

  /**
   * @brief Sets progress notification hook.
   */
  void setProgressCallback(ProgressCallback callback) { progress_callback_ = std::move(callback); }

  /**
   * @brief Gets all available histogram names from last completed analysis.
   */
  [[nodiscard]] std::vector<std::string> getAvailableHistogramNames() const;

  /**
   * @brief Retrieves a specific analytical histogram by name.
   */
  [[nodiscard]] const correlation::analysis::Histogram *getHistogram(const std::string &name) const;

  /**
   * @brief Retrieves all analytical histograms from last run.
   */
  [[nodiscard]] const std::map<std::string, correlation::analysis::Histogram> &
  getHistograms() const;

  /**
   * @brief Retrieves Ashcroft-Langreth weights for partial structure factors.
   */
  [[nodiscard]] std::map<std::string, real_t> getAshcroftWeights() const;

  /**
   * @brief Returns active DistributionFunctions pointer.
   */
  [[nodiscard]] const correlation::analysis::DistributionFunctions *
  getDistributionFunctions() const noexcept {
    const std::shared_lock lock(df_mutex_);
    return df_.get();
  }

  /**
   * @brief Injects an existing DistributionFunctions container (useful for testing).
   * @param distribution_functions Container to inject.
   */
  void setDistributionFunctions(std::unique_ptr<correlation::analysis::DistributionFunctions>
                                    distribution_functions) noexcept {
    const std::unique_lock lock(df_mutex_);
    df_ = std::move(distribution_functions);
  }

  /**
   * @brief Stores or updates an external histogram (e.g. DFT DOS/Bands/Phonons) independent of
   *        MD DistributionFunctions runs so it survives MD re-runs and uses PlotController.
   */
  void setExternalHistogram(const std::string &name, correlation::analysis::Histogram hist);

  /**
   * @brief Clears all external histograms.
   */
  void clearExternalHistograms() noexcept;

  /**
   * @brief Clears current results.
   */
  void clear() noexcept;

  /**
   * @brief Attaches a shared trajectory to lazily populate out-of-range 1D frame curves on demand.
   * @param[in] trajectory Shared pointer to active trajectory.
   */
  void bindPerFrameTrajectory(std::shared_ptr<const correlation::core::Trajectory> trajectory);

  /**
   * @brief Starts a cancellable background worker to pre-bake remaining 1D per-frame curves.
   * @param[in] trajectory Shared pointer to active trajectory.
   * @param[in] on_complete Optional completion callback.
   */
  void startPerFramePrebake(std::shared_ptr<const correlation::core::Trajectory> trajectory,
                            std::function<void()> on_complete = nullptr);

  /**
   * @brief Stops and joins any running per-frame pre-bake worker thread.
   */
  void stopPerFramePrebake() noexcept;

private:
  mutable std::shared_mutex df_mutex_;
  std::unique_ptr<correlation::analysis::DistributionFunctions> df_;
  std::map<std::string, correlation::analysis::Histogram> external_histograms_;
  correlation::analysis::AnalysisSettings last_settings_{};
  correlation::analysis::BondCutoffMatrix last_bond_cutoffs_{};
  std::atomic<bool> cancel_flag_{false};
  std::atomic<bool> prebake_cancel_{false};
  std::jthread prebake_thread_;
  ProgressCallback progress_callback_;
};

} // namespace correlation::app
