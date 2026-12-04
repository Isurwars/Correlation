/**
 * @file AnalysisRunner.cpp
 * @brief Implementation of AnalysisRunner.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/services/AnalysisRunner.hpp"
#include "AppWindow.h"
#include "app/core/AppController.hpp"
#include "app/services/AnalysisDispatcher.hpp"
#include "app/services/InputValidator.hpp"
#include "app/viewmodel/OnboardingController.hpp"
#include "app/viewmodel/PlotController.hpp"
#include "app/viewmodel/Structure3DController.hpp"
#include <algorithm>

namespace correlation::app {

AnalysisRunner::AnalysisRunner(::AppWindow &window, TrajectoryLoader &loader,
                               AnalysisDispatcher &dispatcher, ProgramOptions &options,
                               AppController &controller)
    : window_(window), loader_(loader), dispatcher_(dispatcher), options_(options),
      controller_(controller) {}

AnalysisRunner::~AnalysisRunner() {
  alive_->store(false, std::memory_order_release);
  if (analysis_thread_.joinable()) {
    analysis_thread_.join();
  }
}

void AnalysisRunner::updateProgress(float progress, const std::string &msg) {
  progress = std::clamp(progress, 0.0F, 1.0F);
  slint::invoke_from_event_loop([progress, msg, this, alive = alive_] {
    if (!alive->load(std::memory_order_acquire)) {
      return;
    }
    window_.set_progress(progress);
    if (auto *onboarding = controller_.getOnboardingController(); onboarding != nullptr) {
      onboarding->updateProgress(progress);
    }
    if (!msg.empty()) {
      window_.set_analysis_status_text(slint::SharedString(msg));
    }
  });
}

namespace {

[[nodiscard]] std::string determineStatusMessage(const std::string &err, bool is_cancelled) {
  if (!err.empty()) {
    return err;
  }
  if (is_cancelled) {
    return "Analysis Cancelled.";
  }
  return {AppDefaults::MSG_ANALYSIS_ENDED};
}

} // namespace

void AnalysisRunner::joinPreviousThreadAsync() {
  if (!analysis_thread_.joinable()) {
    return;
  }

  std::jthread old_thread = std::move(analysis_thread_);
  std::jthread([thread_to_join = std::move(old_thread)] mutable {
    if (thread_to_join.joinable()) {
      thread_to_join.join();
    }
  }).detach();
}

std::string AnalysisRunner::executeAnalysis() {
  if (loader_.trajectory() == nullptr || loader_.getFrameCount() == 0) {
    return {AppDefaults::MSG_ANALYSIS_ABORTED};
  }

  const auto result = dispatcher_.runAnalysis(*loader_.trajectoryMut(), options_);
  if (!result) {
    return result.error();
  }
  return {};
}

void AnalysisRunner::handleAnalysisCompletion(const std::string &err) {
  const bool cancelled = dispatcher_.isCancelled();
  const bool successful = err.empty() && !cancelled;

  window_.set_analysis_running(false);
  if (auto *onboarding = controller_.getOnboardingController(); onboarding != nullptr) {
    onboarding->endRun();
  }
  window_.set_analysis_status_text(slint::SharedString(determineStatusMessage(err, cancelled)));
  window_.set_analysis_done(successful);
  if (successful) {
    window_.set_results_stale(false);
  }
  window_.set_progress(successful ? 1.0F : 0.0F);

  if (!successful) {
    return;
  }

  window_.set_preview_active_tab(0);
  window_.set_active_panel(static_cast<int>(SidebarPanel::Plot2D));
  if (window_.get_left_col_width() < 220.0F) {
    const float last_w = window_.get_last_col_width();
    window_.set_left_col_width(last_w >= 220.0F ? last_w : 300.0F);
  }
  if (const auto traj_shared = loader_.trajectoryShared()) {
    dispatcher_.bindPerFrameTrajectory(traj_shared);
  }
  controller_.getPlotController()->populatePlotList();
  if (window_.get_selected_plot_index() < 0 && window_.get_plot_items()->row_count() > 0) {
    window_.set_selected_plot_index(0);
    window_.invoke_select_plot(0);
  }
  controller_.populateExportAnalyses();
  if (auto *s3d = controller_.getStructure3DController(); s3d != nullptr) {
    s3d->set3DModeActive(false);
    if (const auto *dist_funcs = dispatcher_.getDistributionFunctions(); dist_funcs != nullptr) {
      s3d->setDistributionStore(dist_funcs->getPerFrameStore());
    }
  }
  if (const auto traj_shared = loader_.trajectoryShared()) {
    dispatcher_.startPerFramePrebake(traj_shared);
  }
}

void AnalysisRunner::handleRunAnalysis() {
  if (window_.get_analysis_running()) {
    return;
  }

  if (!controller_.getInputValidator()->validateInputs()) {
    return;
  }

  window_.set_analysis_done(false); // Reset done state
  window_.set_results_stale(false);
  window_.set_analysis_running(true);
  window_.set_progress(0.0F);
  if (auto *onboarding = controller_.getOnboardingController(); onboarding != nullptr) {
    onboarding->beginRun();
  }
  window_.set_analysis_status_text(slint::SharedString(AppDefaults::MSG_RUNNING_ANALYSIS));

  // Create a ProgramOptions object from the UI properties
  options_ = controller_.handleOptionsfromUI();

  // Set the progress callback
  dispatcher_.setProgressCallback(
      [this](float progress, const std::string &msg) { updateProgress(progress, msg); });

  // Run analysis in a separate thread asynchronously without blocking GUI event loop
  joinPreviousThreadAsync();

  analysis_thread_ = std::jthread([this, alive = alive_] {
    const std::string err = executeAnalysis();
    slint::invoke_from_event_loop([this, alive, err] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      handleAnalysisCompletion(err);
    });
  });
}

} // namespace correlation::app
