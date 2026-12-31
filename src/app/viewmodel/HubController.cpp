/**
 * @file HubController.cpp
 * @brief Implementation of the Slint MVVM Calculation Hub controller (Panel 8).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/HubController.hpp"
#include "AppWindow.h"
#include "utils/NumberParse.hpp"

#include <array>
#include <filesystem>
#include <nfd.h>
#include <thread>

namespace correlation::app {

namespace {

[[nodiscard]] double parseDoubleOr(std::string_view text, double fallback) {
  return correlation::utils::parseDoubleOr(text, fallback);
}

} // namespace

HubController::HubController(::AppWindow &window, TrajectoryLoader &loader)
    : window_(window), loader_(loader), alive_(std::make_shared<std::atomic<bool>>(true)),
      worker_([this] { workerLoop(); }) {}

HubController::~HubController() {
  alive_->store(false, std::memory_order_release);
  {
    const std::scoped_lock lock(queue_mutex_);
    stop_worker_ = true;
    tasks_.clear();
  }
  queue_cv_.notify_one();
}

void HubController::workerLoop() {
  while (true) {
    std::function<void()> task;
    {
      std::unique_lock lock(queue_mutex_);
      queue_cv_.wait(lock, [this] { return stop_worker_ || !tasks_.empty(); });
      if (stop_worker_) {
        return;
      }
      task = std::move(tasks_.front());
      tasks_.pop_front();
    }
    if (task) {
      task();
    }
  }
}

void HubController::enqueueTask(std::function<void()> task) {
  {
    const std::scoped_lock lock(queue_mutex_);
    tasks_.push_back(std::move(task));
  }
  queue_cv_.notify_one();
}

void HubController::registerCallbacks() {
  const auto &hub = window_.global<HubState>();
  hub.on_hub_open_calculation([this] { handleOpenCalculation(); });
  hub.on_hub_analyze_symmetry([this] { handleAnalyzeSymmetry(); });
  hub.on_hub_generate_deck([this] { handleGenerateDeck(); });
  hub.on_hub_fit_eos([this] { handleFitEos(); });
  hub.on_hub_compute_work_function([this] { handleComputeWorkFunction(); });
  hub.on_hub_clear([this] { handleClear(); });
}

void HubController::handleOpenCalculation() {
  nfdchar_t *out_path = nullptr;
  constexpr std::array<nfdfilteritem_t, 2> FILTERS = {{
      {.name = "VASP / CASTEP / LAMMPS / Cube",
       .spec = "castep,bands,phonon,phonon_dos,geom,magres,den_fmt,xml,cube,cub,lammps,log,txt"},
      {.name = "All Files", .spec = "*"},
  }};
  const nfdresult_t res = NFD_OpenDialog(&out_path, FILTERS.data(),
                                         static_cast<nfdfiltersize_t>(FILTERS.size()), nullptr);
  if (res != NFD_OKAY || out_path == nullptr) {
    return;
  }
  const std::filesystem::path selected(out_path);
  NFD_FreePath(out_path);

  auto status = window_.global<HubState>().get_status();
  status.is_loading = true;
  status.status_message = slint::SharedString("Parsing " + selected.filename().string() + "...");
  window_.global<HubState>().set_status(status);

  const auto alive = alive_;
  const std::uint64_t gen = request_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueTask([this, alive, gen, selected] {
    const auto summary = HubCalculationService::loadAndSummarize(selected);
    slint::invoke_from_event_loop([this, alive, gen, summary] {
      if (!alive->load(std::memory_order_acquire) ||
          request_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
      cur.is_loading = false;
      window_.global<HubState>().set_status(cur);
      if (!summary.has_value()) {
        setStatusMessage("Parse failed: " + summary.error());
        return;
      }
      applySummaryToUi(summary.value());
    });
  });
}

void HubController::handleAnalyzeSymmetry() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    setStatusMessage("Load a structure first to run symmetry analysis.");
    return;
  }
  const core::Cell cell_copy = traj->getFrames().front();
  auto status = window_.global<HubState>().get_status();
  status.is_loading = true;
  status.status_message = slint::SharedString("Analyzing crystallographic symmetry...");
  window_.global<HubState>().set_status(status);

  const auto alive = alive_;
  const std::uint64_t gen = request_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueTask([this, alive, gen, cell_copy] {
    const auto sym = HubCalculationService::summarizeSymmetry(cell_copy);
    slint::invoke_from_event_loop([this, alive, gen, sym] {
      if (!alive->load(std::memory_order_acquire) ||
          request_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
      cur.is_loading = false;
      if (!sym.has_value()) {
        cur.status_message = slint::SharedString("Symmetry failed: " + sym.error());
      } else {
        cur.symmetry_summary = slint::SharedString(sym.value());
        cur.status_message = slint::SharedString("Symmetry detected: " + sym.value());
      }
      window_.global<HubState>().set_status(cur);
    });
  });
}

void HubController::handleGenerateDeck() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    setStatusMessage("Load a structure first before generating an input deck.");
    return;
  }

  nfdchar_t *out_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&out_dir, nullptr);
  if (res != NFD_OKAY || out_dir == nullptr) {
    return;
  }
  const std::filesystem::path target_dir(out_dir);
  NFD_FreePath(out_dir);

  const auto &hub = window_.global<HubState>();
  HubDeckRequest req;
  req.code_index = hub.get_deck_code_index();
  req.preset_index = hub.get_deck_preset_index();
  req.seed_name = std::string(hub.get_deck_seed_name());
  req.cutoff_energy_ev = parseDoubleOr(std::string(hub.get_deck_cutoff_ev()), 500.0);
  req.kpoint_mp_spacing = parseDoubleOr(std::string(hub.get_deck_kspacing()), 0.04);
  req.temperature_k = parseDoubleOr(std::string(hub.get_deck_temp_k()), 300.0);

  const core::Cell cell_copy = traj->getFrames().front();
  auto status = hub.get_status();
  status.is_loading = true;
  status.status_message = slint::SharedString("Generating input deck...");
  hub.set_status(status);

  const auto alive = alive_;
  const std::uint64_t gen = request_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueTask([this, alive, gen, cell_copy, req, target_dir] {
    const auto gen_res = HubCalculationService::generateDeck(cell_copy, req, target_dir);
    slint::invoke_from_event_loop([this, alive, gen, gen_res] {
      if (!alive->load(std::memory_order_acquire) ||
          request_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
      cur.is_loading = false;
      if (!gen_res.has_value()) {
        cur.deck_status = slint::SharedString("Error");
        cur.status_message = slint::SharedString(gen_res.error());
      } else {
        cur.deck_status = slint::SharedString(gen_res.value());
        cur.status_message = slint::SharedString(gen_res.value());
      }
      window_.global<HubState>().set_status(cur);
    });
  });
}

void HubController::handleFitEos() {
  nfdchar_t *out_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&out_dir, nullptr);
  if (res != NFD_OKAY || out_dir == nullptr) {
    return;
  }
  const std::filesystem::path root_dir(out_dir);
  NFD_FreePath(out_dir);

  auto status = window_.global<HubState>().get_status();
  status.is_loading = true;
  status.status_message =
      slint::SharedString("Fitting EOS in " + root_dir.filename().string() + "...");
  window_.global<HubState>().set_status(status);

  const auto alive = alive_;
  const std::uint64_t gen = request_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueTask([this, alive, gen, root_dir] {
    const auto eos_res = HubCalculationService::fitEosDirectory(root_dir, 0);
    slint::invoke_from_event_loop([this, alive, gen, eos_res] {
      if (!alive->load(std::memory_order_acquire) ||
          request_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
      cur.is_loading = false;
      if (!eos_res.has_value()) {
        cur.status_message = slint::SharedString("EOS fit failed: " + eos_res.error());
      } else {
        cur.eos_summary = slint::SharedString(eos_res.value());
        cur.status_message = slint::SharedString("EOS: " + eos_res.value());
      }
      window_.global<HubState>().set_status(cur);
    });
  });
}

void HubController::handleComputeWorkFunction() {
  nfdchar_t *out_path = nullptr;
  constexpr std::array<nfdfilteritem_t, 2> FILTERS = {{
      {.name = "Volumetric Potential (LOCPOT / Cube)", .spec = "locpot,pot_fmt,cube,cub"},
      {.name = "All Files", .spec = "*"},
  }};
  const nfdresult_t res = NFD_OpenDialog(&out_path, FILTERS.data(),
                                         static_cast<nfdfiltersize_t>(FILTERS.size()), nullptr);
  if (res != NFD_OKAY || out_path == nullptr) {
    return;
  }
  const std::filesystem::path pot_path(out_path);
  NFD_FreePath(out_path);

  auto status = window_.global<HubState>().get_status();
  status.is_loading = true;
  status.status_message = slint::SharedString("Computing work function...");
  window_.global<HubState>().set_status(status);

  const auto alive = alive_;
  const std::uint64_t gen = request_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueTask([this, alive, gen, pot_path] {
    const auto wf_res = HubCalculationService::computeWorkFunction(pot_path, 2U);
    slint::invoke_from_event_loop([this, alive, gen, wf_res] {
      if (!alive->load(std::memory_order_acquire) ||
          request_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
      cur.is_loading = false;
      if (!wf_res.has_value()) {
        cur.status_message = slint::SharedString("Work function failed: " + wf_res.error());
      } else {
        cur.work_function_summary = slint::SharedString(wf_res.value());
        cur.status_message = slint::SharedString("Work function: " + wf_res.value());
      }
      window_.global<HubState>().set_status(cur);
    });
  });
}

void HubController::handleClear() {
  request_gen_.fetch_add(1U, std::memory_order_acq_rel);
  applySummaryToUi(HubProjectSummary{});
}

void HubController::applySummaryToUi(const HubProjectSummary &summary) {
  auto status = window_.global<HubState>().get_status();
  status.has_result = summary.has_result;
  status.is_loading = false;
  status.origin_label = slint::SharedString(summary.origin_label);
  status.source_path = slint::SharedString(summary.source_path);
  status.converged_label = slint::SharedString(summary.converged_label);
  status.total_energy_ev = slint::SharedString(summary.total_energy_ev);
  status.fermi_energy_ev = slint::SharedString(summary.fermi_energy_ev);
  status.band_gap_summary = slint::SharedString(summary.band_gap_summary);
  status.dos_summary = slint::SharedString(summary.dos_summary);
  status.fat_bands_summary = slint::SharedString(summary.fat_bands_summary);
  status.phonon_summary = slint::SharedString(summary.phonon_summary);
  status.dielectric_summary = slint::SharedString(summary.dielectric_summary);
  status.nmr_summary = slint::SharedString(summary.nmr_summary);
  status.thermo_summary = slint::SharedString(summary.thermo_summary);
  status.eos_summary = slint::SharedString(summary.eos_summary);
  status.work_function_summary = slint::SharedString(summary.work_function_summary);
  status.symmetry_summary = slint::SharedString("—");
  status.deck_status = slint::SharedString("Ready");
  status.status_message = slint::SharedString(summary.status_message);
  window_.global<HubState>().set_status(status);
}

void HubController::setStatusMessage(const std::string &message) {
  auto status = window_.global<HubState>().get_status();
  status.status_message = slint::SharedString(message);
  window_.global<HubState>().set_status(status);
}

} // namespace correlation::app
