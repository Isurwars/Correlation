/**
 * @file HubController.cpp
 * @brief Implementation of the Slint MVVM Calculation Hub controller (Panel 8).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/HubController.hpp"
#include "AppWindow.h"

#include <array>
#include <charconv>
#include <filesystem>
#include <nfd.h>

namespace correlation::app {

namespace {

[[nodiscard]] double parseDoubleOr(std::string_view text, double fallback) noexcept {
  double val = fallback;
  const auto [ptr, err] = std::from_chars(text.data(), text.data() + text.size(), val);
  return (err == std::errc{} && ptr != text.data()) ? val : fallback;
}

} // namespace

HubController::HubController(::AppWindow &window, TrajectoryLoader &loader)
    : window_(window), loader_(loader), alive_(std::make_shared<std::atomic<bool>>(true)) {}

HubController::~HubController() { alive_->store(false, std::memory_order_release); }

void HubController::registerCallbacks() {
  const auto &hub = window_.global<HubState>();
  hub.on_hub_open_calculation([this] { handleOpenCalculation(); });
  hub.on_hub_analyze_symmetry([this] { handleAnalyzeSymmetry(); });
  hub.on_hub_generate_deck([this] { handleGenerateDeck(); });
  hub.on_hub_clear([this] { handleClear(); });
}

void HubController::handleOpenCalculation() {
  nfdchar_t *out_path = nullptr;
  constexpr std::array<nfdfilteritem_t, 2> FILTERS = {{
      {.name = "CASTEP / LAMMPS Outputs",
       .spec = "castep,bands,phonon,phonon_dos,den_fmt,lammps,log,txt"},
      {.name = "All Files", .spec = "*"},
  }};
  const nfdresult_t res =
      NFD_OpenDialog(&out_path, FILTERS.data(), static_cast<nfdfiltersize_t>(FILTERS.size()),
                     nullptr);
  if (res != NFD_OKAY || out_path == nullptr) {
    return;
  }
  const std::filesystem::path selected(out_path);
  NFD_FreePath(out_path);

  const auto summary = HubCalculationService::loadAndSummarize(selected);
  if (!summary.has_value()) {
    setStatusMessage("Parse failed: " + summary.error());
    return;
  }
  applySummaryToUi(summary.value());
}

void HubController::handleAnalyzeSymmetry() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    setStatusMessage("Load a structure first to run symmetry analysis.");
    return;
  }
  const auto sym = HubCalculationService::summarizeSymmetry(traj->getFrames().front());
  auto status = window_.global<HubState>().get_status();
  if (!sym.has_value()) {
    status.status_message = slint::SharedString("Symmetry failed: " + sym.error());
  } else {
    status.symmetry_summary = slint::SharedString(sym.value());
    status.status_message = slint::SharedString("Symmetry detected: " + sym.value());
  }
  window_.global<HubState>().set_status(status);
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

  const auto gen_res =
      HubCalculationService::generateDeck(traj->getFrames().front(), req, target_dir);
  auto status = hub.get_status();
  if (!gen_res.has_value()) {
    status.deck_status = slint::SharedString("Error");
    status.status_message = slint::SharedString(gen_res.error());
  } else {
    status.deck_status = slint::SharedString(gen_res.value());
    status.status_message = slint::SharedString(gen_res.value());
  }
  hub.set_status(status);
}

void HubController::handleClear() { applySummaryToUi(HubProjectSummary{}); }

void HubController::applySummaryToUi(const HubProjectSummary &summary) {
  auto status = window_.global<HubState>().get_status();
  status.has_result = summary.has_result;
  status.origin_label = slint::SharedString(summary.origin_label);
  status.source_path = slint::SharedString(summary.source_path);
  status.converged_label = slint::SharedString(summary.converged_label);
  status.total_energy_ev = slint::SharedString(summary.total_energy_ev);
  status.fermi_energy_ev = slint::SharedString(summary.fermi_energy_ev);
  status.band_gap_summary = slint::SharedString(summary.band_gap_summary);
  status.phonon_summary = slint::SharedString(summary.phonon_summary);
  status.thermo_summary = slint::SharedString(summary.thermo_summary);
  status.status_message = slint::SharedString(summary.status_message);
  window_.global<HubState>().set_status(status);
}

void HubController::setStatusMessage(const std::string &message) {
  auto status = window_.global<HubState>().get_status();
  status.status_message = slint::SharedString(message);
  window_.global<HubState>().set_status(status);
}

} // namespace correlation::app
