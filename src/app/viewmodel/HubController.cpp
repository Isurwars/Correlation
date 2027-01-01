/**
 * @file HubController.cpp
 * @brief Implementation of the Slint MVVM Calculation Hub controller (Panel 8).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/HubController.hpp"
#include "AppWindow.h"
#include "builders/StructureBuilders.hpp"
#include "decks/HpcJobBatcher.hpp"
#include "utils/NumberParse.hpp"
#include "workflows/WorkflowGenerator.hpp"

#include <array>
#include <filesystem>
#include <format>
#include <fstream>
#include <nfd.h>
#include <slint.h>
#include <sstream>
#include <thread>

namespace correlation::app {

using correlation::utils::parseDoubleOr;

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
  hub.on_hub_new_workspace([this] { handleNewWorkspace(); });
  hub.on_hub_open_workspace([this] { handleOpenWorkspace(); });
  hub.on_hub_open_workflow_item([this](const slint::SharedString &wf_name) {
    handleOpenWorkflowItem(std::string(wf_name));
  });
  hub.on_hub_open_result_item([this](const slint::SharedString &res_name) {
    handleOpenResultItem(std::string(res_name));
  });
  hub.on_hub_open_calculation([this] { handleOpenCalculation(); });
  hub.on_hub_analyze_symmetry([this] { handleAnalyzeSymmetry(); });
  hub.on_hub_run_builder([this] { handleRunBuilder(); });
  hub.on_hub_quick_build([this](int quick_kind) { handleQuickBuild(quick_kind); });
  hub.on_hub_undo_edit([this] { handleUndoEdit(); });
  hub.on_hub_redo_edit([this] { handleRedoEdit(); });
  hub.on_hub_preview_deck([this] { handlePreviewDeck(); });
  hub.on_hub_select_deck_file([this](int idx) { handleSelectDeckFile(idx); });
  hub.on_hub_generate_deck([this] { handleGenerateDeck(); });
  hub.on_hub_flowchart_load_template([this](int tpl) { handleFlowchartLoadTemplate(tpl); });
  hub.on_hub_flowchart_add_stage([this](int kind) { handleFlowchartAddStage(kind); });
  hub.on_hub_flowchart_move_node(
      [this](int idx, float pos_x, float pos_y) { handleFlowchartMoveNode(idx, pos_x, pos_y); });
  hub.on_hub_flowchart_connect_nodes(
      [this](int src, int dst) { handleFlowchartConnectNodes(src, dst); });
  hub.on_hub_flowchart_generate([this] { handleFlowchartGenerate(); });
  hub.on_hub_flowchart_aggregate([this] { handleFlowchartAggregate(); });
  hub.on_hub_fit_eos([this] { handleFitEos(); });
  hub.on_hub_compute_work_function([this] { handleComputeWorkFunction(); });
  hub.on_hub_clear([this] { handleClear(); });

  active_dag_ = workflows::WorkflowDag::makeRelaxBandsDosTemplate(decks::DftCode::QuantumEspresso);
  syncFlowchartToUi();
}

void HubController::handleOpenCalculation() {
  nfdchar_t *out_path = nullptr;
  constexpr std::array<nfdfilteritem_t, 2> FILTERS = {{
      {.name = "CASTEP / VASP / QE / DMol3 / LAMMPS",
       .spec = "castep,bands,phonon,phonon_dos,geom,magres,den_fmt,xml,pwo,dat,freq,phdos,xsf,"
               "outmol,dos,band,grd,cube,cub,lammps,log,txt"},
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
  req.xc_index = hub.get_deck_xc_index();
  req.disp_index = hub.get_deck_disp_index();
  req.spin_polarized = hub.get_deck_spin_polarized();
  req.seed_name = std::string(hub.get_deck_seed_name());
  req.cutoff_energy_ev = parseDoubleOr(std::string(hub.get_deck_cutoff_ev()), 520.0);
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

void HubController::handleRunBuilder() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    window_.global<HubState>().set_builder_status("Load a structure first.");
    return;
  }
  if (!edit_stack_) {
    edit_stack_ = std::make_unique<builders::StructureEditStack>(traj->getFrames().front());
  }
  const auto &hub = window_.global<HubState>();
  const int kind = hub.get_builder_kind_index();
  const auto par_a = static_cast<int>(parseDoubleOr(std::string(hub.get_builder_param_a()), 1.0));
  const auto par_b = static_cast<int>(parseDoubleOr(std::string(hub.get_builder_param_b()), 1.0));
  const auto par_c = static_cast<int>(parseDoubleOr(std::string(hub.get_builder_param_c()), 1.0));

  std::expected<core::Cell, std::string> built;
  std::string label;
  if (kind == 0) {
    label = std::format("Supercell {}x{}x{}", std::max(1, par_a), std::max(1, par_b),
                        std::max(1, par_c));
    built = builders::SupercellBuilder::build(
        edit_stack_->currentCell(),
        {{{std::max(1, par_a), 0, 0}, {0, std::max(1, par_b), 0}, {0, 0, std::max(1, par_c)}}});
  } else if (kind == 1) {
    label = std::format("Slab ({}{}{})", par_a, par_b, par_c);
    builders::SlabSpec spec{};
    spec.miller = {par_a, par_b, par_c};
    built = builders::SlabBuilder::build(edit_stack_->currentCell(), spec);
  } else {
    label = std::format("Vacancy #{}", std::max(0, par_a));
    built = builders::DefectBuilder::createVacancy(edit_stack_->currentCell(),
                                                   static_cast<std::size_t>(std::max(0, par_a)));
  }

  if (!built) {
    hub.set_builder_status(slint::SharedString("Build failed: " + built.error()));
    return;
  }
  edit_stack_->applyCellSnapshot(label, std::move(*built));
  hub.set_builder_status(slint::SharedString(
      std::format("{} ({} atoms)", label, edit_stack_->currentCell().atomCount())));
  notifyCellUpdated();
}

void HubController::handleQuickBuild(int quick_kind) {
  const auto &hub = window_.global<HubState>();
  hub.set_builder_kind_index(quick_kind);
  if (quick_kind == 0) {
    hub.set_builder_param_a("2");
    hub.set_builder_param_b("2");
    hub.set_builder_param_c("2");
  } else if (quick_kind == 1) {
    hub.set_builder_param_a("0");
    hub.set_builder_param_b("0");
    hub.set_builder_param_c("1");
  } else {
    hub.set_builder_param_a("0");
  }
  handleRunBuilder();
}

void HubController::handleUndoEdit() {
  const auto &hub = window_.global<HubState>();
  if (!edit_stack_ || !edit_stack_->undo()) {
    hub.set_builder_status("Nothing to undo.");
    return;
  }
  hub.set_builder_status(
      slint::SharedString(std::format("Undone ({} atoms)", edit_stack_->currentCell().atomCount())));
  notifyCellUpdated();
}

void HubController::handleRedoEdit() {
  const auto &hub = window_.global<HubState>();
  if (!edit_stack_ || !edit_stack_->redo()) {
    hub.set_builder_status("Nothing to redo.");
    return;
  }
  hub.set_builder_status(
      slint::SharedString(std::format("Redone ({} atoms)", edit_stack_->currentCell().atomCount())));
  notifyCellUpdated();
}

void HubController::notifyCellUpdated() {
  if (edit_stack_ && on_cell_modified_) {
    on_cell_modified_(edit_stack_->currentCell());
  }
}

void HubController::handlePreviewDeck() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    window_.global<HubState>().set_deck_preflight_summary("Load a structure first.");
    window_.global<HubState>().set_deck_preflight_has_error(true);
    return;
  }
  const auto &hub = window_.global<HubState>();
  HubDeckRequest req;
  req.code_index = hub.get_deck_code_index();
  req.preset_index = hub.get_deck_preset_index();
  req.xc_index = hub.get_deck_xc_index();
  req.disp_index = hub.get_deck_disp_index();
  req.spin_polarized = hub.get_deck_spin_polarized();
  req.seed_name = std::string(hub.get_deck_seed_name());
  req.cutoff_energy_ev = parseDoubleOr(std::string(hub.get_deck_cutoff_ev()), 520.0);
  req.kpoint_mp_spacing = parseDoubleOr(std::string(hub.get_deck_kspacing()), 0.04);
  req.temperature_k = parseDoubleOr(std::string(hub.get_deck_temp_k()), 300.0);

  const auto prev = HubCalculationService::previewDeck(traj->getFrames().front(), req);
  if (!prev) {
    hub.set_deck_preflight_summary(slint::SharedString("Error: " + prev.error()));
    hub.set_deck_preflight_has_error(true);
    hub.set_deck_preview_text("");
    return;
  }
  hub.set_deck_preflight_summary(slint::SharedString(prev->preflight_summary));
  hub.set_deck_preflight_has_error(prev->has_error);
  hub.set_deck_preview_text(slint::SharedString(prev->preview_text));

  cached_deck_files_.clear();
  std::vector<slint::SharedString> fnames;
  for (const auto &[fname, content] : prev->files) {
    cached_deck_files_.emplace_back(fname, content);
    fnames.emplace_back(fname);
  }
  hub.set_deck_file_names(std::make_shared<slint::VectorModel<slint::SharedString>>(std::move(fnames)));
  hub.set_deck_active_file_index(0);
  if (!cached_deck_files_.empty()) {
    hub.set_deck_active_file_content(slint::SharedString(cached_deck_files_.front().second));
  }
}

void HubController::handleSelectDeckFile(int file_index) {
  if (file_index < 0 || static_cast<std::size_t>(file_index) >= cached_deck_files_.size()) {
    return;
  }
  window_.global<HubState>().set_deck_active_file_content(
      slint::SharedString(cached_deck_files_[static_cast<std::size_t>(file_index)].second));
}

void HubController::handleFlowchartLoadTemplate(int /*template_index*/) {
  const int code_idx = window_.global<HubState>().get_deck_code_index();
  auto code = decks::DftCode::QuantumEspresso;
  if (code_idx == 0) {
    code = decks::DftCode::CASTEP;
  } else if (code_idx == 2) {
    code = decks::DftCode::VASP;
  } else if (code_idx == 4) {
    code = decks::DftCode::DMol3;
  }
  active_dag_ = workflows::WorkflowDag::makeRelaxBandsDosTemplate(code);
  syncFlowchartToUi();
  window_.global<HubState>().set_flowchart_status(
      slint::SharedString(std::format("Loaded 4-stage {} template.", decks::toString(code))));
}

void HubController::handleFlowchartAddStage(int task_index) {
  auto task = decks::DftTaskType::SinglePoint;
  auto kind = workflows::WorkflowNodeKind::SinglePoint;
  std::string label = "Static SCF";
  std::string prefix = "scf";
  if (task_index == 1) {
    task = decks::DftTaskType::Relax;
    kind = workflows::WorkflowNodeKind::Relax;
    label = "Geometry Relax";
    prefix = "relax";
  } else if (task_index == 2) {
    task = decks::DftTaskType::BandStructure;
    kind = workflows::WorkflowNodeKind::Bands;
    label = "Band Structure";
    prefix = "bands";
  } else if (task_index == 3) {
    task = decks::DftTaskType::Dos;
    kind = workflows::WorkflowNodeKind::Dos;
    label = "Density of States";
    prefix = "dos";
  } else if (task_index == 4) {
    task = decks::DftTaskType::Phonon;
    kind = workflows::WorkflowNodeKind::Phonon;
    label = "Phonon";
    prefix = "phonon";
  }

  workflows::WorkflowNode node{};
  node.id = std::format("{}_{}", prefix, active_dag_.nodes.size() + 1U);
  node.label = label;
  node.kind = kind;
  node.spec.code = active_dag_.nodes.empty() ? decks::DftCode::QuantumEspresso
                                             : active_dag_.nodes.front().spec.code;
  node.spec.task = task;
  node.spec.seed_name = node.id;
  const std::size_t col = active_dag_.nodes.size() % 3U;
  const std::size_t row = active_dag_.nodes.size() / 3U;
  node.canvas_x = static_cast<float>(40U + (col * 220U));
  node.canvas_y = static_cast<float>(40U + (row * 110U));
  if (!active_dag_.nodes.empty()) {
    active_dag_.edges.push_back(workflows::WorkflowEdge{
        .from_id = active_dag_.nodes.back().id, .to_id = node.id, .port = "structure"});
  }
  active_dag_.nodes.push_back(std::move(node));
  syncFlowchartToUi();
  window_.global<HubState>().set_flowchart_status(
      slint::SharedString(std::format("Added {} stage to DAG.", label)));
}

void HubController::handleFlowchartMoveNode(int index, float pos_x, float pos_y) {
  if (index < 0 || static_cast<std::size_t>(index) >= active_dag_.nodes.size()) {
    return;
  }
  active_dag_.nodes[static_cast<std::size_t>(index)].canvas_x = pos_x;
  active_dag_.nodes[static_cast<std::size_t>(index)].canvas_y = pos_y;
  syncFlowchartToUi();
}

void HubController::handleFlowchartGenerate() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    window_.global<HubState>().set_flowchart_status("Load a structure first.");
    return;
  }
  nfdchar_t *out_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&out_dir, nullptr);
  if (res != NFD_OKAY || out_dir == nullptr) {
    return;
  }
  const std::filesystem::path target_dir(out_dir);
  NFD_FreePath(out_dir);

  const int sched_idx = window_.global<HubState>().get_flowchart_scheduler_index();
  decks::HpcJobSpec hpc{};
  if (sched_idx == 1) {
    hpc.scheduler = decks::HpcScheduler::PBS;
  } else if (sched_idx == 2) {
    hpc.scheduler = decks::HpcScheduler::SGE;
  }
  const core::Cell cell_copy = traj->getFrames().front();
  const auto dag_copy = active_dag_;
  const auto alive = alive_;
  enqueueTask([cell_copy, this, alive, dag_copy, target_dir, hpc] {
    const auto gen = workflows::WorkflowGenerator::generateToDirectory(cell_copy, dag_copy,
                                                                       target_dir, hpc);
    slint::invoke_from_event_loop([this, alive, gen] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      if (!gen) {
        window_.global<HubState>().set_flowchart_status(slint::SharedString("Error: " + gen.error()));
        return;
      }
      window_.global<HubState>().set_flowchart_status(slint::SharedString(
          std::format("Exported {} stages + submit_all.sh", gen->stage_dirs.size())));
    });
  });
}

void HubController::handleFlowchartAggregate() {
  nfdchar_t *in_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&in_dir, nullptr);
  if (res != NFD_OKAY || in_dir == nullptr) {
    return;
  }
  const std::filesystem::path target_dir(in_dir);
  NFD_FreePath(in_dir);

  const auto alive = alive_;
  enqueueTask([this, alive, target_dir] {
    const auto agg = workflows::WorkflowGenerator::aggregateDirectory(target_dir);
    slint::invoke_from_event_loop([this, alive, agg] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      if (!agg) {
        window_.global<HubState>().set_flowchart_status(slint::SharedString("Error: " + agg.error()));
        return;
      }
      std::size_t done_count = 0U;
      for (const auto &stage : *agg) {
        if (stage.completed) {
          ++done_count;
        }
      }
      window_.global<HubState>().set_flowchart_status(
          slint::SharedString(std::format("Scanned: {}/{} stages completed", done_count, agg->size())));
    });
  });
}

void HubController::handleFlowchartConnectNodes(int src_index, int dst_index) {
  if (src_index < 0 || dst_index < 0 || src_index == dst_index ||
      static_cast<std::size_t>(src_index) >= active_dag_.nodes.size() ||
      static_cast<std::size_t>(dst_index) >= active_dag_.nodes.size()) {
    return;
  }
  const std::string &src_id = active_dag_.nodes[static_cast<std::size_t>(src_index)].id;
  const std::string &dst_id = active_dag_.nodes[static_cast<std::size_t>(dst_index)].id;
  active_dag_.edges.push_back(
      workflows::WorkflowEdge{.from_id = src_id, .to_id = dst_id, .port = "data"});
  if (!active_dag_.topologicalOrder().has_value()) {
    active_dag_.edges.pop_back();
    window_.global<HubState>().set_flowchart_status("Connection rejected: would create a cycle.");
    return;
  }
  syncFlowchartToUi();
  window_.global<HubState>().set_flowchart_status(
      slint::SharedString(std::format("Connected {} -> {}", src_id, dst_id)));
}

void HubController::handleNewWorkspace() {
  nfdchar_t *out_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&out_dir, nullptr);
  if (res != NFD_OKAY || out_dir == nullptr) {
    return;
  }
  const std::filesystem::path dir(out_dir);
  NFD_FreePath(out_dir);
  const auto created = workspace::WorkspaceManager::create(dir, dir.filename().string());
  if (!created) {
    setStatusMessage("Workspace error: " + created.error());
    return;
  }
  workspace_root_ = dir;
  workspace_manifest_ = *created;
  syncWorkspaceToUi();
}

void HubController::handleOpenWorkspace() {
  nfdchar_t *out_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&out_dir, nullptr);
  if (res != NFD_OKAY || out_dir == nullptr) {
    return;
  }
  const std::filesystem::path dir(out_dir);
  NFD_FreePath(out_dir);
  const auto opened = workspace::WorkspaceManager::open(dir);
  if (!opened) {
    setStatusMessage("Workspace error: " + opened.error());
    return;
  }
  workspace_root_ = dir;
  workspace_manifest_ = *opened;
  syncWorkspaceToUi();
}

void HubController::handleOpenWorkflowItem(const std::string &workflow_name) {
  if (workspace_root_.empty()) {
    return;
  }
  const auto wf_file = workspace_root_ / "workflows" / workflow_name / "workflow.json";
  std::ifstream input(wf_file);
  if (!input.is_open()) {
    return;
  }
  std::ostringstream buf;
  buf << input.rdbuf();
  if (const auto parsed = workflows::WorkflowDag::fromJson(buf.str())) {
    active_dag_ = *parsed;
    syncFlowchartToUi();
  }
}

void HubController::handleOpenResultItem(const std::string &result_name) {
  if (workspace_root_.empty()) {
    return;
  }
  const auto target = workspace_root_ / "results" / result_name;
  const auto summary = HubCalculationService::loadAndSummarize(target);
  if (summary) {
    applySummaryToUi(*summary);
  }
}

void HubController::syncWorkspaceToUi() {
  const auto &hub = window_.global<HubState>();
  hub.set_workspace_name(slint::SharedString(workspace_manifest_.project_name));
  hub.set_workspace_root(slint::SharedString(workspace_root_.string()));
  auto to_model = [](const std::vector<std::string> &vec) {
    std::vector<slint::SharedString> items;
    items.reserve(vec.size());
    for (const auto &str : vec) {
      items.emplace_back(str);
    }
    return std::make_shared<slint::VectorModel<slint::SharedString>>(std::move(items));
  };
  hub.set_workspace_structures(to_model(workspace_manifest_.structures));
  hub.set_workspace_workflows(to_model(workspace_manifest_.workflows));
  hub.set_workspace_results(to_model(workspace_manifest_.results));
  hub.set_workspace_pipelines(to_model(workspace_manifest_.pipelines));
}

void HubController::syncFlowchartToUi() {
  std::vector<FlowchartNodeItem> items;
  items.reserve(active_dag_.nodes.size());
  for (std::size_t idx = 0U; idx < active_dag_.nodes.size(); ++idx) {
    const auto &node = active_dag_.nodes[idx];
    FlowchartNodeItem item{};
    item.id = slint::SharedString(node.id);
    item.label = slint::SharedString(node.label);
    item.code = slint::SharedString(decks::toString(node.spec.code));
    item.task = slint::SharedString(decks::toString(node.spec.task));
    item.pos_x = (node.canvas_x > 0.0F) ? node.canvas_x : static_cast<float>(30U + (idx * 210U));
    item.pos_y = (node.canvas_y > 0.0F) ? node.canvas_y : 120.0F;
    item.status_tag = slint::SharedString("Ready");
    items.push_back(std::move(item));
  }

  std::vector<FlowchartEdgeItem> edge_items;
  edge_items.reserve(active_dag_.edges.size());
  for (const auto &edge : active_dag_.edges) {
    const auto *src_node = active_dag_.findNode(edge.from_id);
    const auto *dst_node = active_dag_.findNode(edge.to_id);
    if (src_node != nullptr && dst_node != nullptr) {
      FlowchartEdgeItem e_item{};
      e_item.from_x = src_node->canvas_x + 172.0F;
      e_item.from_y = src_node->canvas_y + 38.0F;
      e_item.to_x = dst_node->canvas_x;
      e_item.to_y = dst_node->canvas_y + 38.0F;
      e_item.port = slint::SharedString(edge.port);
      edge_items.push_back(std::move(e_item));
    }
  }
  const auto &hub = window_.global<HubState>();
  hub.set_flowchart_nodes(
      std::make_shared<slint::VectorModel<FlowchartNodeItem>>(std::move(items)));
  hub.set_flowchart_edges(
      std::make_shared<slint::VectorModel<FlowchartEdgeItem>>(std::move(edge_items)));
}

void HubController::setStatusMessage(const std::string &message) {
  auto status = window_.global<HubState>().get_status();
  status.status_message = slint::SharedString(message);
  window_.global<HubState>().set_status(status);
}

} // namespace correlation::app
