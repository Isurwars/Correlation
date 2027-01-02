/**
 * @file HubController.cpp
 * @brief Implementation of the Slint MVVM Unified Workbench Calculation Hub controller.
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

#include <algorithm>
#include <array>
#include <filesystem>
#include <format>
#include <fstream>
#include <nfd.h>
#include <slint.h>
#include <sstream>
#include <string_view>

namespace correlation::app {

using correlation::utils::parseDoubleOr;

namespace {

[[nodiscard]] decks::DftCode dftCodeFromIndex(int code_idx) noexcept {
  if (code_idx == 0) {
    return decks::DftCode::CASTEP;
  }
  if (code_idx == 2) {
    return decks::DftCode::VASP;
  }
  if (code_idx == 4) {
    return decks::DftCode::DMol3;
  }
  return decks::DftCode::QuantumEspresso;
}

[[nodiscard]] int indexFromDftCode(decks::DftCode code) noexcept {
  if (code == decks::DftCode::CASTEP) {
    return 0;
  }
  if (code == decks::DftCode::VASP) {
    return 2;
  }
  if (code == decks::DftCode::DMol3) {
    return 4;
  }
  return 3;
}

[[nodiscard]] decks::DftTaskType taskTypeFromIndex(int task_idx) noexcept {
  if (task_idx == 1) {
    return decks::DftTaskType::Relax;
  }
  if (task_idx == 2) {
    return decks::DftTaskType::BandStructure;
  }
  if (task_idx == 3) {
    return decks::DftTaskType::Dos;
  }
  if (task_idx == 4) {
    return decks::DftTaskType::Phonon;
  }
  return decks::DftTaskType::SinglePoint;
}

[[nodiscard]] int indexFromTaskType(decks::DftTaskType task) noexcept {
  if (task == decks::DftTaskType::Relax) {
    return 1;
  }
  if (task == decks::DftTaskType::BandStructure) {
    return 2;
  }
  if (task == decks::DftTaskType::Dos) {
    return 3;
  }
  if (task == decks::DftTaskType::Phonon) {
    return 4;
  }
  return 0;
}

[[nodiscard]] workflows::WorkflowNodeKind nodeKindFromTaskIndex(int task_idx) noexcept {
  if (task_idx == 1) {
    return workflows::WorkflowNodeKind::Relax;
  }
  if (task_idx == 2) {
    return workflows::WorkflowNodeKind::Bands;
  }
  if (task_idx == 3) {
    return workflows::WorkflowNodeKind::Dos;
  }
  if (task_idx == 4) {
    return workflows::WorkflowNodeKind::Phonon;
  }
  return workflows::WorkflowNodeKind::SinglePoint;
}

[[nodiscard]] int preflightStateFromSummary(bool has_error, std::string_view summary) noexcept {
  if (has_error) {
    return 3;
  }
  if (summary.contains("warn") || summary.contains("Warn") || summary.contains("WARN")) {
    return 2;
  }
  return 1;
}

[[nodiscard]] HubDeckRequest readDeckRequestFromUi(const ::AppWindow &window) {
  const auto &hub = window.global<HubState>();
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
  req.dmol_basis = std::string(hub.get_deck_dmol_basis());
  return req;
}

[[nodiscard]] std::expected<std::string, std::string>
writeCachedDeckFiles(const std::vector<std::pair<std::string, std::string>> &files,
                     const std::filesystem::path &target_dir) {
  std::error_code err_code;
  std::filesystem::create_directories(target_dir, err_code);
  if (err_code) {
    return std::unexpected("Failed to create output directory: " + err_code.message());
  }
  for (const auto &[fname, content] : files) {
    std::ofstream out(target_dir / fname, std::ios::binary | std::ios::trunc);
    if (!out.is_open()) {
      return std::unexpected("Failed to write deck file: " + fname);
    }
    out << content;
  }
  return std::format("Wrote {} edited deck file(s) to {}", files.size(),
                     target_dir.filename().string());
}

[[nodiscard]] FlowchartNodeItem buildNodeItem(const workflows::WorkflowNode &node,
                                              std::size_t idx) {
  FlowchartNodeItem item{};
  item.id = slint::SharedString(node.id);
  item.label = slint::SharedString(node.label);
  item.code = slint::SharedString(decks::toString(node.spec.code));
  item.task = slint::SharedString(decks::toString(node.spec.task));
  item.pos_x = (node.canvas_x > 0.0F) ? node.canvas_x : static_cast<float>(30U + (idx * 210U));
  item.pos_y = (node.canvas_y > 0.0F) ? node.canvas_y : 120.0F;
  item.status_tag = slint::SharedString("Ready");
  item.preflight_state = 1;
  return item;
}

[[nodiscard]] SelectedNodeProps buildSelectedProps(const workflows::WorkflowNode &node,
                                                   int node_idx) {
  SelectedNodeProps props{};
  props.valid = true;
  props.node_index = node_idx;
  props.id = slint::SharedString(node.id);
  props.label = slint::SharedString(node.label);
  props.code_index = indexFromDftCode(node.spec.code);
  props.task_index = indexFromTaskType(node.spec.task);
  props.cutoff_ev = slint::SharedString(std::format("{:.1f}", node.spec.cutoff_energy_ev));
  props.kspacing = slint::SharedString(std::format("{:.3f}", node.spec.kpoint_spacing_inv_a));
  return props;
}

[[nodiscard]] int findNodeIndexById(const workflows::WorkflowDag &dag,
                                    std::string_view node_id) noexcept {
  for (std::size_t idx = 0U; idx < dag.nodes.size(); ++idx) {
    if (dag.nodes[idx].id == node_id) {
      return static_cast<int>(idx);
    }
  }
  return -1;
}

} // namespace

struct HubController::UiModels {
  std::shared_ptr<slint::VectorModel<FlowchartNodeItem>> nodes =
      std::make_shared<slint::VectorModel<FlowchartNodeItem>>();
  std::shared_ptr<slint::VectorModel<FlowchartEdgeItem>> edges =
      std::make_shared<slint::VectorModel<FlowchartEdgeItem>>();
};

HubController::HubController(::AppWindow &window, TrajectoryLoader &loader)
    : window_(window), loader_(loader), ui_models_(std::make_unique<UiModels>()),
      alive_(std::make_shared<std::atomic<bool>>(true)) {
  fast_lane_.thread = std::jthread([this] { workerLoop(fast_lane_); });
  heavy_lane_.thread = std::jthread([this] { workerLoop(heavy_lane_); });
}

HubController::~HubController() {
  alive_->store(false, std::memory_order_release);
  const auto stop_lane = [](WorkerLane &lane) {
    {
      const std::scoped_lock lock(lane.mutex);
      lane.stop = true;
      lane.tasks.clear();
    }
    lane.cv.notify_one();
  };
  stop_lane(fast_lane_);
  stop_lane(heavy_lane_);
}

void HubController::workerLoop(WorkerLane &lane) {
  while (true) {
    std::function<void()> task;
    {
      std::unique_lock lock(lane.mutex);
      lane.cv.wait(lock, [&lane] { return lane.stop || !lane.tasks.empty(); });
      if (lane.stop) {
        return;
      }
      task = std::move(lane.tasks.front());
      lane.tasks.pop_front();
    }
    if (task) {
      task();
    }
  }
}

void HubController::enqueueLane(WorkerLane &lane, std::function<void()> task) {
  {
    const std::scoped_lock lock(lane.mutex);
    lane.tasks.push_back(std::move(task));
  }
  lane.cv.notify_one();
}

void HubController::beginJob(const std::string &message) {
  active_jobs_.fetch_add(1, std::memory_order_acq_rel);
  auto status = window_.global<HubState>().get_status();
  status.is_loading = true;
  status.status_message = slint::SharedString(message);
  window_.global<HubState>().set_status(status);
}

void HubController::endJob() {
  const int remaining = std::max(0, active_jobs_.fetch_sub(1, std::memory_order_acq_rel) - 1);
  auto status = window_.global<HubState>().get_status();
  status.is_loading = (remaining > 0);
  window_.global<HubState>().set_status(status);
}

void HubController::resetEditStack() {
  edit_stack_.reset();
  syncBuilderUndoRedo();
}

void HubController::syncBuilderUndoRedo() {
  const auto &hub = window_.global<HubState>();
  hub.set_builder_can_undo(edit_stack_ ? edit_stack_->canUndo() : false);
  hub.set_builder_can_redo(edit_stack_ ? edit_stack_->canRedo() : false);
}

void HubController::registerCallbacks() {
  const auto &hub = window_.global<HubState>();
  hub.set_flowchart_nodes(ui_models_->nodes);
  hub.set_flowchart_edges(ui_models_->edges);

  hub.on_hub_new_workspace([this] { handleNewWorkspace(); });
  hub.on_hub_open_workspace([this] { handleOpenWorkspace(); });
  hub.on_hub_open_structure_item([this](const slint::SharedString &struct_name) {
    handleOpenStructureItem(std::string(struct_name));
  });
  hub.on_hub_open_workflow_item([this](const slint::SharedString &wf_name) {
    handleOpenWorkflowItem(std::string(wf_name));
  });
  hub.on_hub_open_result_item([this](const slint::SharedString &res_name) {
    handleOpenResultItem(std::string(res_name));
  });
  hub.on_hub_open_calculation([this] { handleOpenCalculation(); });
  hub.on_hub_promote_result_structure([this] { handlePromoteResultStructure(); });
  hub.on_hub_analyze_symmetry([this] { handleAnalyzeSymmetry(); });
  hub.on_hub_run_builder([this] { handleRunBuilder(); });
  hub.on_hub_quick_build([this](int quick_kind) { handleQuickBuild(quick_kind); });
  hub.on_hub_undo_edit([this] { handleUndoEdit(); });
  hub.on_hub_redo_edit([this] { handleRedoEdit(); });
  hub.on_hub_preview_deck([this] { handlePreviewDeck(); });
  hub.on_hub_deck_buffer_dirty([this] { handleDeckBufferDirty(); });
  hub.on_hub_flush_deck_buffer([this] { handleFlushDeckBuffer(); });
  hub.on_hub_reset_deck_edits([this] { handleResetDeckEdits(); });
  hub.on_hub_select_deck_file([this](int idx) { handleSelectDeckFile(idx); });
  hub.on_hub_generate_deck([this] { handleGenerateDeck(); });
  hub.on_hub_flowchart_load_template([this](int tpl) { handleFlowchartLoadTemplate(tpl); });
  hub.on_hub_flowchart_add_stage([this](int kind) { handleFlowchartAddStage(kind); });
  hub.on_hub_flowchart_commit_node_pos([this](int idx, float pos_x, float pos_y) {
    handleFlowchartCommitNodePos(idx, pos_x, pos_y);
  });
  hub.on_hub_flowchart_select_node([this](int idx) { handleFlowchartSelectNode(idx); });
  hub.on_hub_flowchart_update_node_props(
      [this](int idx, const SelectedNodeProps &props) { handleFlowchartUpdateNodeProps(idx, props); });
  hub.on_hub_flowchart_delete_node([this](int idx) { handleFlowchartDeleteNode(idx); });
  hub.on_hub_flowchart_disconnect_edge(
      [this](int edge_idx) { handleFlowchartDisconnectEdge(edge_idx); });
  hub.on_hub_flowchart_duplicate_node([this](int idx) { handleFlowchartDuplicateNode(idx); });
  hub.on_hub_flowchart_connect_nodes(
      [this](int src, int dst) { handleFlowchartConnectNodes(src, dst); });
  hub.on_hub_flowchart_generate([this] { handleFlowchartGenerate(); });
  hub.on_hub_flowchart_aggregate([this] { handleFlowchartAggregate(); });
  hub.on_hub_fit_eos([this] { handleFitEos(); });
  hub.on_hub_compute_work_function([this] { handleComputeWorkFunction(); });
  hub.on_hub_clear([this] { handleClear(); });

  active_dag_ = workflows::WorkflowDag::makeRelaxBandsDosTemplate(decks::DftCode::QuantumEspresso);
  syncFlowchartToUi();
  syncBuilderUndoRedo();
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

  beginJob("Parsing " + selected.filename().string() + "...");
  const auto alive = alive_;
  const std::uint64_t gen = parse_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueLane(heavy_lane_, [this, alive, gen, selected] {
    const auto loaded = HubCalculationService::loadFullResult(selected);
    slint::invoke_from_event_loop([this, alive, gen, loaded] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
      if (parse_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      if (!loaded.has_value()) {
        setStatusMessage("Parse failed: " + loaded.error());
        return;
      }
      last_result_ = loaded->result;
      applySummaryToUi(loaded->summary);
      if (on_result_loaded_ && last_result_) {
        on_result_loaded_(*last_result_);
      }
    });
  });
}

void HubController::handlePromoteResultStructure() {
  if (!last_result_ || !last_result_->trajectory.has_value() ||
      last_result_->trajectory->getFrames().empty()) {
    setStatusMessage("Active DFT result has no structure geometry to promote.");
    return;
  }
  const core::Cell &final_cell = last_result_->trajectory->getFrames().back();
  edit_stack_ = std::make_unique<builders::StructureEditStack>(final_cell);
  syncBuilderUndoRedo();
  notifyCellUpdated();
  window_.global<HubState>().set_workbench_mode(0);
  window_.set_preview_active_tab(1);
  window_.invoke_show_toast(
      slint::SharedString(
          std::format("Promoted DFT structure ({} atoms) to Pre-Process", final_cell.atomCount())),
      1);
}

void HubController::handleAnalyzeSymmetry() {
  const auto *traj = loader_.trajectory();
  if (traj == nullptr || traj->getFrames().empty()) {
    setStatusMessage("Load a structure first to run symmetry analysis.");
    return;
  }
  const core::Cell cell_copy = traj->getFrames().front();
  beginJob("Analyzing crystallographic symmetry...");

  const auto alive = alive_;
  const std::uint64_t gen = sym_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueLane(fast_lane_, [cell_copy, this, alive, gen] {
    const auto sym = HubCalculationService::summarizeSymmetry(cell_copy);
    slint::invoke_from_event_loop([this, alive, gen, sym] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
      if (sym_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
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
  handleFlushDeckBuffer();

  nfdchar_t *out_dir = nullptr;
  const nfdresult_t res = NFD_PickFolder(&out_dir, nullptr);
  if (res != NFD_OKAY || out_dir == nullptr) {
    return;
  }
  const std::filesystem::path target_dir(out_dir);
  NFD_FreePath(out_dir);

  const bool use_edited_files = deck_buffer_dirty_ && !cached_deck_files_.empty();
  const auto files_copy = cached_deck_files_;
  const HubDeckRequest req = readDeckRequestFromUi(window_);
  const core::Cell cell_copy = traj->getFrames().front();
  beginJob("Writing input deck...");

  const auto alive = alive_;
  const std::uint64_t gen = deck_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueLane(fast_lane_, [cell_copy, this, alive, gen, use_edited_files, files_copy, req,
                           target_dir] {
    const auto gen_res =
        use_edited_files ? writeCachedDeckFiles(files_copy, target_dir)
                         : HubCalculationService::generateDeck(cell_copy, req, target_dir);
    slint::invoke_from_event_loop([this, alive, gen, gen_res] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
      if (deck_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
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

  beginJob("Fitting EOS in " + root_dir.filename().string() + "...");
  const auto alive = alive_;
  const std::uint64_t gen = eos_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueLane(heavy_lane_, [this, alive, gen, root_dir] {
    const auto eos_res = HubCalculationService::fitEosDirectory(root_dir, 0);
    slint::invoke_from_event_loop([this, alive, gen, eos_res] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
      if (eos_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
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

  beginJob("Computing work function...");
  const auto alive = alive_;
  const std::uint64_t gen = wf_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueLane(heavy_lane_, [this, alive, gen, pot_path] {
    const auto wf_res = HubCalculationService::computeWorkFunction(pot_path, 2U);
    slint::invoke_from_event_loop([this, alive, gen, wf_res] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
      if (wf_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      auto cur = window_.global<HubState>().get_status();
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
  parse_gen_.fetch_add(1U, std::memory_order_acq_rel);
  sym_gen_.fetch_add(1U, std::memory_order_acq_rel);
  deck_gen_.fetch_add(1U, std::memory_order_acq_rel);
  eos_gen_.fetch_add(1U, std::memory_order_acq_rel);
  wf_gen_.fetch_add(1U, std::memory_order_acq_rel);
  applySummaryToUi(HubProjectSummary{});
}

void HubController::applySummaryToUi(const HubProjectSummary &summary) {
  auto status = window_.global<HubState>().get_status();
  status.has_result = summary.has_result;
  status.is_loading = (active_jobs_.load(std::memory_order_acquire) > 0);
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
    spec.vacuum_a = parseDoubleOr(std::string(hub.get_builder_slab_vacuum()), 12.0);
    spec.layers =
        std::max(1, static_cast<int>(parseDoubleOr(std::string(hub.get_builder_slab_layers()), 4.0)));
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
  syncBuilderUndoRedo();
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
    syncBuilderUndoRedo();
    return;
  }
  hub.set_builder_status(
      slint::SharedString(std::format("Undone ({} atoms)", edit_stack_->currentCell().atomCount())));
  syncBuilderUndoRedo();
  notifyCellUpdated();
}

void HubController::handleRedoEdit() {
  const auto &hub = window_.global<HubState>();
  if (!edit_stack_ || !edit_stack_->redo()) {
    hub.set_builder_status("Nothing to redo.");
    syncBuilderUndoRedo();
    return;
  }
  hub.set_builder_status(
      slint::SharedString(std::format("Redone ({} atoms)", edit_stack_->currentCell().atomCount())));
  syncBuilderUndoRedo();
  notifyCellUpdated();
}

void HubController::notifyCellUpdated() {
  if (edit_stack_ && on_cell_modified_) {
    on_cell_modified_(edit_stack_->currentCell());
  }
}

void HubController::handlePreviewDeck() {
  const auto *traj = loader_.trajectory();
  const auto &hub = window_.global<HubState>();
  if (traj == nullptr || traj->getFrames().empty()) {
    hub.set_deck_preflight_summary("Load a structure first.");
    hub.set_deck_preflight_has_error(true);
    hub.set_deck_preflight_state(3);
    return;
  }
  const HubDeckRequest req = readDeckRequestFromUi(window_);
  const auto prev = HubCalculationService::previewDeck(traj->getFrames().front(), req);
  if (!prev) {
    hub.set_deck_preflight_summary(slint::SharedString("Error: " + prev.error()));
    hub.set_deck_preflight_has_error(true);
    hub.set_deck_preflight_state(3);
    hub.set_deck_preview_text("");
    return;
  }
  hub.set_deck_preflight_summary(slint::SharedString(prev->preflight_summary));
  hub.set_deck_preflight_has_error(prev->has_error);
  hub.set_deck_preflight_state(preflightStateFromSummary(prev->has_error, prev->preflight_summary));
  hub.set_deck_preview_text(slint::SharedString(prev->preview_text));

  cached_deck_files_.clear();
  std::vector<slint::SharedString> fnames;
  for (const auto &[fname, content] : prev->files) {
    cached_deck_files_.emplace_back(fname, content);
    fnames.emplace_back(fname);
  }
  active_deck_file_index_ = 0;
  deck_buffer_dirty_ = false;
  hub.set_deck_buffer_dirty(false);
  hub.set_deck_file_names(
      std::make_shared<slint::VectorModel<slint::SharedString>>(std::move(fnames)));
  hub.set_deck_active_file_index(0);
  if (!cached_deck_files_.empty()) {
    hub.set_deck_active_file_content(slint::SharedString(cached_deck_files_.front().second));
  }
}

void HubController::handleDeckBufferDirty() {
  deck_buffer_dirty_ = true;
  window_.global<HubState>().set_deck_buffer_dirty(true);
}

void HubController::handleFlushDeckBuffer() {
  if (active_deck_file_index_ < 0 ||
      static_cast<std::size_t>(active_deck_file_index_) >= cached_deck_files_.size()) {
    return;
  }
  const std::string current_text(window_.global<HubState>().get_deck_active_file_content());
  auto &entry = cached_deck_files_[static_cast<std::size_t>(active_deck_file_index_)].second;
  if (entry != current_text) {
    entry = current_text;
    deck_buffer_dirty_ = true;
    window_.global<HubState>().set_deck_buffer_dirty(true);
  }
}

void HubController::handleResetDeckEdits() {
  deck_buffer_dirty_ = false;
  window_.global<HubState>().set_deck_buffer_dirty(false);
  handlePreviewDeck();
}

void HubController::handleSelectDeckFile(int file_index) {
  if (file_index < 0 || static_cast<std::size_t>(file_index) >= cached_deck_files_.size()) {
    return;
  }
  handleFlushDeckBuffer();
  active_deck_file_index_ = file_index;
  window_.global<HubState>().set_deck_active_file_index(file_index);
  window_.global<HubState>().set_deck_active_file_content(
      slint::SharedString(cached_deck_files_[static_cast<std::size_t>(file_index)].second));
}

void HubController::handleFlowchartLoadTemplate(int /*template_index*/) {
  const auto code = dftCodeFromIndex(window_.global<HubState>().get_deck_code_index());
  active_dag_ = workflows::WorkflowDag::makeRelaxBandsDosTemplate(code);
  handleFlowchartSelectNode(-1);
  syncFlowchartToUi();
  window_.global<HubState>().set_flowchart_status(
      slint::SharedString(std::format("Loaded 4-stage {} template.", decks::toString(code))));
}

void HubController::handleFlowchartAddStage(int task_index) {
  constexpr std::array<std::string_view, 5> LABELS = {
      "Static SCF", "Geometry Relax", "Band Structure", "Density of States", "Phonon"};
  constexpr std::array<std::string_view, 5> PREFIXES = {"scf", "relax", "bands", "dos", "phonon"};
  const auto safe_idx = static_cast<std::size_t>(std::clamp(task_index, 0, 4));

  workflows::WorkflowNode node{};
  node.id = std::format("{}_{}", PREFIXES.at(safe_idx), active_dag_.nodes.size() + 1U);
  node.label = std::string(LABELS.at(safe_idx));
  node.kind = nodeKindFromTaskIndex(task_index);
  node.spec.code = active_dag_.nodes.empty()
                       ? dftCodeFromIndex(window_.global<HubState>().get_deck_code_index())
                       : active_dag_.nodes.front().spec.code;
  node.spec.task = taskTypeFromIndex(task_index);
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
      slint::SharedString(std::format("Added {} stage to DAG.", LABELS.at(safe_idx))));
}

void HubController::handleFlowchartCommitNodePos(int index, float pos_x, float pos_y) {
  if (index < 0 || static_cast<std::size_t>(index) >= active_dag_.nodes.size()) {
    return;
  }
  const auto u_idx = static_cast<std::size_t>(index);
  auto &node = active_dag_.nodes[u_idx];
  node.canvas_x = pos_x;
  node.canvas_y = pos_y;
  if (u_idx < ui_models_->nodes->row_count()) {
    if (auto item = ui_models_->nodes->row_data(u_idx)) {
      item->pos_x = pos_x;
      item->pos_y = pos_y;
      ui_models_->nodes->set_row_data(u_idx, *item);
    }
  }
  for (std::size_t e_idx = 0U; e_idx < ui_models_->edges->row_count(); ++e_idx) {
    if (auto edge = ui_models_->edges->row_data(e_idx)) {
      bool changed = false;
      if (edge->from_idx == index) {
        edge->from_x = pos_x + 172.0F;
        edge->from_y = pos_y + 38.0F;
        changed = true;
      }
      if (edge->to_idx == index) {
        edge->to_x = pos_x;
        edge->to_y = pos_y + 38.0F;
        changed = true;
      }
      if (changed) {
        ui_models_->edges->set_row_data(e_idx, *edge);
      }
    }
  }
}

void HubController::handleFlowchartSelectNode(int index) {
  const auto &hub = window_.global<HubState>();
  if (index < 0 || static_cast<std::size_t>(index) >= active_dag_.nodes.size()) {
    hub.set_flowchart_selected_index(-1);
    SelectedNodeProps empty_props{};
    empty_props.valid = false;
    empty_props.node_index = -1;
    hub.set_selected_node_props(empty_props);
    return;
  }
  hub.set_flowchart_selected_index(index);
  hub.set_selected_node_props(
      buildSelectedProps(active_dag_.nodes[static_cast<std::size_t>(index)], index));
  hub.set_properties_open(true);
}

void HubController::handleFlowchartUpdateNodeProps(int index, const SelectedNodeProps &props) {
  if (index < 0 || static_cast<std::size_t>(index) >= active_dag_.nodes.size()) {
    return;
  }
  const auto u_idx = static_cast<std::size_t>(index);
  auto &node = active_dag_.nodes[u_idx];
  node.label = std::string(props.label);
  node.spec.code = dftCodeFromIndex(props.code_index);
  node.spec.task = taskTypeFromIndex(props.task_index);
  node.kind = nodeKindFromTaskIndex(props.task_index);
  node.spec.cutoff_energy_ev = parseDoubleOr(std::string(props.cutoff_ev), node.spec.cutoff_energy_ev);
  node.spec.kpoint_spacing_inv_a =
      parseDoubleOr(std::string(props.kspacing), node.spec.kpoint_spacing_inv_a);
  if (u_idx < ui_models_->nodes->row_count()) {
    ui_models_->nodes->set_row_data(u_idx, buildNodeItem(node, u_idx));
  }
  window_.global<HubState>().set_selected_node_props(buildSelectedProps(node, index));
}

void HubController::handleFlowchartDeleteNode(int index) {
  if (index < 0 || static_cast<std::size_t>(index) >= active_dag_.nodes.size()) {
    return;
  }
  const std::string removed_id = active_dag_.nodes[static_cast<std::size_t>(index)].id;
  active_dag_.nodes.erase(active_dag_.nodes.begin() + index);
  std::erase_if(active_dag_.edges, [&removed_id](const workflows::WorkflowEdge &edge) {
    return edge.from_id == removed_id || edge.to_id == removed_id;
  });
  handleFlowchartSelectNode(-1);
  syncFlowchartToUi();
  window_.global<HubState>().set_flowchart_status(
      slint::SharedString("Deleted stage " + removed_id + "."));
}

void HubController::handleFlowchartDisconnectEdge(int edge_index) {
  if (edge_index < 0 || static_cast<std::size_t>(edge_index) >= active_dag_.edges.size()) {
    return;
  }
  active_dag_.edges.erase(active_dag_.edges.begin() + edge_index);
  syncFlowchartToUi();
  window_.global<HubState>().set_flowchart_status("Disconnected workflow edge.");
}

void HubController::handleFlowchartDuplicateNode(int index) {
  if (index < 0 || static_cast<std::size_t>(index) >= active_dag_.nodes.size()) {
    return;
  }
  workflows::WorkflowNode cloned = active_dag_.nodes[static_cast<std::size_t>(index)];
  cloned.id = std::format("{}_copy_{}", cloned.id, active_dag_.nodes.size() + 1U);
  cloned.label += " (Copy)";
  cloned.spec.seed_name = cloned.id;
  cloned.canvas_x += 36.0F;
  cloned.canvas_y += 36.0F;
  active_dag_.nodes.push_back(std::move(cloned));
  syncFlowchartToUi();
  handleFlowchartSelectNode(static_cast<int>(active_dag_.nodes.size()) - 1);
  window_.global<HubState>().set_flowchart_status("Duplicated workflow stage.");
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
  beginJob("Exporting workflow tree...");
  const auto alive = alive_;
  enqueueLane(fast_lane_, [cell_copy, this, alive, dag_copy, target_dir, hpc] {
    const auto gen = workflows::WorkflowGenerator::generateToDirectory(cell_copy, dag_copy,
                                                                       target_dir, hpc);
    slint::invoke_from_event_loop([this, alive, gen] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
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

  beginJob("Scanning workflow outputs...");
  const auto alive = alive_;
  enqueueLane(fast_lane_, [this, alive, target_dir] {
    const auto agg = workflows::WorkflowGenerator::aggregateDirectory(target_dir);
    slint::invoke_from_event_loop([this, alive, agg] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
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

void HubController::handleOpenStructureItem(const std::string &structure_name) {
  if (workspace_root_.empty() || !on_open_structure_file_) {
    return;
  }
  const auto target = workspace_root_ / "structures" / structure_name;
  on_open_structure_file_(target.string());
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
    handleFlowchartSelectNode(-1);
    syncFlowchartToUi();
  }
}

void HubController::handleOpenResultItem(const std::string &result_name) {
  if (workspace_root_.empty()) {
    return;
  }
  const auto target = workspace_root_ / "results" / result_name;
  beginJob("Loading result " + result_name + "...");
  const auto alive = alive_;
  const std::uint64_t gen = parse_gen_.fetch_add(1U, std::memory_order_acq_rel) + 1U;
  enqueueLane(heavy_lane_, [this, alive, gen, target] {
    const auto loaded = HubCalculationService::loadFullResult(target);
    slint::invoke_from_event_loop([this, alive, gen, loaded] {
      if (!alive->load(std::memory_order_acquire)) {
        return;
      }
      endJob();
      if (parse_gen_.load(std::memory_order_acquire) != gen) {
        return;
      }
      if (!loaded) {
        setStatusMessage("Result load failed: " + loaded.error());
        return;
      }
      last_result_ = loaded->result;
      applySummaryToUi(loaded->summary);
      if (on_result_loaded_ && last_result_) {
        on_result_loaded_(*last_result_);
      }
    });
  });
}

void HubController::syncWorkspaceToUi() {
  const auto &hub = window_.global<HubState>();
  hub.set_workspace_name(slint::SharedString(workspace_manifest_.project_name));
  hub.set_workspace_root(slint::SharedString(workspace_root_.string()));
  const auto to_model = [](const std::vector<std::string> &vec) {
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
    items.push_back(buildNodeItem(active_dag_.nodes[idx], idx));
  }
  ui_models_->nodes->set_vector(std::move(items));

  std::vector<FlowchartEdgeItem> edge_items;
  edge_items.reserve(active_dag_.edges.size());
  for (const auto &edge : active_dag_.edges) {
    const int src_idx = findNodeIndexById(active_dag_, edge.from_id);
    const int dst_idx = findNodeIndexById(active_dag_, edge.to_id);
    if (src_idx >= 0 && dst_idx >= 0) {
      const auto &src_node = active_dag_.nodes[static_cast<std::size_t>(src_idx)];
      const auto &dst_node = active_dag_.nodes[static_cast<std::size_t>(dst_idx)];
      FlowchartEdgeItem e_item{};
      e_item.from_idx = src_idx;
      e_item.to_idx = dst_idx;
      e_item.from_x = src_node.canvas_x + 172.0F;
      e_item.from_y = src_node.canvas_y + 38.0F;
      e_item.to_x = dst_node.canvas_x;
      e_item.to_y = dst_node.canvas_y + 38.0F;
      e_item.port = slint::SharedString(edge.port);
      edge_items.push_back(std::move(e_item));
    }
  }
  ui_models_->edges->set_vector(std::move(edge_items));
}

void HubController::setStatusMessage(const std::string &message) {
  auto status = window_.global<HubState>().get_status();
  status.status_message = slint::SharedString(message);
  window_.global<HubState>().set_status(status);
}

} // namespace correlation::app
