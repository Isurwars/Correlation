/**
 * @file PipelineController.cpp
 * @brief Implementation of PipelineController MVVM ViewModel for the modifier pipeline stack.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "app/viewmodel/PipelineController.hpp"
#include "AppWindow.h"
#include "pipeline/AnalysisModifiers.hpp"
#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/CoreModifiers.hpp"
#include "pipeline/PipelineSerializer.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <format>
#include <memory>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::app {

namespace {

[[nodiscard]] std::vector<std::string> splitCommaTokens(const std::string &csv_text) {
  std::vector<std::string> tokens;
  std::stringstream stream(csv_text);
  std::string item;
  while (std::getline(stream, item, ',')) {
    const auto first = item.find_first_not_of(" \t\r\n");
    if (first == std::string::npos) {
      continue;
    }
    const auto last = item.find_last_not_of(" \t\r\n");
    tokens.push_back(item.substr(first, last - first + 1U));
  }
  return tokens;
}

[[nodiscard]] std::string joinCommaTokens(const std::vector<std::string> &tokens) {
  std::string out;
  for (std::size_t idx = 0U; idx < tokens.size(); ++idx) {
    if (idx > 0U) {
      out += ", ";
    }
    out += tokens[idx];
  }
  return out;
}

[[nodiscard]] std::shared_ptr<pipeline::IModifier>
createCalculatorModifier(std::string_view type_id) {
  if (type_id == "calculator.ptm") {
    return std::make_shared<pipeline::PTMModifier>();
  }
  if (type_id == "calculator.ackland_jones") {
    return std::make_shared<pipeline::AcklandJonesModifier>();
  }
  if (type_id == "calculator.diamond_id") {
    return std::make_shared<pipeline::DiamondIDModifier>();
  }
  if (type_id == "calculator.grain_segmentation") {
    return std::make_shared<pipeline::GrainSegmentationModifier>();
  }
  if (type_id == "calculator.csp") {
    return std::make_shared<pipeline::CSPModifier>();
  }
  if (type_id == "calculator.atomic_strain") {
    return std::make_shared<pipeline::AtomicStrainModifier>();
  }
  if (type_id == "calculator.wigner_seitz") {
    return std::make_shared<pipeline::WignerSeitzModifier>();
  }
  if (type_id == "calculator.dxa") {
    return std::make_shared<pipeline::DXAModifier>();
  }
  if (type_id == "calculator.surface_mesh") {
    return std::make_shared<pipeline::SurfaceMeshModifier>();
  }
  if (type_id == "calculator.porous") {
    return std::make_shared<pipeline::PorousAnalyzerModifier>();
  }
  return nullptr;
}

[[nodiscard]] std::shared_ptr<pipeline::IModifier> createCoreModifier(std::string_view type_id) {
  if (type_id == "modifier.expression_selection") {
    return std::make_shared<pipeline::ExpressionSelectionModifier>("Position.Z > 0");
  }
  if (type_id == "modifier.select_type") {
    return std::make_shared<pipeline::SelectTypeModifier>(std::vector<std::string>{"Si"});
  }
  if (type_id == "modifier.expand_selection") {
    return std::make_shared<pipeline::ExpandSelectionModifier>();
  }
  if (type_id == "modifier.invert_selection") {
    return std::make_shared<pipeline::InvertSelectionModifier>();
  }
  if (type_id == "modifier.delete_selected") {
    return std::make_shared<pipeline::DeleteSelectedModifier>();
  }
  if (type_id == "modifier.compute_property") {
    return std::make_shared<pipeline::ComputePropertyModifier>("computed", "Position.Z");
  }
  if (type_id == "modifier.color_coding") {
    return std::make_shared<pipeline::ColorCodingModifier>();
  }
  if (type_id == "modifier.assign_color") {
    return std::make_shared<pipeline::AssignColorModifier>();
  }
  if (type_id == "modifier.freeze_property") {
    return std::make_shared<pipeline::FreezePropertyModifier>();
  }
  if (type_id == "modifier.affine_transform") {
    return std::make_shared<pipeline::AffineTransformModifier>();
  }
  if (type_id == "modifier.replicate") {
    return std::make_shared<pipeline::ReplicateModifier>(2U, 2U, 2U);
  }
  if (type_id == "modifier.wrap_unwrap_pbc") {
    return std::make_shared<pipeline::WrapUnwrapPBCModifier>();
  }
  if (type_id == "modifier.slice_plane") {
    render3d::SlicePlaneConfig cfg;
    cfg.enabled = true;
    cfg.normal = {0.0F, 0.0F, 1.0F};
    cfg.slab_width = 6.0F;
    return std::make_shared<pipeline::SlicePlaneModifier>(cfg, false);
  }
  if (type_id == "analysis.displacement_vectors") {
    return std::make_shared<pipeline::DisplacementVectorsModifier>();
  }
  if (type_id == "analysis.create_bonds") {
    return std::make_shared<pipeline::CreateBondsModifier>();
  }
  if (type_id == "analysis.histogram") {
    return std::make_shared<pipeline::HistogramModifier>();
  }
  if (type_id == "analysis.spatial_binning") {
    return std::make_shared<pipeline::SpatialBinningModifier>();
  }
  if (type_id == "analysis.unwrap_trajectories") {
    return std::make_shared<pipeline::UnwrapTrajectoriesModifier>();
  }
  if (type_id == "analysis.time_averaging") {
    return std::make_shared<pipeline::TimeAveragingModifier>();
  }
  if (type_id == "analysis.time_series") {
    return std::make_shared<pipeline::TimeSeriesModifier>();
  }
  if (type_id == "analysis.voronoi") {
    return std::make_shared<pipeline::VoronoiAnalysisModifier>();
  }
  if (type_id == "analysis.cluster") {
    return std::make_shared<pipeline::ClusterAnalysisModifier>();
  }
  return nullptr;
}

[[nodiscard]] std::shared_ptr<pipeline::IModifier> createModifierById(std::string_view type_id) {
  if (auto calc = createCalculatorModifier(type_id)) {
    return calc;
  }
  return createCoreModifier(type_id);
}

[[nodiscard]] std::string_view categorizeModifier(std::string_view type_id) noexcept {
  if (type_id == "calculator.ptm" || type_id == "calculator.ackland_jones" ||
      type_id == "calculator.diamond_id" || type_id == "calculator.grain_segmentation") {
    return "Structure";
  }
  if (type_id == "calculator.csp" || type_id == "calculator.atomic_strain" ||
      type_id == "calculator.wigner_seitz" || type_id == "calculator.dxa") {
    return "Defects";
  }
  if (type_id == "modifier.expression_selection" || type_id == "modifier.select_type" ||
      type_id == "modifier.expand_selection" || type_id == "modifier.invert_selection" ||
      type_id == "modifier.delete_selected") {
    return "Selection";
  }
  if (type_id == "modifier.color_coding" || type_id == "modifier.assign_color" ||
      type_id == "modifier.compute_property" || type_id == "modifier.freeze_property") {
    return "Coloring";
  }
  if (type_id.starts_with("analysis.")) {
    return "Analysis";
  }
  return "Geometry";
}

void fillAnalysisItemParams(const pipeline::IModifier &mod, PipelineModifierItem &item) {
  if (const auto *disp = dynamic_cast<const pipeline::DisplacementVectorsModifier *>(&mod)) {
    item.has_flag = true;
    item.flag_label = "Use PBC";
    item.flag_value = disp->params().use_pbc;
    item.has_param1 = true;
    item.param1_label = "Arrow Scale";
    item.param1_value = disp->params().arrow_scale;
    item.summary = slint::SharedString(std::format("scale {:.2f}", disp->params().arrow_scale));
  } else if (const auto *bonds = dynamic_cast<const pipeline::CreateBondsModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Cutoff (Å)";
    item.param1_value = static_cast<float>(bonds->params().uniform_cutoff);
    item.has_flag = true;
    item.flag_label = "Element Radii";
    item.flag_value = bonds->params().use_element_radii;
    item.summary =
        slint::SharedString(std::format("rc = {:.2f} Å", bonds->params().uniform_cutoff));
  } else if (const auto *hist = dynamic_cast<const pipeline::HistogramModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Property";
    item.text_value = slint::SharedString(hist->params().property_name);
    item.has_param1 = true;
    item.param1_label = "Bins";
    item.param1_value = static_cast<float>(hist->params().num_bins);
    item.summary = slint::SharedString(
        std::format("{} ({} bins)", hist->params().property_name, hist->params().num_bins));
  } else if (const auto *sbin = dynamic_cast<const pipeline::SpatialBinningModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Property";
    item.text_value = slint::SharedString(sbin->params().property_name);
    item.has_param1 = true;
    item.param1_label = "Axis (0-2)";
    item.param1_value = static_cast<float>(sbin->params().axis);
    item.has_param2 = true;
    item.param2_label = "Bins";
    item.param2_value = static_cast<float>(sbin->params().num_bins);
    item.summary = slint::SharedString(
        std::format("axis {}, {} bins", sbin->params().axis, sbin->params().num_bins));
  } else if (const auto *tavg = dynamic_cast<const pipeline::TimeAveragingModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Property";
    item.text_value = slint::SharedString(tavg->params().property_name);
    item.has_param1 = true;
    item.param1_label = "Stride";
    item.param1_value = static_cast<float>(tavg->params().stride);
    item.summary = slint::SharedString(
        std::format("{} (stride {})", tavg->params().property_name, tavg->params().stride));
  } else if (const auto *tser = dynamic_cast<const pipeline::TimeSeriesModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Quantity";
    item.text_value = slint::SharedString(tser->params().quantity);
    item.has_param1 = true;
    item.param1_label = "Stride";
    item.param1_value = static_cast<float>(tser->params().stride);
    item.summary = slint::SharedString(
        std::format("{} (stride {})", tser->params().quantity, tser->params().stride));
  } else if (dynamic_cast<const pipeline::UnwrapTrajectoriesModifier *>(&mod) != nullptr) {
    item.summary = "Cumulative PBC unwrap";
  } else if (const auto *voro = dynamic_cast<const pipeline::VoronoiAnalysisModifier *>(&mod)) {
    item.has_flag = true;
    item.flag_label = "Radical (Laguerre)";
    item.flag_value = voro->params().use_radical;
    item.summary = voro->params().use_radical ? "Radical Voronoi" : "Standard Voronoi";
  } else if (const auto *clus = dynamic_cast<const pipeline::ClusterAnalysisModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Cutoff (Å)";
    item.param1_value = static_cast<float>(clus->params().cutoff);
    item.has_flag = true;
    item.flag_label = "Only Selected";
    item.flag_value = clus->params().only_selected;
    item.summary =
        slint::SharedString(std::format("rc = {:.2f} Å", clus->params().cutoff));
  }
}

void applyAnalysisParamUpdate(pipeline::IModifier &mod, double param1, double param2,
                              const std::string &text_val, bool flag_val) {
  if (auto *disp = dynamic_cast<pipeline::DisplacementVectorsModifier *>(&mod)) {
    disp->params().use_pbc = flag_val;
    disp->params().arrow_scale = static_cast<float>(std::clamp(param1, 0.05, 50.0));
  } else if (auto *bonds = dynamic_cast<pipeline::CreateBondsModifier *>(&mod)) {
    bonds->params().uniform_cutoff = std::clamp(param1, 0.5, 10.0);
    bonds->params().use_element_radii = flag_val;
  } else if (auto *hist = dynamic_cast<pipeline::HistogramModifier *>(&mod)) {
    if (!text_val.empty()) {
      hist->params().property_name = text_val;
    }
    hist->params().num_bins = static_cast<int>(std::clamp(std::lround(param1), 2L, 1000L));
  } else if (auto *sbin = dynamic_cast<pipeline::SpatialBinningModifier *>(&mod)) {
    sbin->params().property_name = text_val;
    sbin->params().axis = static_cast<int>(std::clamp(std::lround(param1), 0L, 2L));
    sbin->params().num_bins = static_cast<int>(std::clamp(std::lround(param2), 2L, 1000L));
  } else if (auto *tavg = dynamic_cast<pipeline::TimeAveragingModifier *>(&mod)) {
    if (!text_val.empty()) {
      tavg->params().property_name = text_val;
    }
    tavg->params().stride = static_cast<int>(std::clamp(std::lround(param1), 1L, 1000L));
  } else if (auto *tser = dynamic_cast<pipeline::TimeSeriesModifier *>(&mod)) {
    if (!text_val.empty()) {
      tser->params().quantity = text_val;
    }
    tser->params().stride = static_cast<int>(std::clamp(std::lround(param1), 1L, 1000L));
  } else if (auto *voro = dynamic_cast<pipeline::VoronoiAnalysisModifier *>(&mod)) {
    voro->params().use_radical = flag_val;
  } else if (auto *clus = dynamic_cast<pipeline::ClusterAnalysisModifier *>(&mod)) {
    clus->params().cutoff = std::clamp(param1, 0.5, 20.0);
    clus->params().only_selected = flag_val;
  }
}

void fillCalculatorItemParams(const pipeline::IModifier &mod, PipelineModifierItem &item) {
  if (const auto *ptm = dynamic_cast<const pipeline::PTMModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "RMSD Cutoff";
    item.param1_value = ptm->params().rmsd_cutoff;
    item.summary = slint::SharedString(std::format("RMSD <= {:.2f}", ptm->params().rmsd_cutoff));
  } else if (const auto *csp = dynamic_cast<const pipeline::CSPModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Neighbors (N)";
    item.param1_value = static_cast<float>(csp->params().num_neighbors);
    item.summary = slint::SharedString(std::format("N = {}", csp->params().num_neighbors));
  } else if (const auto *strain = dynamic_cast<const pipeline::AtomicStrainModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Cutoff (Å)";
    item.param1_value = static_cast<float>(strain->params().cutoff);
    item.has_flag = true;
    item.flag_label = "Affine Mapping";
    item.flag_value = strain->params().use_affine_mapping;
    item.summary = slint::SharedString(std::format("rc = {:.2f} Å", strain->params().cutoff));
  } else if (const auto *grain = dynamic_cast<const pipeline::GrainSegmentationModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Misorient. (°)";
    item.param1_value = grain->params().misorientation_deg;
    item.has_param2 = true;
    item.param2_label = "Min Size";
    item.param2_value = static_cast<float>(grain->params().min_grain_size);
    item.summary =
        slint::SharedString(std::format("θ <= {:.1f}°, min {}", grain->params().misorientation_deg,
                                        grain->params().min_grain_size));
  } else if (const auto *surf = dynamic_cast<const pipeline::SurfaceMeshModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Probe R (Å)";
    item.param1_value = surf->params().probe_radius;
    item.has_param2 = true;
    item.param2_label = "Opacity";
    item.param2_value = surf->params().mesh_opacity;
    item.summary = slint::SharedString(std::format(
        "r_p = {:.2f} Å, α = {:.2f}", surf->params().probe_radius, surf->params().mesh_opacity));
  } else if (const auto *porous = dynamic_cast<const pipeline::PorousAnalyzerModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Probe R (Å)";
    item.param1_value = porous->params().probe_radius;
    item.has_param2 = true;
    item.param2_label = "Grid Step (Å)";
    item.param2_value = porous->params().grid_spacing;
    item.summary =
        slint::SharedString(std::format("r_p = {:.2f} Å", porous->params().probe_radius));
  } else if (const auto *dxa = dynamic_cast<const pipeline::DXAModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "PTM RMSD";
    item.param1_value = dxa->params().ptm_rmsd_cutoff;
    item.has_param2 = true;
    item.param2_label = "Tube R (Å)";
    item.param2_value = dxa->params().tube_radius;
    item.summary =
        slint::SharedString(std::format("RMSD <= {:.2f}", dxa->params().ptm_rmsd_cutoff));
  }
}

void fillCoreItemParams(const pipeline::IModifier &mod, PipelineModifierItem &item) {
  if (const auto *expr = dynamic_cast<const pipeline::ExpressionSelectionModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Expression";
    item.text_value = slint::SharedString(expr->expression());
    item.summary = slint::SharedString(expr->expression());
  } else if (const auto *sel = dynamic_cast<const pipeline::SelectTypeModifier *>(&mod)) {
    const std::string joined = joinCommaTokens(sel->elementSymbols());
    item.has_text = true;
    item.text_label = "Elements (CSV)";
    item.text_value = slint::SharedString(joined);
    item.summary = slint::SharedString(joined.empty() ? "None" : joined);
  } else if (const auto *exp = dynamic_cast<const pipeline::ExpandSelectionModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Cutoff (Å)";
    item.param1_value = static_cast<float>(exp->cutoffRadius());
    item.has_param2 = true;
    item.param2_label = "Iterations";
    item.param2_value = static_cast<float>(exp->numIterations());
    item.summary = slint::SharedString(
        std::format("r = {:.2f} Å × {}", exp->cutoffRadius(), exp->numIterations()));
  } else if (const auto *comp = dynamic_cast<const pipeline::ComputePropertyModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Formula";
    item.text_value = slint::SharedString(comp->expression());
    item.has_flag = true;
    item.flag_label = "Only Selected";
    item.flag_value = comp->onlySelected();
    item.summary = slint::SharedString(comp->outputProperty() + " = " + comp->expression());
  } else if (const auto *color = dynamic_cast<const pipeline::ColorCodingModifier *>(&mod)) {
    item.has_text = true;
    item.text_label = "Property";
    item.text_value = slint::SharedString(color->params().source_property);
    item.has_param1 = true;
    item.param1_label = "Min Value";
    item.param1_value = static_cast<float>(color->params().min_value);
    item.has_param2 = true;
    item.param2_label = "Max Value";
    item.param2_value = static_cast<float>(color->params().max_value);
    item.has_flag = true;
    item.flag_label = "Auto Range";
    item.flag_value = color->params().auto_range;
    item.summary = slint::SharedString(color->params().source_property + " (" +
                                       color->params().colormap + ")");
  } else if (const auto *slice = dynamic_cast<const pipeline::SlicePlaneModifier *>(&mod)) {
    item.has_param1 = true;
    item.param1_label = "Offset (Å)";
    item.param1_value = slice->config().offset;
    item.has_param2 = true;
    item.param2_label = "Slab Width (Å)";
    item.param2_value = slice->config().slab_width;
    item.has_flag = true;
    item.flag_label = "Delete Outside";
    item.flag_value = slice->deleteOutside();
    item.summary = slint::SharedString(std::format(
        "d = {:.1f} Å, w = {:.1f} Å", slice->config().offset, slice->config().slab_width));
  } else if (const auto *wrap = dynamic_cast<const pipeline::WrapUnwrapPBCModifier *>(&mod)) {
    item.has_flag = true;
    item.flag_label = "Unwrap Mode";
    item.flag_value = (wrap->mode() == pipeline::PbcWrapMode::Unwrap);
    item.summary = (wrap->mode() == pipeline::PbcWrapMode::Unwrap) ? "Unwrap PBC" : "Wrap PBC";
  } else if (const auto *rep = dynamic_cast<const pipeline::ReplicateModifier *>(&mod)) {
    item.summary =
        slint::SharedString(std::format("{}×{}×{}", rep->repX(), rep->repY(), rep->repZ()));
  }
}

struct DescriptorSlotState {
  std::size_t numeric_used{0U};
  bool text_used{false};
  bool flag_used{false};
};

void assignDescriptorNumericSlot(const pipeline::ModifierParamDescriptor &desc,
                                 DescriptorSlotState &slots, PipelineModifierItem &item) {
  const float num_val = (desc.type == pipeline::ModifierParamType::Int)
                            ? static_cast<float>(desc.int_value)
                            : static_cast<float>(desc.float_value);
  if (slots.numeric_used == 0U) {
    item.has_param1 = true;
    item.param1_label = slint::SharedString(desc.label);
    item.param1_value = num_val;
    ++slots.numeric_used;
  } else if (slots.numeric_used == 1U) {
    item.has_param2 = true;
    item.param2_label = slint::SharedString(desc.label);
    item.param2_value = num_val;
    ++slots.numeric_used;
  }
}

[[nodiscard]] bool fillDescriptorItemParams(const pipeline::IModifier &mod,
                                            PipelineModifierItem &item) {
  const auto params = mod.describeParams();
  if (params.empty()) {
    return false;
  }
  DescriptorSlotState slots{};
  std::string summary;
  for (const auto &desc : params) {
    if (desc.type == pipeline::ModifierParamType::Float ||
        desc.type == pipeline::ModifierParamType::Int) {
      assignDescriptorNumericSlot(desc, slots, item);
    } else if ((desc.type == pipeline::ModifierParamType::String ||
                desc.type == pipeline::ModifierParamType::Enum) &&
               !slots.text_used) {
      item.has_text = true;
      item.text_label = slint::SharedString(desc.label);
      item.text_value = slint::SharedString(desc.string_value);
      slots.text_used = true;
    } else if (desc.type == pipeline::ModifierParamType::Bool && !slots.flag_used) {
      item.has_flag = true;
      item.flag_label = slint::SharedString(desc.label);
      item.flag_value = desc.bool_value;
      slots.flag_used = true;
    }
    if (!summary.empty()) {
      summary += ", ";
    }
    summary += desc.label;
  }
  item.summary = slint::SharedString(summary);
  return true;
}

[[nodiscard]] bool applyDescriptorParamUpdate(pipeline::IModifier &mod, double param1,
                                              double param2, const std::string &text_val,
                                              bool flag_val) {
  const auto params = mod.describeParams();
  if (params.empty()) {
    return false;
  }
  DescriptorSlotState slots{};
  for (const auto &desc : params) {
    auto updated = desc;
    if (desc.type == pipeline::ModifierParamType::Float ||
        desc.type == pipeline::ModifierParamType::Int) {
      if (slots.numeric_used >= 2U) {
        continue;
      }
      const double raw_val = (slots.numeric_used == 0U) ? param1 : param2;
      const double clamped = std::clamp(raw_val, desc.min_value, desc.max_value);
      if (desc.type == pipeline::ModifierParamType::Int) {
        updated.int_value = static_cast<std::int64_t>(std::llround(clamped));
      } else {
        updated.float_value = clamped;
      }
      ++slots.numeric_used;
    } else if ((desc.type == pipeline::ModifierParamType::String ||
                desc.type == pipeline::ModifierParamType::Enum) &&
               !slots.text_used) {
      updated.string_value = text_val;
      slots.text_used = true;
    } else if (desc.type == pipeline::ModifierParamType::Bool && !slots.flag_used) {
      updated.bool_value = flag_val;
      slots.flag_used = true;
    } else {
      continue;
    }
    static_cast<void>(mod.setParam(desc.key, updated));
  }
  return true;
}

[[nodiscard]] PipelineModifierItem buildModifierItem(int index, const pipeline::IModifier &mod) {
  PipelineModifierItem item{};
  item.index = index;
  item.type_id = slint::SharedString(mod.typeId());
  item.display_name = slint::SharedString(mod.displayName());
  item.category = slint::SharedString(categorizeModifier(mod.typeId()));
  item.enabled = mod.isEnabled();
  if (!fillDescriptorItemParams(mod, item)) {
    fillCalculatorItemParams(mod, item);
    fillCoreItemParams(mod, item);
    fillAnalysisItemParams(mod, item);
  }
  return item;
}

void applyCalculatorParamUpdate(pipeline::IModifier &mod, double param1, double param2,
                                bool flag_val) {
  if (auto *ptm = dynamic_cast<pipeline::PTMModifier *>(&mod)) {
    ptm->params().rmsd_cutoff = static_cast<float>(std::clamp(param1, 0.01, 0.50));
  } else if (auto *csp = dynamic_cast<pipeline::CSPModifier *>(&mod)) {
    const auto clamped = static_cast<std::size_t>(std::clamp(std::lround(param1), 2L, 24L));
    csp->params().num_neighbors = (clamped % 2U == 0U) ? clamped : clamped + 1U;
  } else if (auto *strain = dynamic_cast<pipeline::AtomicStrainModifier *>(&mod)) {
    strain->params().cutoff = static_cast<real_t>(std::clamp(param1, 1.0, 12.0));
    strain->params().use_affine_mapping = flag_val;
  } else if (auto *grain = dynamic_cast<pipeline::GrainSegmentationModifier *>(&mod)) {
    grain->params().misorientation_deg = static_cast<float>(std::clamp(param1, 0.5, 45.0));
    grain->params().min_grain_size =
        static_cast<std::size_t>(std::clamp(std::lround(param2), 1L, 10000L));
  } else if (auto *surf = dynamic_cast<pipeline::SurfaceMeshModifier *>(&mod)) {
    surf->params().probe_radius = static_cast<float>(std::clamp(param1, 0.4, 8.0));
    surf->params().mesh_opacity = static_cast<float>(std::clamp(param2, 0.05, 1.0));
  } else if (auto *porous = dynamic_cast<pipeline::PorousAnalyzerModifier *>(&mod)) {
    porous->params().probe_radius = static_cast<float>(std::clamp(param1, 0.4, 8.0));
    porous->params().grid_spacing = static_cast<float>(std::clamp(param2, 0.15, 2.0));
  } else if (auto *dxa = dynamic_cast<pipeline::DXAModifier *>(&mod)) {
    dxa->params().ptm_rmsd_cutoff = static_cast<float>(std::clamp(param1, 0.02, 0.40));
    dxa->params().tube_radius = static_cast<float>(std::clamp(param2, 0.05, 2.0));
  }
}

void applyCoreParamUpdate(pipeline::IModifier &mod, double param1, double param2,
                          const std::string &text_val, bool flag_val) {
  if (auto *expr = dynamic_cast<pipeline::ExpressionSelectionModifier *>(&mod)) {
    expr->setExpression(text_val);
  } else if (auto *sel = dynamic_cast<pipeline::SelectTypeModifier *>(&mod)) {
    sel->setElementSymbols(splitCommaTokens(text_val));
  } else if (auto *exp = dynamic_cast<pipeline::ExpandSelectionModifier *>(&mod)) {
    exp->setCutoffRadius(std::clamp(param1, 0.5, 15.0));
    exp->setNumIterations(static_cast<std::size_t>(std::clamp(std::lround(param2), 1L, 10L)));
  } else if (auto *comp = dynamic_cast<pipeline::ComputePropertyModifier *>(&mod)) {
    comp->setExpression(text_val);
    comp->setOnlySelected(flag_val);
  } else if (auto *color = dynamic_cast<pipeline::ColorCodingModifier *>(&mod)) {
    if (!text_val.empty()) {
      color->params().source_property = text_val;
    }
    color->params().min_value = param1;
    color->params().max_value = param2;
    color->params().auto_range = flag_val;
  } else if (auto *slice = dynamic_cast<pipeline::SlicePlaneModifier *>(&mod)) {
    slice->config().offset = static_cast<float>(param1);
    slice->config().slab_width = static_cast<float>(std::max(0.0, param2));
    slice->setDeleteOutside(flag_val);
  } else if (auto *wrap = dynamic_cast<pipeline::WrapUnwrapPBCModifier *>(&mod)) {
    wrap->setMode(flag_val ? pipeline::PbcWrapMode::Unwrap : pipeline::PbcWrapMode::Wrap);
  }
}

[[nodiscard]] std::size_t countSelectedAtoms(const core::Cell &cell) noexcept {
  const auto *sel = cell.properties().find("Selection");
  if (sel == nullptr) {
    return 0U;
  }
  std::vector<float> vals;
  sel->extractScalarValues(vals, 0);
  std::size_t selected = 0U;
  for (const float val : vals) {
    if (val > 0.5F) {
      ++selected;
    }
  }
  return selected;
}

[[nodiscard]] std::size_t countMeshTriangles(const pipeline::PipelineState &state) noexcept {
  std::size_t tris = 0U;
  for (const auto &mesh : state.meshes()) {
    tris += mesh.indices.size() / 3U;
  }
  return tris;
}

} // namespace

template <typename F> void PipelineController::safeInvokeOnWindow(F &&action) {
  if (std::this_thread::get_id() == main_thread_id_) {
    action();
  } else {
    slint::invoke_from_event_loop([alive = alive_, callback = std::forward<F>(action)] mutable {
      if (alive != nullptr && alive->load()) {
        callback();
      }
    });
  }
}

PipelineController::PipelineController(::AppWindow &window, StateReadyCallback on_state_ready)
    : window_(window), on_state_ready_(std::move(on_state_ready)),
      alive_(std::make_shared<std::atomic<bool>>(true)) {
  worker_ = std::jthread([this] { workerLoop(); });
  syncModifiersToWindow();
  syncStatusToWindow(false, 0U, 0U, 0U, 0U, "Ready");
}

PipelineController::~PipelineController() {
  if (alive_ != nullptr) {
    alive_->store(false);
  }
  {
    const std::scoped_lock lock(mutex_);
    stop_worker_.store(true, std::memory_order_release);
  }
  cv_.notify_all();
  if (worker_.joinable()) {
    worker_.join();
  }
}

void PipelineController::setSourceCell(const core::Cell &cell, std::string source_path) {
  bool has_modifiers = false;
  {
    const std::scoped_lock lock(mutex_);
    source_cell_ = cell;
    source_trajectory_.reset();
    source_path_ = std::move(source_path);
    active_frame_index_ = 0U;
    ++source_id_counter_;
    has_modifiers = engine_.modifierCount() > 0U;
    if (has_modifiers) {
      scheduleEvaluationLocked(true);
    }
  }
  if (!has_modifiers) {
    syncStatusToWindow(false, cell.atomCount(), 0U, 0U, 0U, "Ready");
  }
}

void PipelineController::setSourceTrajectory(std::shared_ptr<const core::Trajectory> trajectory,
                                             std::size_t frame_index, std::string source_path) {
  std::size_t atom_count = 0U;
  bool has_modifiers = false;
  {
    const std::scoped_lock lock(mutex_);
    source_trajectory_ = std::move(trajectory);
    source_path_ = std::move(source_path);
    active_frame_index_ = frame_index;
    if (source_trajectory_ != nullptr && frame_index < source_trajectory_->getFrameCount()) {
      source_cell_ = source_trajectory_->getFrame(frame_index);
      atom_count = source_cell_.atomCount();
    } else {
      source_cell_ = core::Cell{};
    }
    ++source_id_counter_;
    has_modifiers = engine_.modifierCount() > 0U;
    if (has_modifiers) {
      scheduleEvaluationLocked(true);
    }
  }
  if (!has_modifiers) {
    syncStatusToWindow(false, atom_count, 0U, 0U, 0U, "Ready");
  }
}

void PipelineController::setActiveFrameIndex(std::size_t frame_index) {
  {
    const std::scoped_lock lock(mutex_);
    active_frame_index_ = frame_index;
    if (source_trajectory_ != nullptr && frame_index < source_trajectory_->getFrameCount()) {
      source_cell_ = source_trajectory_->getFrame(frame_index);
    }
    if (engine_.modifierCount() == 0U) {
      return;
    }
    scheduleEvaluationLocked(true);
  }
}

bool PipelineController::addModifier(std::string_view type_id) {
  auto modifier = createModifierById(type_id);
  if (modifier == nullptr) {
    return false;
  }
  {
    const std::scoped_lock lock(mutex_);
    pushUndoSnapshotLocked();
    engine_.append(std::move(modifier));
    scheduleEvaluationLocked(false);
  }
  syncModifiersToWindow();
  return true;
}

void PipelineController::toggleModifier(int index, bool enabled) {
  {
    const std::scoped_lock lock(mutex_);
    if (index < 0 || static_cast<std::size_t>(index) >= engine_.modifierCount()) {
      return;
    }
    if (const auto mod = engine_.modifierAt(static_cast<std::size_t>(index))) {
      pushUndoSnapshotLocked();
      mod->setEnabled(enabled);
      scheduleEvaluationLocked(false);
    }
  }
  syncModifiersToWindow();
}

void PipelineController::moveModifier(int from_index, int to_index) {
  {
    const std::scoped_lock lock(mutex_);
    if (from_index < 0 || to_index < 0) {
      return;
    }
    pushUndoSnapshotLocked();
    if (!engine_.move(static_cast<std::size_t>(from_index), static_cast<std::size_t>(to_index))) {
      undo_stack_.pop_back();
      return;
    }
    scheduleEvaluationLocked(false);
  }
  syncModifiersToWindow();
}

void PipelineController::removeModifier(int index) {
  {
    const std::scoped_lock lock(mutex_);
    pushUndoSnapshotLocked();
    if (index < 0 || !engine_.remove(static_cast<std::size_t>(index))) {
      undo_stack_.pop_back();
      return;
    }
    scheduleEvaluationLocked(false);
  }
  syncModifiersToWindow();
}

void PipelineController::updateModifierParams(int index, double param1, double param2,
                                              const std::string &text_val, bool flag_val) {
  {
    const std::scoped_lock lock(mutex_);
    if (index < 0 || static_cast<std::size_t>(index) >= engine_.modifierCount()) {
      return;
    }
    if (const auto mod = engine_.modifierAt(static_cast<std::size_t>(index))) {
      pushUndoSnapshotLocked();
      if (!applyDescriptorParamUpdate(*mod, param1, param2, text_val, flag_val)) {
        applyCalculatorParamUpdate(*mod, param1, param2, flag_val);
        applyCoreParamUpdate(*mod, param1, param2, text_val, flag_val);
        applyAnalysisParamUpdate(*mod, param1, param2, text_val, flag_val);
      }
      scheduleEvaluationLocked(false);
    }
  }
  syncModifiersToWindow();
}

void PipelineController::clearPipeline() {
  {
    const std::scoped_lock lock(mutex_);
    pushUndoSnapshotLocked();
    engine_.clearModifiers();
    scheduleEvaluationLocked(true);
  }
  syncModifiersToWindow();
}

void PipelineController::pushUndoSnapshotLocked() {
  constexpr std::size_t MAX_HISTORY = 50U;
  std::string snap =
      pipeline::PipelineSerializer::toJson(engine_, source_path_, active_frame_index_);
  if (undo_stack_.size() >= MAX_HISTORY) {
    undo_stack_.erase(undo_stack_.begin());
  }
  undo_stack_.push_back(std::move(snap));
  redo_stack_.clear();
}

void PipelineController::restoreSnapshotLocked(std::string_view snapshot_json) {
  auto parsed = pipeline::PipelineSerializer::fromJson(snapshot_json);
  if (!parsed.has_value()) {
    return;
  }
  engine_.clearModifiers();
  for (auto &mod : parsed->modifiers) {
    engine_.append(std::move(mod));
  }
}

bool PipelineController::undo() {
  {
    const std::scoped_lock lock(mutex_);
    if (undo_stack_.empty()) {
      return false;
    }
    redo_stack_.push_back(
        pipeline::PipelineSerializer::toJson(engine_, source_path_, active_frame_index_));
    restoreSnapshotLocked(undo_stack_.back());
    undo_stack_.pop_back();
    scheduleEvaluationLocked(true);
  }
  syncModifiersToWindow();
  return true;
}

bool PipelineController::redo() {
  {
    const std::scoped_lock lock(mutex_);
    if (redo_stack_.empty()) {
      return false;
    }
    undo_stack_.push_back(
        pipeline::PipelineSerializer::toJson(engine_, source_path_, active_frame_index_));
    restoreSnapshotLocked(redo_stack_.back());
    redo_stack_.pop_back();
    scheduleEvaluationLocked(true);
  }
  syncModifiersToWindow();
  return true;
}

bool PipelineController::canUndo() const {
  const std::scoped_lock lock(mutex_);
  return !undo_stack_.empty();
}

bool PipelineController::canRedo() const {
  const std::scoped_lock lock(mutex_);
  return !redo_stack_.empty();
}

void PipelineController::clearCache() {
  {
    const std::scoped_lock lock(eval_mutex_);
    eval_engine_.clearCache();
  }
  {
    const std::scoped_lock lock(mutex_);
    engine_.clearCache();
    last_cache_stats_ = {};
  }
  const auto stats = cacheStats();
  safeInvokeOnWindow([this, stats] {
    auto status = window_.global<PipelineState>().get_pipeline_status();
    status.cache_hits = static_cast<int>(stats.hits);
    status.cached_entries = static_cast<int>(stats.cached_entries);
    status.status_message = "Cache cleared";
    window_.global<PipelineState>().set_pipeline_status(status);
  });
}

bool PipelineController::saveSession(const std::filesystem::path &file_path) {
  std::string err;
  {
    const std::scoped_lock lock(mutex_);
    const auto res = pipeline::PipelineSerializer::saveToFile(file_path, engine_, source_path_,
                                                              active_frame_index_);
    if (!res.has_value()) {
      err = res.error();
    }
  }
  if (!err.empty()) {
    syncStatusToWindow(false, 0U, 0U, 0U, 0U, "Save failed: " + err);
    return false;
  }
  safeInvokeOnWindow([this, name = file_path.filename().string()] {
    auto status = window_.global<PipelineState>().get_pipeline_status();
    status.status_message = slint::SharedString("Saved " + name);
    window_.global<PipelineState>().set_pipeline_status(status);
  });
  return true;
}

bool PipelineController::loadSession(const std::filesystem::path &file_path) {
  auto loaded = pipeline::PipelineSerializer::loadFromFile(file_path);
  if (!loaded.has_value()) {
    syncStatusToWindow(false, 0U, 0U, 0U, 0U, "Load failed: " + loaded.error());
    return false;
  }
  {
    const std::scoped_lock lock(mutex_);
    undo_stack_.clear();
    redo_stack_.clear();
    engine_.clearModifiers();
    for (auto &mod : loaded->modifiers) {
      engine_.append(std::move(mod));
    }
    scheduleEvaluationLocked(true);
  }
  syncModifiersToWindow();
  return true;
}

std::size_t PipelineController::modifierCount() const {
  const std::scoped_lock lock(mutex_);
  return engine_.modifierCount();
}

pipeline::PipelineCacheStats PipelineController::cacheStats() const {
  const std::scoped_lock lock(mutex_);
  return last_cache_stats_;
}

pipeline::PipelineState PipelineController::evaluateNow() {
  core::Cell cell_copy;
  std::shared_ptr<const core::Trajectory> traj_copy;
  std::size_t frame_idx = 0U;
  std::uint64_t src_id = 0U;
  std::string stack_json;
  {
    const std::scoped_lock lock(mutex_);
    cell_copy = source_cell_;
    traj_copy = source_trajectory_;
    frame_idx = active_frame_index_;
    src_id = source_id_counter_;
    stack_json = pipeline::PipelineSerializer::toJson(engine_, source_path_, active_frame_index_);
  }
  if (cell_copy.isEmpty()) {
    return pipeline::PipelineState{};
  }
  std::optional<core::Cell> ref_cell_storage;
  if (traj_copy != nullptr && traj_copy->getFrameCount() > 0U) {
    ref_cell_storage = traj_copy->getFrame(0U);
  }
  const core::Cell *ref_cell = ref_cell_storage.has_value() ? &(*ref_cell_storage) : nullptr;
  const pipeline::EvalContext ctx{
      .frame_index = frame_idx,
      .source_id = src_id,
      .trajectory = traj_copy.get(),
      .reference_cell = ref_cell,
      .analysis_settings = {},
      .progress_callback = nullptr,
  };
  auto cloned = pipeline::PipelineSerializer::fromJson(stack_json);
  pipeline::PipelineState out;
  pipeline::PipelineCacheStats stats{};
  {
    const std::scoped_lock eval_lock(eval_mutex_);
    eval_engine_.clearModifiers();
    if (cloned.has_value()) {
      for (auto &mod : cloned->modifiers) {
        eval_engine_.append(std::move(mod));
      }
    }
    out = eval_engine_.evaluate(cell_copy, ctx);
    stats = eval_engine_.cacheStats();
  }
  {
    const std::scoped_lock lock(mutex_);
    last_cache_stats_ = stats;
  }
  return out;
}

void PipelineController::scheduleEvaluationLocked(bool immediate) {
  constexpr auto K_DEBOUNCE_MS = std::chrono::milliseconds(100);
  ++requested_generation_;
  eval_deadline_ = immediate ? std::chrono::steady_clock::now()
                             : (std::chrono::steady_clock::now() + K_DEBOUNCE_MS);
  eval_pending_ = true;
  cv_.notify_one();
}

bool PipelineController::waitForPendingEvaluation(std::uint64_t &out_generation) {
  std::unique_lock lock(mutex_);
  while (!stop_worker_.load(std::memory_order_relaxed)) {
    if (!eval_pending_) {
      cv_.wait(lock,
               [this] { return stop_worker_.load(std::memory_order_relaxed) || eval_pending_; });
      continue;
    }
    const auto now = std::chrono::steady_clock::now();
    if (now < eval_deadline_) {
      cv_.wait_until(lock, eval_deadline_);
      continue;
    }
    eval_pending_ = false;
    out_generation = requested_generation_;
    return true;
  }
  return false;
}

void PipelineController::workerLoop() {
  while (!stop_worker_.load(std::memory_order_relaxed)) {
    std::uint64_t gen = 0U;
    if (!waitForPendingEvaluation(gen)) {
      break;
    }
    syncStatusToWindow(true, 0U, 0U, 0U, 0U, "Evaluating pipeline...");
    pipeline::PipelineState result;
    try {
      result = evaluateNow();
    } catch (const std::exception &ex) {
      syncStatusToWindow(false, 0U, 0U, 0U, 0U, std::string("Pipeline error: ") + ex.what());
      continue;
    }
    {
      const std::scoped_lock lock(mutex_);
      if (gen < requested_generation_) {
        continue;
      }
      completed_generation_ = gen;
    }
    if (!stop_worker_.load(std::memory_order_relaxed) && !result.cell().isEmpty() &&
        on_state_ready_) {
      on_state_ready_(result);
    }
    const std::size_t atoms = result.cell().atomCount();
    const std::size_t selected = countSelectedAtoms(result.cell());
    const std::size_t mesh_tris = countMeshTriangles(result);
    const std::size_t disloc_segs = result.arrows().size();
    syncStatusToWindow(false, atoms, selected, mesh_tris, disloc_segs, "Up to date");
  }
}

void PipelineController::syncModifiersToWindow() {
  std::vector<PipelineModifierItem> items;
  bool can_undo_now = false;
  bool can_redo_now = false;
  {
    const std::scoped_lock lock(mutex_);
    can_undo_now = !undo_stack_.empty();
    can_redo_now = !redo_stack_.empty();
    items.reserve(engine_.modifierCount());
    for (std::size_t idx = 0U; idx < engine_.modifierCount(); ++idx) {
      if (const auto mod = engine_.modifierAt(idx)) {
        items.push_back(buildModifierItem(static_cast<int>(idx), *mod));
      }
    }
  }
  safeInvokeOnWindow([this, items = std::move(items), can_undo_now, can_redo_now] {
    const auto model = std::make_shared<slint::VectorModel<PipelineModifierItem>>(items);
    const auto &pstate = window_.global<PipelineState>();
    pstate.set_pipeline_modifiers(model);
    pstate.set_can_undo(can_undo_now);
    pstate.set_can_redo(can_redo_now);
  });
}

void PipelineController::syncStatusToWindow(bool evaluating, std::size_t atoms,
                                            std::size_t selected, std::size_t mesh_tris,
                                            std::size_t disloc_segs, const std::string &message) {
  const auto stats = cacheStats();
  safeInvokeOnWindow([this, evaluating, atoms, selected, mesh_tris, disloc_segs, stats, message] {
    PipelineStatusState status{};
    status.evaluating = evaluating;
    status.atom_count = static_cast<int>(atoms);
    status.selected_count = static_cast<int>(selected);
    status.mesh_triangles = static_cast<int>(mesh_tris);
    status.dislocation_segments = static_cast<int>(disloc_segs);
    status.cache_hits = static_cast<int>(stats.hits);
    status.cached_entries = static_cast<int>(stats.cached_entries);
    status.status_message = slint::SharedString(message);
    window_.global<PipelineState>().set_pipeline_status(status);
  });
}

} // namespace correlation::app
