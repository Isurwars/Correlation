/**
 * @file PipelineSerializer.cpp
 * @brief Zero-dependency, non-recursive JSON serializer and deserializer for `.corr` pipeline
 * session files.
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline/PipelineSerializer.hpp"
#include "pipeline/AnalysisModifiers.hpp"
#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/CoreModifiers.hpp"
#include "pipeline/Phase3Modifiers.hpp"
#include "utils/NumberParse.hpp"

#include <array>
#include <cctype>
#include <cerrno>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace correlation::pipeline {

namespace {

// =============================================================================
// Minimal Non-Recursive JSON DOM (flat node arena -> zero recursion!)
// =============================================================================

struct JsonNode {
  enum class Kind : std::uint8_t { Null = 0, Bool, Number, String, Array, Object };
  Kind kind{Kind::Null};
  bool bool_val{false};
  double num_val{0.0};
  std::string str_val;
  std::vector<std::size_t> array_items;
  std::map<std::string, std::size_t> object_items;
};

struct JsonDom {
  std::vector<JsonNode> nodes;

  [[nodiscard]] const JsonNode &at(std::size_t idx) const { return nodes.at(idx); }

  [[nodiscard]] const JsonNode *field(std::size_t obj_idx, const std::string &key) const noexcept {
    if (obj_idx >= nodes.size() || nodes[obj_idx].kind != JsonNode::Kind::Object) {
      return nullptr;
    }
    const auto iter = nodes[obj_idx].object_items.find(key);
    if (iter == nodes[obj_idx].object_items.end()) {
      return nullptr;
    }
    return &nodes[iter->second];
  }

  [[nodiscard]] std::optional<std::size_t> fieldIdx(std::size_t obj_idx,
                                                    const std::string &key) const noexcept {
    if (obj_idx >= nodes.size() || nodes[obj_idx].kind != JsonNode::Kind::Object) {
      return std::nullopt;
    }
    const auto iter = nodes[obj_idx].object_items.find(key);
    if (iter == nodes[obj_idx].object_items.end()) {
      return std::nullopt;
    }
    return iter->second;
  }

  [[nodiscard]] std::string getString(std::size_t obj_idx, const std::string &key,
                                      std::string fallback = {}) const {
    if (const auto *node = field(obj_idx, key);
        node != nullptr && node->kind == JsonNode::Kind::String) {
      return node->str_val;
    }
    return fallback;
  }

  [[nodiscard]] double getDouble(std::size_t obj_idx, const std::string &key,
                                 double fallback = 0.0) const noexcept {
    if (const auto *node = field(obj_idx, key);
        node != nullptr && node->kind == JsonNode::Kind::Number) {
      return node->num_val;
    }
    return fallback;
  }

  [[nodiscard]] float getFloat(std::size_t obj_idx, const std::string &key,
                               float fallback = 0.0F) const noexcept {
    return static_cast<float>(getDouble(obj_idx, key, static_cast<double>(fallback)));
  }

  [[nodiscard]] bool getBool(std::size_t obj_idx, const std::string &key,
                             bool fallback = false) const noexcept {
    if (const auto *node = field(obj_idx, key);
        node != nullptr && node->kind == JsonNode::Kind::Bool) {
      return node->bool_val;
    }
    return fallback;
  }

  [[nodiscard]] std::size_t getSizeT(std::size_t obj_idx, const std::string &key,
                                     std::size_t fallback = 0U) const noexcept {
    const double val = getDouble(obj_idx, key, static_cast<double>(fallback));
    constexpr double MAX_SAFE_SIZE_T = 9007199254740992.0; // 2^53 exact integer bound in IEEE-754 double
    if (!std::isfinite(val) || val < 0.0 || val > MAX_SAFE_SIZE_T) {
      return fallback;
    }
    return static_cast<std::size_t>(val);
  }

  [[nodiscard]] std::array<double, 3> getVec3d(std::size_t obj_idx, const std::string &key,
                                               std::array<double, 3> fallback) const noexcept {
    const auto *node = field(obj_idx, key);
    if (node == nullptr || node->kind != JsonNode::Kind::Array || node->array_items.size() < 3U) {
      return fallback;
    }
    std::array<double, 3> out{};
    for (std::size_t idx = 0U; idx < 3U; ++idx) {
      const std::size_t item_idx = node->array_items[idx];
      if (item_idx >= nodes.size() || nodes[item_idx].kind != JsonNode::Kind::Number ||
          !std::isfinite(nodes[item_idx].num_val)) {
        return fallback;
      }
      out.at(idx) = nodes[item_idx].num_val;
    }
    return out;
  }

  [[nodiscard]] std::array<float, 3> getVec3f(std::size_t obj_idx, const std::string &key,
                                              std::array<float, 3> fallback) const noexcept {
    const auto vec_d = getVec3d(obj_idx, key,
                                {static_cast<double>(fallback[0]), static_cast<double>(fallback[1]),
                                 static_cast<double>(fallback[2])});
    return {
        static_cast<float>(vec_d[0]),
        static_cast<float>(vec_d[1]),
        static_cast<float>(vec_d[2]),
    };
  }
};

void skipWhitespace(std::string_view src, std::size_t &pos) noexcept {
  while (pos < src.size() && std::isspace(static_cast<unsigned char>(src[pos])) != 0) {
    ++pos;
  }
}

[[nodiscard]] std::expected<std::string, std::string> parseJsonString(std::string_view src,
                                                                      std::size_t &pos) {
  if (pos >= src.size() || src[pos] != '"') {
    return std::unexpected("Expected '\"' at position " + std::to_string(pos));
  }
  ++pos;
  std::string out;
  while (pos < src.size()) {
    const char ch_val = src[pos++];
    if (ch_val == '"') {
      return out;
    }
    if (ch_val == '\\') {
      if (pos >= src.size()) {
        return std::unexpected("Unterminated escape sequence in JSON string");
      }
      const char esc = src[pos++];
      switch (esc) {
      case 'n':
        out.push_back('\n');
        break;
      case 'r':
        out.push_back('\r');
        break;
      case 't':
        out.push_back('\t');
        break;
      default:
        out.push_back(esc);
        break;
      }
      continue;
    }
    out.push_back(ch_val);
  }
  return std::unexpected("Unterminated JSON string");
}

struct ParseFrame {
  std::size_t node_idx{0U};
  bool is_object{false};
  bool expect_key{false};
  bool expect_value{false};
};

[[nodiscard]] std::expected<std::size_t, std::string>
parsePrimitiveOrContainer(std::string_view src, std::size_t &pos, JsonDom &dom,
                          std::vector<ParseFrame> &stack) {
  skipWhitespace(src, pos);
  if (pos >= src.size()) {
    return std::unexpected("Unexpected end of JSON input");
  }
  const char cur = src[pos];
  const std::size_t node_idx = dom.nodes.size();
  dom.nodes.emplace_back();

  if (cur == '{') {
    ++pos;
    dom.nodes[node_idx].kind = JsonNode::Kind::Object;
    stack.push_back({.node_idx = node_idx, .is_object = true, .expect_key = true});
    return node_idx;
  }
  if (cur == '[') {
    ++pos;
    dom.nodes[node_idx].kind = JsonNode::Kind::Array;
    stack.push_back({.node_idx = node_idx, .is_object = false, .expect_value = true});
    return node_idx;
  }
  if (cur == '"') {
    auto str = parseJsonString(src, pos);
    if (!str.has_value()) {
      return std::unexpected(str.error());
    }
    dom.nodes[node_idx].kind = JsonNode::Kind::String;
    dom.nodes[node_idx].str_val = std::move(*str);
    return node_idx;
  }
  if (src.substr(pos, 4U) == "true") {
    pos += 4U;
    dom.nodes[node_idx].kind = JsonNode::Kind::Bool;
    dom.nodes[node_idx].bool_val = true;
    return node_idx;
  }
  if (src.substr(pos, 5U) == "false") {
    pos += 5U;
    dom.nodes[node_idx].kind = JsonNode::Kind::Bool;
    dom.nodes[node_idx].bool_val = false;
    return node_idx;
  }
  if (src.substr(pos, 4U) == "null") {
    pos += 4U;
    dom.nodes[node_idx].kind = JsonNode::Kind::Null;
    return node_idx;
  }

  std::size_t scan = pos;
  if (scan < src.size() && (src[scan] == '-' || src[scan] == '+')) {
    ++scan;
  }
  while (scan < src.size()) {
    const char chr = src[scan];
    const bool is_num_char = std::isdigit(static_cast<unsigned char>(chr)) != 0 || chr == '.' ||
                             chr == 'e' || chr == 'E' ||
                             ((chr == '+' || chr == '-') && scan > pos &&
                              (src[scan - 1U] == 'e' || src[scan - 1U] == 'E'));
    if (!is_num_char) {
      break;
    }
    ++scan;
  }
  if (scan == pos) {
    return std::unexpected("Invalid JSON token at position " + std::to_string(pos));
  }
  const std::string num_buf(src.substr(pos, scan - pos));
  errno = 0;
  char *end_ptr = nullptr;
  const double num = std::strtod(num_buf.c_str(), &end_ptr);
  if (errno != 0 || end_ptr == num_buf.c_str()) {
    return std::unexpected("Invalid JSON token at position " + std::to_string(pos));
  }
  pos += static_cast<std::size_t>(end_ptr - num_buf.c_str());
  dom.nodes[node_idx].kind = JsonNode::Kind::Number;
  dom.nodes[node_idx].num_val = num;
  return node_idx;
}

[[nodiscard]] std::expected<void, std::string> stepObjectFrame(std::string_view src,
                                                               std::size_t &pos, JsonDom &dom,
                                                               std::vector<ParseFrame> &stack) {
  skipWhitespace(src, pos);
  if (pos >= src.size()) {
    return std::unexpected("Unterminated JSON object");
  }
  auto &frame = stack.back();
  if (src[pos] == '}') {
    ++pos;
    stack.pop_back();
    return {};
  }
  if (!frame.expect_key) {
    if (src[pos] != ',') {
      return std::unexpected("Expected ',' or '}' in JSON object at position " +
                             std::to_string(pos));
    }
    ++pos;
    skipWhitespace(src, pos);
  }
  auto key = parseJsonString(src, pos);
  if (!key.has_value()) {
    return std::unexpected(key.error());
  }
  skipWhitespace(src, pos);
  if (pos >= src.size() || src[pos] != ':') {
    return std::unexpected("Expected ':' after object key at position " + std::to_string(pos));
  }
  ++pos;
  frame.expect_key = false;
  const std::size_t parent_idx = frame.node_idx;
  std::string key_str = std::move(*key);
  auto child = parsePrimitiveOrContainer(src, pos, dom, stack);
  if (!child.has_value()) {
    return std::unexpected(child.error());
  }
  dom.nodes[parent_idx].object_items.insert_or_assign(std::move(key_str), *child);
  return {};
}

[[nodiscard]] std::expected<void, std::string> stepArrayFrame(std::string_view src,
                                                              std::size_t &pos, JsonDom &dom,
                                                              std::vector<ParseFrame> &stack) {
  skipWhitespace(src, pos);
  if (pos >= src.size()) {
    return std::unexpected("Unterminated JSON array");
  }
  auto &frame = stack.back();
  if (src[pos] == ']') {
    ++pos;
    stack.pop_back();
    return {};
  }
  if (!frame.expect_value) {
    if (src[pos] != ',') {
      return std::unexpected("Expected ',' or ']' in JSON array at position " +
                             std::to_string(pos));
    }
    ++pos;
  }
  frame.expect_value = false;
  const std::size_t parent_idx = frame.node_idx;
  auto child = parsePrimitiveOrContainer(src, pos, dom, stack);
  if (!child.has_value()) {
    return std::unexpected(child.error());
  }
  dom.nodes[parent_idx].array_items.push_back(*child);
  return {};
}

[[nodiscard]] std::expected<JsonDom, std::string> parseJsonDom(std::string_view src) {
  JsonDom dom;
  std::vector<ParseFrame> stack;
  std::size_t pos = 0U;
  auto root = parsePrimitiveOrContainer(src, pos, dom, stack);
  if (!root.has_value()) {
    return std::unexpected(root.error());
  }
  while (!stack.empty()) {
    const auto res = stack.back().is_object ? stepObjectFrame(src, pos, dom, stack)
                                            : stepArrayFrame(src, pos, dom, stack);
    if (!res.has_value()) {
      return std::unexpected(res.error());
    }
  }
  skipWhitespace(src, pos);
  if (pos != src.size()) {
    return std::unexpected("Trailing characters after JSON root at position " +
                           std::to_string(pos));
  }
  return dom;
}

// =============================================================================
// JSON Writer Helpers
// =============================================================================

[[nodiscard]] std::string escapeJsonString(std::string_view text) {
  std::string out;
  out.reserve(text.size() + 2U);
  out.push_back('"');
  for (const char ch_val : text) {
    if (ch_val == '"') {
      out += "\\\"";
    } else if (ch_val == '\\') {
      out += "\\\\";
    } else if (ch_val == '\n') {
      out += "\\n";
    } else if (ch_val == '\r') {
      out += "\\r";
    } else if (ch_val == '\t') {
      out += "\\t";
    } else {
      out.push_back(ch_val);
    }
  }
  out.push_back('"');
  return out;
}

void writeVec3d(std::ostringstream &oss, const std::array<double, 3> &vec) {
  oss << "[" << vec[0] << ", " << vec[1] << ", " << vec[2] << "]";
}

void writeVec3f(std::ostringstream &oss, const std::array<float, 3> &vec) {
  oss << "[" << vec[0] << ", " << vec[1] << ", " << vec[2] << "]";
}

void writeCalculatorParams(const IModifier &mod, std::ostringstream &oss) {
  if (const auto *gen = dynamic_cast<const GenericCalculatorModifier *>(&mod)) {
    oss << "\"calculator_name\": " << escapeJsonString(gen->calculatorName());
  } else if (const auto *csp = dynamic_cast<const CSPModifier *>(&mod)) {
    oss << "\"num_neighbors\": " << csp->params().num_neighbors
        << ", \"num_bins\": " << csp->params().num_bins
        << ", \"max_domain\": " << static_cast<double>(csp->params().max_domain);
  } else if (const auto *strain = dynamic_cast<const AtomicStrainModifier *>(&mod)) {
    oss << "\"cutoff\": " << static_cast<double>(strain->params().cutoff)
        << ", \"use_affine_mapping\": " << (strain->params().use_affine_mapping ? "true" : "false");
  } else if (const auto *ws_mod = dynamic_cast<const WignerSeitzModifier *>(&mod)) {
    oss << "\"use_affine_mapping\": " << (ws_mod->params().use_affine_mapping ? "true" : "false");
  } else if (const auto *ptm = dynamic_cast<const PTMModifier *>(&mod)) {
    oss << "\"rmsd_cutoff\": " << ptm->params().rmsd_cutoff
        << ", \"enable_fcc\": " << (ptm->params().enable_fcc ? "true" : "false")
        << ", \"enable_hcp\": " << (ptm->params().enable_hcp ? "true" : "false")
        << ", \"enable_bcc\": " << (ptm->params().enable_bcc ? "true" : "false")
        << ", \"ipf_axis\": ";
    writeVec3f(oss, ptm->params().ipf_axis);
  } else if (const auto *grain = dynamic_cast<const GrainSegmentationModifier *>(&mod)) {
    oss << "\"neighbor_cutoff\": " << grain->params().neighbor_cutoff
        << ", \"misorientation_deg\": " << grain->params().misorientation_deg
        << ", \"min_grain_size\": " << grain->params().min_grain_size;
  } else if (const auto *surf = dynamic_cast<const SurfaceMeshModifier *>(&mod)) {
    oss << "\"mode\": " << static_cast<int>(surf->params().mode)
        << ", \"probe_gas\": " << static_cast<int>(surf->params().probe_gas)
        << ", \"probe_radius\": " << surf->params().probe_radius
        << ", \"grid_spacing\": " << surf->params().grid_spacing
        << ", \"max_grid_dim\": " << surf->params().max_grid_dim
        << ", \"extract_mesh\": " << (surf->params().extract_mesh ? "true" : "false");
  } else if (const auto *porous = dynamic_cast<const PorousAnalyzerModifier *>(&mod)) {
    oss << "\"probe_gas\": " << static_cast<int>(porous->params().probe_gas)
        << ", \"probe_radius\": " << porous->params().probe_radius
        << ", \"grid_spacing\": " << porous->params().grid_spacing
        << ", \"max_grid_dim\": " << porous->params().max_grid_dim
        << ", \"psd_bins\": " << porous->params().psd_bins
        << ", \"compute_psd\": " << (porous->params().compute_psd ? "true" : "false")
        << ", \"compute_tortuosity\": " << (porous->params().compute_tortuosity ? "true" : "false");
  } else if (const auto *dxa = dynamic_cast<const DXAModifier *>(&mod)) {
    oss << "\"crystal_structure\": " << static_cast<int>(dxa->params().crystal_structure)
        << ", \"ptm_rmsd_cutoff\": " << dxa->params().ptm_rmsd_cutoff
        << ", \"max_trial_circuit_size\": " << dxa->params().max_trial_circuit_size
        << ", \"tube_radius\": " << dxa->params().tube_radius;
  }
}

void writeSelectionAndColorParams(const IModifier &mod, std::ostringstream &oss) {
  if (const auto *expr = dynamic_cast<const ExpressionSelectionModifier *>(&mod)) {
    oss << "\"expression\": " << escapeJsonString(expr->expression());
  } else if (const auto *sel_type = dynamic_cast<const SelectTypeModifier *>(&mod)) {
    oss << "\"element_symbols\": [";
    const auto &syms = sel_type->elementSymbols();
    for (std::size_t idx = 0U; idx < syms.size(); ++idx) {
      if (idx > 0U) {
        oss << ", ";
      }
      oss << escapeJsonString(syms[idx]);
    }
    oss << "]";
  } else if (const auto *expand = dynamic_cast<const ExpandSelectionModifier *>(&mod)) {
    oss << "\"cutoff_radius\": " << expand->cutoffRadius()
        << ", \"num_iterations\": " << expand->numIterations();
  } else if (const auto *comp = dynamic_cast<const ComputePropertyModifier *>(&mod)) {
    oss << "\"output_property\": " << escapeJsonString(comp->outputProperty())
        << ", \"expression\": " << escapeJsonString(comp->expression())
        << ", \"only_selected\": " << (comp->onlySelected() ? "true" : "false");
  } else if (const auto *color = dynamic_cast<const ColorCodingModifier *>(&mod)) {
    oss << "\"source_property\": " << escapeJsonString(color->params().source_property)
        << ", \"component\": " << color->params().component
        << ", \"min_value\": " << color->params().min_value
        << ", \"max_value\": " << color->params().max_value
        << ", \"auto_range\": " << (color->params().auto_range ? "true" : "false")
        << ", \"colormap\": " << escapeJsonString(color->params().colormap);
  } else if (const auto *assign = dynamic_cast<const AssignColorModifier *>(&mod)) {
    oss << "\"color\": ";
    writeVec3f(oss, assign->color());
    oss << ", \"only_selected\": " << (assign->onlySelected() ? "true" : "false");
  } else if (const auto *freeze = dynamic_cast<const FreezePropertyModifier *>(&mod)) {
    oss << "\"source_property\": " << escapeJsonString(freeze->sourceProperty())
        << ", \"destination_property\": " << escapeJsonString(freeze->destinationProperty());
  }
}

void writeGeometryModifierParams(const IModifier &mod, std::ostringstream &oss) {
  if (const auto *aff = dynamic_cast<const AffineTransformModifier *>(&mod)) {
    oss << "\"row0\": ";
    writeVec3d(oss, aff->params().matrix[0]);
    oss << ", \"row1\": ";
    writeVec3d(oss, aff->params().matrix[1]);
    oss << ", \"row2\": ";
    writeVec3d(oss, aff->params().matrix[2]);
    oss << ", \"translation\": ";
    writeVec3d(oss, aff->params().translation);
    oss << ", \"transform_atoms\": " << (aff->params().transform_atoms ? "true" : "false")
        << ", \"transform_box\": " << (aff->params().transform_box ? "true" : "false")
        << ", \"only_selected\": " << (aff->params().only_selected ? "true" : "false");
  } else if (const auto *rep = dynamic_cast<const ReplicateModifier *>(&mod)) {
    oss << "\"nx\": " << rep->repX() << ", \"ny\": " << rep->repY() << ", \"nz\": " << rep->repZ();
  } else if (const auto *wrap = dynamic_cast<const WrapUnwrapPBCModifier *>(&mod)) {
    oss << "\"mode\": " << static_cast<int>(wrap->mode());
  } else if (const auto *slice = dynamic_cast<const SlicePlaneModifier *>(&mod)) {
    oss << "\"enabled\": " << (slice->config().enabled ? "true" : "false") << ", \"normal\": ";
    writeVec3f(
        oss, {slice->config().normal.x(), slice->config().normal.y(), slice->config().normal.z()});
    oss << ", \"offset\": " << slice->config().offset
        << ", \"slab_width\": " << slice->config().slab_width
        << ", \"invert\": " << (slice->config().invert ? "true" : "false")
        << ", \"delete_outside\": " << (slice->deleteOutside() ? "true" : "false");
  }
}

void writePhase3ModifierParams(const IModifier &mod, std::ostringstream &oss) {
  if (const auto *smooth = dynamic_cast<const SmoothTrajectoryModifier *>(&mod)) {
    oss << "\"window_size\": " << smooth->params().window_size
        << ", \"use_pbc\": " << (smooth->params().use_pbc ? "true" : "false");
  } else if (const auto *coord = dynamic_cast<const CoordinationAnalysisModifier *>(&mod)) {
    oss << "\"cutoff\": " << coord->params().cutoff
        << ", \"num_bins\": " << coord->params().num_bins
        << ", \"table_name\": " << escapeJsonString(coord->params().table_name);
  } else if (const auto *lines = dynamic_cast<const TrajectoryLinesModifier *>(&mod)) {
    oss << "\"start_frame\": " << lines->params().start_frame
        << ", \"end_frame\": " << lines->params().end_frame
        << ", \"stride\": " << lines->params().stride
        << ", \"only_selected\": " << (lines->params().only_selected ? "true" : "false")
        << ", \"tube_radius\": " << lines->params().tube_radius;
  } else if (const auto *manual = dynamic_cast<const ManualSelectionModifier *>(&mod)) {
    oss << "\"atom_indices\": [";
    const auto &indices = manual->atomIndices();
    for (std::size_t pos = 0U; pos < indices.size(); ++pos) {
      if (pos > 0U) {
        oss << ", ";
      }
      oss << indices[pos];
    }
    oss << "]";
  }
}

void writeTopologyAnalysisParams(const IModifier &mod, std::ostringstream &oss) {
  if (const auto *voro = dynamic_cast<const VoronoiAnalysisModifier *>(&mod)) {
    oss << "\"use_radical\": " << (voro->params().use_radical ? "true" : "false")
        << ", \"table_name\": " << escapeJsonString(voro->params().table_name);
  } else if (const auto *clus = dynamic_cast<const ClusterAnalysisModifier *>(&mod)) {
    oss << "\"cutoff\": " << clus->params().cutoff
        << ", \"sort_by_size\": " << (clus->params().sort_by_size ? "true" : "false")
        << ", \"only_selected\": " << (clus->params().only_selected ? "true" : "false")
        << ", \"table_name\": " << escapeJsonString(clus->params().table_name);
  } else {
    writePhase3ModifierParams(mod, oss);
  }
}

void writeAnalysisModifierParams(const IModifier &mod, std::ostringstream &oss) {
  if (const auto *disp = dynamic_cast<const DisplacementVectorsModifier *>(&mod)) {
    oss << "\"reference_frame\": " << disp->params().reference_frame
        << ", \"use_pbc\": " << (disp->params().use_pbc ? "true" : "false")
        << ", \"affine_mapping\": " << (disp->params().affine_mapping ? "true" : "false")
        << ", \"emit_arrows\": " << (disp->params().emit_arrows ? "true" : "false")
        << ", \"arrow_scale\": " << disp->params().arrow_scale
        << ", \"min_magnitude\": " << disp->params().min_magnitude;
  } else if (const auto *bonds = dynamic_cast<const CreateBondsModifier *>(&mod)) {
    oss << "\"uniform_cutoff\": " << bonds->params().uniform_cutoff
        << ", \"use_element_radii\": " << (bonds->params().use_element_radii ? "true" : "false")
        << ", \"radius_scale\": " << bonds->params().radius_scale;
  } else if (const auto *hist = dynamic_cast<const HistogramModifier *>(&mod)) {
    oss << "\"property_name\": " << escapeJsonString(hist->params().property_name)
        << ", \"component\": " << hist->params().component
        << ", \"num_bins\": " << hist->params().num_bins
        << ", \"fix_range\": " << (hist->params().fix_range ? "true" : "false")
        << ", \"range_min\": " << hist->params().range_min
        << ", \"range_max\": " << hist->params().range_max
        << ", \"only_selected\": " << (hist->params().only_selected ? "true" : "false")
        << ", \"table_name\": " << escapeJsonString(hist->params().table_name);
  } else if (const auto *sbin = dynamic_cast<const SpatialBinningModifier *>(&mod)) {
    oss << "\"property_name\": " << escapeJsonString(sbin->params().property_name)
        << ", \"component\": " << sbin->params().component << ", \"axis\": " << sbin->params().axis
        << ", \"num_bins\": " << sbin->params().num_bins
        << ", \"table_name\": " << escapeJsonString(sbin->params().table_name);
  } else if (const auto *tavg = dynamic_cast<const TimeAveragingModifier *>(&mod)) {
    oss << "\"property_name\": " << escapeJsonString(tavg->params().property_name)
        << ", \"start_frame\": " << tavg->params().start_frame
        << ", \"end_frame\": " << tavg->params().end_frame
        << ", \"stride\": " << tavg->params().stride
        << ", \"output_property\": " << escapeJsonString(tavg->params().output_property);
  } else if (const auto *tser = dynamic_cast<const TimeSeriesModifier *>(&mod)) {
    oss << "\"quantity\": " << escapeJsonString(tser->params().quantity)
        << ", \"start_frame\": " << tser->params().start_frame
        << ", \"end_frame\": " << tser->params().end_frame
        << ", \"stride\": " << tser->params().stride
        << ", \"table_name\": " << escapeJsonString(tser->params().table_name);
  } else {
    writeTopologyAnalysisParams(mod, oss);
  }
}

[[nodiscard]] std::shared_ptr<IModifier>
deserializeCalculatorModifier(std::string_view type_id, const JsonDom &dom, std::size_t p_idx) {
  if (type_id == "calculator.generic") {
    return std::make_shared<GenericCalculatorModifier>(dom.getString(p_idx, "calculator_name"));
  }
  if (type_id == "calculator.csp") {
    calculators::CSPParams params;
    params.num_neighbors = dom.getSizeT(p_idx, "num_neighbors", 12U);
    params.num_bins = dom.getSizeT(p_idx, "num_bins", 100U);
    params.max_domain = static_cast<real_t>(dom.getDouble(p_idx, "max_domain", 25.0));
    return std::make_shared<CSPModifier>(params);
  }
  if (type_id == "calculator.ackland_jones") {
    return std::make_shared<AcklandJonesModifier>();
  }
  if (type_id == "calculator.diamond_id") {
    return std::make_shared<DiamondIDModifier>();
  }
  if (type_id == "calculator.atomic_strain") {
    calculators::AtomicStrainParams params;
    params.cutoff = static_cast<real_t>(dom.getDouble(p_idx, "cutoff", 3.5));
    params.use_affine_mapping = dom.getBool(p_idx, "use_affine_mapping", false);
    return std::make_shared<AtomicStrainModifier>(params);
  }
  if (type_id == "calculator.wigner_seitz") {
    calculators::WignerSeitzParams params;
    params.use_affine_mapping = dom.getBool(p_idx, "use_affine_mapping", false);
    return std::make_shared<WignerSeitzModifier>(params);
  }
  if (type_id == "calculator.ptm") {
    calculators::PTMParams params;
    params.rmsd_cutoff = dom.getFloat(p_idx, "rmsd_cutoff", 0.12F);
    params.enable_fcc = dom.getBool(p_idx, "enable_fcc", true);
    params.enable_hcp = dom.getBool(p_idx, "enable_hcp", true);
    params.enable_bcc = dom.getBool(p_idx, "enable_bcc", true);
    params.ipf_axis = dom.getVec3f(p_idx, "ipf_axis", {0.0F, 0.0F, 1.0F});
    return std::make_shared<PTMModifier>(params);
  }
  if (type_id == "calculator.grain_segmentation") {
    calculators::GrainSegmentationParams params;
    params.neighbor_cutoff = dom.getFloat(p_idx, "neighbor_cutoff", 3.5F);
    params.misorientation_deg = dom.getFloat(p_idx, "misorientation_deg", 5.0F);
    params.min_grain_size = dom.getSizeT(p_idx, "min_grain_size", 10U);
    return std::make_shared<GrainSegmentationModifier>(params);
  }
  if (type_id == "calculator.surface_mesh") {
    calculators::SurfaceMeshParams params;
    params.mode = static_cast<calculators::SurfaceMeshMode>(dom.getSizeT(p_idx, "mode", 0U));
    params.probe_gas = static_cast<calculators::ProbeGas>(dom.getSizeT(p_idx, "probe_gas", 0U));
    params.probe_radius = dom.getFloat(p_idx, "probe_radius", 1.28F);
    params.grid_spacing = dom.getFloat(p_idx, "grid_spacing", 0.35F);
    params.max_grid_dim = dom.getSizeT(p_idx, "max_grid_dim", 96U);
    params.extract_mesh = dom.getBool(p_idx, "extract_mesh", true);
    return std::make_shared<SurfaceMeshModifier>(std::move(params));
  }
  if (type_id == "calculator.porous") {
    calculators::PorousAnalysisParams params;
    params.probe_gas = static_cast<calculators::ProbeGas>(dom.getSizeT(p_idx, "probe_gas", 0U));
    params.probe_radius = dom.getFloat(p_idx, "probe_radius", 1.28F);
    params.grid_spacing = dom.getFloat(p_idx, "grid_spacing", 0.35F);
    params.max_grid_dim = dom.getSizeT(p_idx, "max_grid_dim", 64U);
    params.psd_bins = dom.getSizeT(p_idx, "psd_bins", 40U);
    params.compute_psd = dom.getBool(p_idx, "compute_psd", true);
    params.compute_tortuosity = dom.getBool(p_idx, "compute_tortuosity", true);
    return std::make_shared<PorousAnalyzerModifier>(std::move(params));
  }
  if (type_id == "calculator.dxa") {
    calculators::DXAParams params;
    params.crystal_structure =
        static_cast<calculators::DXACrystalStructure>(dom.getSizeT(p_idx, "crystal_structure", 0U));
    params.ptm_rmsd_cutoff = dom.getFloat(p_idx, "ptm_rmsd_cutoff", 0.14F);
    params.max_trial_circuit_size = dom.getSizeT(p_idx, "max_trial_circuit_size", 20U);
    params.tube_radius = dom.getFloat(p_idx, "tube_radius", 0.35F);
    return std::make_shared<DXAModifier>(params);
  }
  return nullptr;
}

[[nodiscard]] std::shared_ptr<IModifier>
deserializeCoreModifier(std::string_view type_id, const JsonDom &dom, std::size_t p_idx) {
  if (type_id == "modifier.expression_selection") {
    return std::make_shared<ExpressionSelectionModifier>(
        dom.getString(p_idx, "expression", "true"));
  }
  if (type_id == "modifier.select_type") {
    std::vector<std::string> syms;
    if (const auto *arr = dom.field(p_idx, "element_symbols");
        arr != nullptr && arr->kind == JsonNode::Kind::Array) {
      for (const std::size_t item_idx : arr->array_items) {
        if (dom.at(item_idx).kind == JsonNode::Kind::String) {
          syms.push_back(dom.at(item_idx).str_val);
        }
      }
    }
    return std::make_shared<SelectTypeModifier>(std::move(syms));
  }
  if (type_id == "modifier.expand_selection") {
    return std::make_shared<ExpandSelectionModifier>(dom.getDouble(p_idx, "cutoff_radius", 3.2),
                                                     dom.getSizeT(p_idx, "num_iterations", 1U));
  }
  if (type_id == "modifier.invert_selection") {
    return std::make_shared<InvertSelectionModifier>();
  }
  if (type_id == "modifier.delete_selected") {
    return std::make_shared<DeleteSelectedModifier>();
  }
  if (type_id == "modifier.compute_property") {
    return std::make_shared<ComputePropertyModifier>(
        dom.getString(p_idx, "output_property", "computed"),
        dom.getString(p_idx, "expression", "0"), dom.getBool(p_idx, "only_selected", false));
  }
  if (type_id == "modifier.color_coding") {
    ColorCodingParams params;
    params.source_property = dom.getString(p_idx, "source_property", "csp");
    params.component = dom.getSizeT(p_idx, "component", 0U);
    params.min_value = dom.getDouble(p_idx, "min_value", 0.0);
    params.max_value = dom.getDouble(p_idx, "max_value", 1.0);
    params.auto_range = dom.getBool(p_idx, "auto_range", true);
    params.colormap = dom.getString(p_idx, "colormap", "viridis");
    return std::make_shared<ColorCodingModifier>(std::move(params));
  }
  if (type_id == "modifier.assign_color") {
    return std::make_shared<AssignColorModifier>(dom.getVec3f(p_idx, "color", {0.2F, 0.6F, 0.95F}),
                                                 dom.getBool(p_idx, "only_selected", false));
  }
  if (type_id == "modifier.freeze_property") {
    return std::make_shared<FreezePropertyModifier>(
        dom.getString(p_idx, "source_property", "ptm.structure_type"),
        dom.getString(p_idx, "destination_property", ""));
  }
  if (type_id == "modifier.replicate") {
    return std::make_shared<ReplicateModifier>(dom.getSizeT(p_idx, "nx", 1U),
                                               dom.getSizeT(p_idx, "ny", 1U),
                                               dom.getSizeT(p_idx, "nz", 1U));
  }
  if (type_id == "modifier.affine_transform") {
    AffineTransformParams params;
    params.matrix[0] = dom.getVec3d(p_idx, "row0", {1.0, 0.0, 0.0});
    params.matrix[1] = dom.getVec3d(p_idx, "row1", {0.0, 1.0, 0.0});
    params.matrix[2] = dom.getVec3d(p_idx, "row2", {0.0, 0.0, 1.0});
    params.translation = dom.getVec3d(p_idx, "translation", {0.0, 0.0, 0.0});
    params.transform_atoms = dom.getBool(p_idx, "transform_atoms", true);
    params.transform_box = dom.getBool(p_idx, "transform_box", true);
    params.only_selected = dom.getBool(p_idx, "only_selected", false);
    return std::make_shared<AffineTransformModifier>(params);
  }
  if (type_id == "modifier.wrap_unwrap_pbc") {
    return std::make_shared<WrapUnwrapPBCModifier>(
        static_cast<PbcWrapMode>(dom.getSizeT(p_idx, "mode", 0U)));
  }
  if (type_id == "modifier.slice_plane") {
    render3d::SlicePlaneConfig cfg;
    cfg.enabled = dom.getBool(p_idx, "enabled", false);
    const auto norm_v = dom.getVec3f(p_idx, "normal", {0.0F, 0.0F, 1.0F});
    cfg.normal = {norm_v[0], norm_v[1], norm_v[2]};
    cfg.offset = dom.getFloat(p_idx, "offset", 0.0F);
    cfg.slab_width = dom.getFloat(p_idx, "slab_width", 0.0F);
    cfg.invert = dom.getBool(p_idx, "invert", false);
    return std::make_shared<SlicePlaneModifier>(cfg, dom.getBool(p_idx, "delete_outside", false));
  }
  return nullptr;
}

[[nodiscard]] std::shared_ptr<IModifier>
deserializeAnalysisModifier(std::string_view type_id, const JsonDom &dom, std::size_t p_idx) {
  if (type_id == "analysis.displacement_vectors") {
    DisplacementVectorsParams params;
    params.reference_frame = static_cast<int>(dom.getDouble(p_idx, "reference_frame", 0.0));
    params.use_pbc = dom.getBool(p_idx, "use_pbc", true);
    params.affine_mapping = dom.getBool(p_idx, "affine_mapping", false);
    params.emit_arrows = dom.getBool(p_idx, "emit_arrows", true);
    params.arrow_scale = dom.getFloat(p_idx, "arrow_scale", 1.0F);
    params.min_magnitude = dom.getFloat(p_idx, "min_magnitude", 0.0F);
    return std::make_shared<DisplacementVectorsModifier>(params);
  }
  if (type_id == "analysis.create_bonds") {
    CreateBondsParams params;
    params.uniform_cutoff = dom.getDouble(p_idx, "uniform_cutoff", 3.0);
    params.use_element_radii = dom.getBool(p_idx, "use_element_radii", false);
    params.radius_scale = dom.getDouble(p_idx, "radius_scale", 1.2);
    return std::make_shared<CreateBondsModifier>(params);
  }
  if (type_id == "analysis.histogram") {
    HistogramModifierParams params;
    params.property_name = dom.getString(p_idx, "property_name", "Displacement Magnitude");
    params.component = static_cast<int>(dom.getDouble(p_idx, "component", -1.0));
    params.num_bins = static_cast<int>(dom.getDouble(p_idx, "num_bins", 50.0));
    params.fix_range = dom.getBool(p_idx, "fix_range", false);
    params.range_min = dom.getDouble(p_idx, "range_min", 0.0);
    params.range_max = dom.getDouble(p_idx, "range_max", 1.0);
    params.only_selected = dom.getBool(p_idx, "only_selected", false);
    params.table_name = dom.getString(p_idx, "table_name", "histogram");
    return std::make_shared<HistogramModifier>(std::move(params));
  }
  if (type_id == "analysis.spatial_binning") {
    SpatialBinningParams params;
    params.property_name = dom.getString(p_idx, "property_name", "Displacement Magnitude");
    params.component = static_cast<int>(dom.getDouble(p_idx, "component", -1.0));
    params.axis = static_cast<int>(dom.getDouble(p_idx, "axis", 2.0));
    params.num_bins = static_cast<int>(dom.getDouble(p_idx, "num_bins", 20.0));
    params.table_name = dom.getString(p_idx, "table_name", "spatial_binning");
    return std::make_shared<SpatialBinningModifier>(std::move(params));
  }
  if (type_id == "analysis.unwrap_trajectories") {
    return std::make_shared<UnwrapTrajectoriesModifier>();
  }
  if (type_id == "analysis.time_averaging") {
    TimeAveragingParams params;
    params.property_name = dom.getString(p_idx, "property_name", "Energy");
    params.start_frame = static_cast<int>(dom.getDouble(p_idx, "start_frame", 0.0));
    params.end_frame = static_cast<int>(dom.getDouble(p_idx, "end_frame", -1.0));
    params.stride = static_cast<int>(dom.getDouble(p_idx, "stride", 1.0));
    params.output_property = dom.getString(p_idx, "output_property", "TimeAveraged");
    return std::make_shared<TimeAveragingModifier>(std::move(params));
  }
  if (type_id == "analysis.time_series") {
    TimeSeriesParams params;
    params.quantity = dom.getString(p_idx, "quantity", "Energy");
    params.start_frame = static_cast<int>(dom.getDouble(p_idx, "start_frame", 0.0));
    params.end_frame = static_cast<int>(dom.getDouble(p_idx, "end_frame", -1.0));
    params.stride = static_cast<int>(dom.getDouble(p_idx, "stride", 1.0));
    params.table_name = dom.getString(p_idx, "table_name", "time_series");
    return std::make_shared<TimeSeriesModifier>(std::move(params));
  }
  if (type_id == "analysis.voronoi") {
    VoronoiAnalysisParams params;
    params.use_radical = dom.getBool(p_idx, "use_radical", false);
    params.table_name = dom.getString(p_idx, "table_name", "voronoi");
    return std::make_shared<VoronoiAnalysisModifier>(std::move(params));
  }
  if (type_id == "analysis.cluster") {
    ClusterAnalysisParams params;
    params.cutoff = dom.getDouble(p_idx, "cutoff", 3.2);
    params.sort_by_size = dom.getBool(p_idx, "sort_by_size", true);
    params.only_selected = dom.getBool(p_idx, "only_selected", false);
    params.table_name = dom.getString(p_idx, "table_name", "clusters");
    return std::make_shared<ClusterAnalysisModifier>(std::move(params));
  }
  return nullptr;
}

[[nodiscard]] std::shared_ptr<IModifier>
deserializePhase3Modifier(std::string_view type_id, const JsonDom &dom, std::size_t p_idx) {
  if (type_id == "analysis.smooth_trajectory") {
    SmoothTrajectoryParams params;
    params.window_size = static_cast<int>(dom.getDouble(p_idx, "window_size", 3.0));
    params.use_pbc = dom.getBool(p_idx, "use_pbc", true);
    return std::make_shared<SmoothTrajectoryModifier>(params);
  }
  if (type_id == "analysis.coordination_analysis") {
    CoordinationAnalysisParams params;
    params.cutoff = dom.getDouble(p_idx, "cutoff", 3.2);
    params.num_bins = static_cast<int>(dom.getDouble(p_idx, "num_bins", 50.0));
    params.table_name = dom.getString(p_idx, "table_name", "coordination_rdf");
    return std::make_shared<CoordinationAnalysisModifier>(std::move(params));
  }
  if (type_id == "analysis.trajectory_lines") {
    TrajectoryLinesParams params;
    params.start_frame = static_cast<int>(dom.getDouble(p_idx, "start_frame", 0.0));
    params.end_frame = static_cast<int>(dom.getDouble(p_idx, "end_frame", -1.0));
    params.stride = static_cast<int>(dom.getDouble(p_idx, "stride", 1.0));
    params.only_selected = dom.getBool(p_idx, "only_selected", false);
    params.tube_radius = dom.getFloat(p_idx, "tube_radius", 0.05F);
    return std::make_shared<TrajectoryLinesModifier>(params);
  }
  if (type_id == "modifier.manual_selection") {
    std::vector<std::size_t> indices;
    if (const auto *arr = dom.field(p_idx, "atom_indices");
        arr != nullptr && arr->kind == JsonNode::Kind::Array) {
      for (const std::size_t elem_idx : arr->array_items) {
        if (dom.at(elem_idx).kind == JsonNode::Kind::Number && dom.at(elem_idx).num_val >= 0.0) {
          indices.push_back(static_cast<std::size_t>(dom.at(elem_idx).num_val));
        }
      }
    }
    return std::make_shared<ManualSelectionModifier>(std::move(indices));
  }
  return nullptr;
}

void parseEmbeddedScripts(const JsonDom &dom, PipelineSession &session) {
  const auto *scripts_arr = dom.field(0U, "embedded_scripts");
  if (scripts_arr == nullptr || scripts_arr->kind != JsonNode::Kind::Array) {
    return;
  }
  for (const std::size_t s_idx : scripts_arr->array_items) {
    EmbeddedScriptEntry entry{};
    entry.name = dom.getString(s_idx, "name", "Python Script");
    entry.source = dom.getString(s_idx, "source");
    const std::string digest_str = dom.getString(s_idx, "digest_fnv1a64", "0");
    entry.digest_fnv1a64 = correlation::utils::parseInt<std::uint64_t>(digest_str).value_or(0U);
    entry.trusted = false; // Always require explicit user trust after load
    session.embedded_scripts.push_back(std::move(entry));
  }
}

} // namespace

std::string PipelineSerializer::toJson(const PipelineSession &session) {
  std::ostringstream oss;
  oss << std::setprecision(10);
  oss << "{\n";
  oss << "  \"schema_version\": " << session.schema_version << ",\n";
  oss << "  \"source_path\": " << escapeJsonString(session.source_path) << ",\n";
  oss << "  \"frame_index\": " << session.frame_index << ",\n";
  oss << "  \"modifiers\": [\n";
  for (std::size_t idx = 0U; idx < session.modifiers.size(); ++idx) {
    const auto &mod = session.modifiers[idx];
    if (mod == nullptr) {
      continue;
    }
    oss << "    {\"type_id\": " << escapeJsonString(mod->typeId())
        << ", \"enabled\": " << (mod->isEnabled() ? "true" : "false") << ", \"params\": {";
    writeCalculatorParams(*mod, oss);
    writeSelectionAndColorParams(*mod, oss);
    writeGeometryModifierParams(*mod, oss);
    writeAnalysisModifierParams(*mod, oss);
    oss << "}}";
    if (idx + 1U < session.modifiers.size()) {
      oss << ",";
    }
    oss << "\n";
  }
  oss << "  ],\n";
  oss << "  \"embedded_scripts\": [\n";
  for (std::size_t idx = 0U; idx < session.embedded_scripts.size(); ++idx) {
    const auto &script = session.embedded_scripts[idx];
    const std::uint64_t digest =
        script.digest_fnv1a64 != 0U ? script.digest_fnv1a64 : fnv1a64(script.source);
    oss << R"(    {"name": )" << escapeJsonString(script.name) << R"(, "source": )"
        << escapeJsonString(script.source) << R"(, "digest_fnv1a64": ")" << digest
        << R"(", "trusted": false})";
    if (idx + 1U < session.embedded_scripts.size()) {
      oss << ",";
    }
    oss << "\n";
  }
  oss << "  ]\n";
  oss << "}\n";
  return oss.str();
}

std::string PipelineSerializer::toJson(const PipelineEngine &engine, std::string_view source_path,
                                       std::size_t frame_index) {
  PipelineSession session;
  session.source_path = std::string(source_path);
  session.frame_index = frame_index;
  session.modifiers = engine.modifiers();
  return toJson(session);
}

std::expected<PipelineSession, std::string>
PipelineSerializer::fromJson(std::string_view json_text) {
  auto parsed = parseJsonDom(json_text);
  if (!parsed.has_value()) {
    return std::unexpected(parsed.error());
  }
  const JsonDom &dom = *parsed;
  if (dom.nodes.empty() || dom.at(0U).kind != JsonNode::Kind::Object) {
    return std::unexpected("Root of .corr session must be a JSON object");
  }

  PipelineSession session;
  session.schema_version = static_cast<int>(dom.getSizeT(0U, "schema_version", 1U));
  session.source_path = dom.getString(0U, "source_path");
  session.frame_index = dom.getSizeT(0U, "frame_index", 0U);

  if (const auto *mods_arr = dom.field(0U, "modifiers");
      mods_arr != nullptr && mods_arr->kind == JsonNode::Kind::Array) {
    for (const std::size_t m_idx : mods_arr->array_items) {
      const std::string type_id = dom.getString(m_idx, "type_id");
      const bool enabled = dom.getBool(m_idx, "enabled", true);
      const std::size_t p_idx = dom.fieldIdx(m_idx, "params").value_or(m_idx);

      auto mod = deserializeCalculatorModifier(type_id, dom, p_idx);
      if (mod == nullptr) {
        mod = deserializeCoreModifier(type_id, dom, p_idx);
      }
      if (mod == nullptr) {
        mod = deserializeAnalysisModifier(type_id, dom, p_idx);
      }
      if (mod == nullptr) {
        mod = deserializePhase3Modifier(type_id, dom, p_idx);
      }
      if (mod == nullptr) {
        return std::unexpected("Unknown modifier type_id in .corr session: '" + type_id + "'");
      }
      mod->setEnabled(enabled);
      session.modifiers.push_back(std::move(mod));
    }
  }
  parseEmbeddedScripts(dom, session);
  return session;
}

std::expected<void, std::string>
PipelineSerializer::saveToFile(const std::filesystem::path &file_path,
                               const PipelineSession &session) {
  std::ofstream out(file_path, std::ios::binary | std::ios::trunc);
  if (!out) {
    return std::unexpected("Failed to open .corr session file for writing: " + file_path.string());
  }
  out << toJson(session);
  if (!out.good()) {
    return std::unexpected("Failed while writing .corr session file: " + file_path.string());
  }
  return {};
}

std::expected<void, std::string>
PipelineSerializer::saveToFile(const std::filesystem::path &file_path, const PipelineEngine &engine,
                               std::string_view source_path, std::size_t frame_index) {
  PipelineSession session;
  session.source_path = std::string(source_path);
  session.frame_index = frame_index;
  session.modifiers = engine.modifiers();
  return saveToFile(file_path, session);
}

std::expected<PipelineSession, std::string>
PipelineSerializer::loadFromFile(const std::filesystem::path &file_path) {
  const std::ifstream input(file_path, std::ios::binary);
  if (!input) {
    return std::unexpected("Failed to open .corr session file for reading: " + file_path.string());
  }
  std::ostringstream buf;
  buf << input.rdbuf();
  return fromJson(buf.str());
}

} // namespace correlation::pipeline
