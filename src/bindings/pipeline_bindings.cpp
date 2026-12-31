/**
 * @file pipeline_bindings.cpp
 * @brief Pybind11 bindings for correlation::pipeline (PipelineState, IModifier,
 * CalculatorModifierAdapter, and PipelineEngine).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline_bindings.hpp"
#include "pipeline/AnalysisModifiers.hpp"
#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/CoreModifiers.hpp"
#include "pipeline/Phase3Modifiers.hpp"
#include "pipeline/ExpressionVM.hpp"
#include "pipeline/IModifier.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineSerializer.hpp"
#include "pipeline/PipelineState.hpp"
#include "render3d/CameraTimeline.hpp"
#include "render3d/MultiViewportRenderer.hpp"
#include "render3d/PublicationRayTracer.hpp"

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <string>

namespace py = pybind11;
using namespace correlation::pipeline;
using namespace correlation::calculators;
using namespace correlation::core;
using namespace correlation::analysis;

namespace {

/**
 * @class PythonScriptModifier
 * @brief Pybind11 IModifier wrapper invoking a user-supplied Python callable `fn(frame, state)`.
 */
class PythonScriptModifier final : public IModifier {
public:
  explicit PythonScriptModifier(py::function callback, std::string display_name = "Python Script",
                                std::uint64_t version_tag = 0U)
      : callback_(std::move(callback)), name_(std::move(display_name)), version_tag_(version_tag) {}

  ~PythonScriptModifier() noexcept override {
    if (!callback_) {
      return;
    }
    if (Py_IsInitialized() == 0 || Py_IsFinalizing() != 0) {
      static_cast<void>(callback_.release());
      return;
    }
    const PyGILState_STATE gstate = PyGILState_Ensure();
    Py_XDECREF(callback_.release().ptr());
    PyGILState_Release(gstate);
  }

  PythonScriptModifier(const PythonScriptModifier &) = delete;
  PythonScriptModifier &operator=(const PythonScriptModifier &) = delete;
  PythonScriptModifier(PythonScriptModifier &&) = delete;
  PythonScriptModifier &operator=(PythonScriptModifier &&) = delete;

  [[nodiscard]] std::string_view typeId() const noexcept override {
    return "modifier.python_script";
  }
  [[nodiscard]] std::string_view displayName() const noexcept override { return name_; }

  [[nodiscard]] std::uint64_t paramHash() const noexcept override {
    std::uint64_t seed = fnv1a64(typeId());
    seed = hashCombine64(seed, fnv1a64(name_));
    const std::uint64_t tag =
        (version_tag_ != 0U)
            ? version_tag_
            : static_cast<std::uint64_t>(reinterpret_cast<std::uintptr_t>(callback_.ptr()));
    seed = hashCombine64(seed, tag);
    return seed;
  }

  void apply(PipelineState &state, const EvalContext &ctx) const override {
    const py::gil_scoped_acquire gil;
    (void)callback_(ctx.frame_index, py::cast(&state, py::return_value_policy::reference));
  }

private:
  py::function callback_;
  std::string name_;
  std::uint64_t version_tag_{0U};
};

} // namespace

void init_pipeline(py::module_ &mod) {
  py::class_<DataTable>(mod, "DataTable", "Named tabular output from analysis modifiers.")
      .def(py::init<>())
      .def_readonly("title", &DataTable::title)
      .def_readonly("x_label", &DataTable::x_label)
      .def_readonly("y_label", &DataTable::y_label)
      .def_readonly("column_names", &DataTable::column_names)
      .def_readonly("columns", &DataTable::columns)
      .def("row_count", &DataTable::rowCount)
      .def("has_column", &DataTable::hasColumn, py::arg("name"))
      .def(
          "column_view",
          [](const py::object &self_obj, const std::string &name) {
            const auto &self = self_obj.cast<const DataTable &>();
            const auto iter = self.columns.find(name);
            if (iter == self.columns.end()) {
              throw py::key_error("DataTable column not found: " + name);
            }
            const auto &vec = iter->second;
            py::array_t<double> arr(static_cast<py::ssize_t>(vec.size()), vec.data(), self_obj);
            arr.attr("setflags")(py::arg("write") = false);
            return arr;
          },
          py::arg("name"), "Zero-copy read-only float64 NumPy view of a DataTable column.");

  py::class_<PipelineState>(mod, "PipelineState",
                            "Copy-on-Write pipeline snapshot holding Cell, properties, meshes, "
                            "arrows, histograms, data tables, and global attributes.")
      .def(py::init<>())
      .def(py::init<Cell, std::size_t>(), py::arg("cell"), py::arg("frame_index") = 0U)
      .def_property_readonly("frame_index", &PipelineState::frameIndex)
      .def_property_readonly("cell", &PipelineState::cell,
                             py::return_value_policy::reference_internal)
      .def("mutable_cell", &PipelineState::mutableCell, py::return_value_policy::reference_internal)
      .def_property_readonly("mesh_count",
                             [](const PipelineState &state) { return state.meshes().size(); })
      .def_property_readonly("arrow_count",
                             [](const PipelineState &state) { return state.arrows().size(); })
      .def_property_readonly("histograms", &PipelineState::histograms,
                             py::return_value_policy::reference_internal)
      .def_property_readonly("tables", &PipelineState::tables,
                             py::return_value_policy::reference_internal)
      .def("has_table", &PipelineState::hasTable, py::arg("name"))
      .def_property_readonly("attributes", &PipelineState::attributes)
      .def("set_attribute", &PipelineState::setAttribute, py::arg("key"), py::arg("value"))
      .def("has_attribute", &PipelineState::hasAttribute, py::arg("key"));

  py::class_<PipelineCacheStats>(mod, "PipelineCacheStats",
                                 "Prefix LRU cache hit/miss and execution telemetry.")
      .def_readonly("hits", &PipelineCacheStats::hits)
      .def_readonly("misses", &PipelineCacheStats::misses)
      .def_readonly("modifier_executions", &PipelineCacheStats::modifier_executions)
      .def_readonly("cached_entries", &PipelineCacheStats::cached_entries);

  py::class_<IModifier, std::shared_ptr<IModifier>>(mod, "IModifier",
                                                    "Abstract composable pipeline modifier.")
      .def_property_readonly("type_id", &IModifier::typeId)
      .def_property_readonly("display_name", &IModifier::displayName)
      .def_property("enabled", &IModifier::isEnabled, &IModifier::setEnabled)
      .def("param_hash", &IModifier::paramHash);

  py::class_<GenericCalculatorModifier, IModifier, std::shared_ptr<GenericCalculatorModifier>>(
      mod, "GenericCalculatorModifier", "Wraps any CalculatorFactory frame calculator.")
      .def(py::init<std::string>(), py::arg("calculator_name"))
      .def_property_readonly("calculator_name", &GenericCalculatorModifier::calculatorName);

  py::class_<CSPModifier, IModifier, std::shared_ptr<CSPModifier>>(mod, "CSPModifier")
      .def(py::init<CSPParams>(), py::arg("params") = CSPParams())
      .def_property(
          "params", [](CSPModifier &self) -> CSPParams & { return self.params(); },
          [](CSPModifier &self, const CSPParams &val) { self.params() = val; },
          py::return_value_policy::reference_internal);

  py::class_<AcklandJonesModifier, IModifier, std::shared_ptr<AcklandJonesModifier>>(
      mod, "AcklandJonesModifier")
      .def(py::init<>());

  py::class_<DiamondIDModifier, IModifier, std::shared_ptr<DiamondIDModifier>>(mod,
                                                                               "DiamondIDModifier")
      .def(py::init<>());

  py::class_<AtomicStrainModifier, IModifier, std::shared_ptr<AtomicStrainModifier>>(
      mod, "AtomicStrainModifier")
      .def(py::init<AtomicStrainParams>(), py::arg("params") = AtomicStrainParams());

  py::class_<WignerSeitzModifier, IModifier, std::shared_ptr<WignerSeitzModifier>>(
      mod, "WignerSeitzModifier")
      .def(py::init<WignerSeitzParams>(), py::arg("params") = WignerSeitzParams());

  py::class_<PTMModifier, IModifier, std::shared_ptr<PTMModifier>>(mod, "PTMModifier")
      .def(py::init<PTMParams>(), py::arg("params") = PTMParams())
      .def_property(
          "params", [](PTMModifier &self) -> PTMParams & { return self.params(); },
          [](PTMModifier &self, const PTMParams &val) { self.params() = val; },
          py::return_value_policy::reference_internal);

  py::class_<GrainSegmentationModifier, IModifier, std::shared_ptr<GrainSegmentationModifier>>(
      mod, "GrainSegmentationModifier")
      .def(py::init<GrainSegmentationParams>(), py::arg("params") = GrainSegmentationParams());

  py::class_<SurfaceMeshModifier, IModifier, std::shared_ptr<SurfaceMeshModifier>>(
      mod, "SurfaceMeshModifier")
      .def(py::init<SurfaceMeshParams>(), py::arg("params") = SurfaceMeshParams());

  py::class_<PorousAnalyzerModifier, IModifier, std::shared_ptr<PorousAnalyzerModifier>>(
      mod, "PorousAnalyzerModifier")
      .def(py::init<PorousAnalysisParams>(), py::arg("params") = PorousAnalysisParams());

  py::class_<DXAModifier, IModifier, std::shared_ptr<DXAModifier>>(mod, "DXAModifier")
      .def(py::init<DXAParams>(), py::arg("params") = DXAParams());

  py::class_<ExpressionSelectionModifier, IModifier, std::shared_ptr<ExpressionSelectionModifier>>(
      mod, "ExpressionSelectionModifier")
      .def(py::init<std::string>(), py::arg("expression") = "true")
      .def_property("expression", &ExpressionSelectionModifier::expression,
                    &ExpressionSelectionModifier::setExpression);

  py::class_<SelectTypeModifier, IModifier, std::shared_ptr<SelectTypeModifier>>(
      mod, "SelectTypeModifier")
      .def(py::init<std::vector<std::string>>(),
           py::arg("element_symbols") = std::vector<std::string>{})
      .def_property("element_symbols", &SelectTypeModifier::elementSymbols,
                    &SelectTypeModifier::setElementSymbols);

  py::class_<ExpandSelectionModifier, IModifier, std::shared_ptr<ExpandSelectionModifier>>(
      mod, "ExpandSelectionModifier")
      .def(py::init<double, std::size_t>(), py::arg("cutoff_radius") = 3.2,
           py::arg("num_iterations") = 1U);

  py::class_<InvertSelectionModifier, IModifier, std::shared_ptr<InvertSelectionModifier>>(
      mod, "InvertSelectionModifier")
      .def(py::init<>());

  py::class_<DeleteSelectedModifier, IModifier, std::shared_ptr<DeleteSelectedModifier>>(
      mod, "DeleteSelectedModifier")
      .def(py::init<>());

  py::class_<ComputePropertyModifier, IModifier, std::shared_ptr<ComputePropertyModifier>>(
      mod, "ComputePropertyModifier")
      .def(py::init<std::string, std::string, bool>(), py::arg("output_property") = "computed",
           py::arg("expression") = "0", py::arg("only_selected") = false);

  py::class_<ColorCodingParams>(mod, "ColorCodingParams")
      .def(py::init<>())
      .def_readwrite("source_property", &ColorCodingParams::source_property)
      .def_readwrite("component", &ColorCodingParams::component)
      .def_readwrite("min_value", &ColorCodingParams::min_value)
      .def_readwrite("max_value", &ColorCodingParams::max_value)
      .def_readwrite("auto_range", &ColorCodingParams::auto_range)
      .def_readwrite("colormap", &ColorCodingParams::colormap);

  py::class_<ColorCodingModifier, IModifier, std::shared_ptr<ColorCodingModifier>>(
      mod, "ColorCodingModifier")
      .def(py::init<ColorCodingParams>(), py::arg("params") = ColorCodingParams());

  py::class_<AssignColorModifier, IModifier, std::shared_ptr<AssignColorModifier>>(
      mod, "AssignColorModifier")
      .def(py::init<std::array<float, 3>, bool>(),
           py::arg("color") = std::array<float, 3>{0.2F, 0.6F, 0.95F},
           py::arg("only_selected") = false);

  py::class_<FreezePropertyModifier, IModifier, std::shared_ptr<FreezePropertyModifier>>(
      mod, "FreezePropertyModifier")
      .def(py::init<std::string, std::string>(), py::arg("source_property") = "ptm.structure_type",
           py::arg("destination_property") = "");

  py::class_<AffineTransformParams>(mod, "AffineTransformParams")
      .def(py::init<>())
      .def_readwrite("matrix", &AffineTransformParams::matrix)
      .def_readwrite("translation", &AffineTransformParams::translation)
      .def_readwrite("transform_atoms", &AffineTransformParams::transform_atoms)
      .def_readwrite("transform_box", &AffineTransformParams::transform_box)
      .def_readwrite("only_selected", &AffineTransformParams::only_selected);

  py::class_<AffineTransformModifier, IModifier, std::shared_ptr<AffineTransformModifier>>(
      mod, "AffineTransformModifier")
      .def(py::init<AffineTransformParams>(), py::arg("params") = AffineTransformParams());

  py::class_<ReplicateModifier, IModifier, std::shared_ptr<ReplicateModifier>>(mod,
                                                                               "ReplicateModifier")
      .def(py::init<std::size_t, std::size_t, std::size_t>(), py::arg("nx") = 1U,
           py::arg("ny") = 1U, py::arg("nz") = 1U);

  py::enum_<PbcWrapMode>(mod, "PbcWrapMode")
      .value("Wrap", PbcWrapMode::Wrap)
      .value("Unwrap", PbcWrapMode::Unwrap);

  py::class_<WrapUnwrapPBCModifier, IModifier, std::shared_ptr<WrapUnwrapPBCModifier>>(
      mod, "WrapUnwrapPBCModifier")
      .def(py::init<PbcWrapMode>(), py::arg("mode") = PbcWrapMode::Wrap);

  py::class_<CombineDatasetsModifier, IModifier, std::shared_ptr<CombineDatasetsModifier>>(
      mod, "CombineDatasetsModifier")
      .def(py::init<Cell>(), py::arg("secondary_cell"));

  mod.def(
      "evaluate_expression",
      [](const Cell &cell, const std::string &expression, std::size_t frame_index) {
        const auto compiled = ExpressionVM::compile(expression);
        if (!compiled.has_value()) {
          throw std::invalid_argument(compiled.error());
        }
        const py::gil_scoped_release release;
        return compiled->evaluatePerAtom(cell, frame_index);
      },
      py::arg("cell"), py::arg("expression"), py::arg("frame_index") = 0U,
      "Compiles and evaluates a vectorized per-atom expression over a Cell.");

  py::class_<PipelineSession>(mod, "PipelineSession",
                              "Serializable Correlation .corr pipeline session snapshot.")
      .def(py::init<>())
      .def_readwrite("schema_version", &PipelineSession::schema_version)
      .def_readwrite("source_path", &PipelineSession::source_path)
      .def_readwrite("frame_index", &PipelineSession::frame_index)
      .def_readwrite("modifiers", &PipelineSession::modifiers);

  mod.def(
      "pipeline_to_json",
      [](const PipelineEngine &engine, const std::string &source_path, std::size_t frame_index) {
        return PipelineSerializer::toJson(engine, source_path, frame_index);
      },
      py::arg("engine"), py::arg("source_path") = "", py::arg("frame_index") = 0U,
      "Serializes a PipelineEngine modifier stack to .corr JSON text.");

  mod.def(
      "pipeline_from_json",
      [](const std::string &json_text) {
        auto parsed = PipelineSerializer::fromJson(json_text);
        if (!parsed.has_value()) {
          throw std::invalid_argument(parsed.error());
        }
        return std::move(*parsed);
      },
      py::arg("json_text"), "Deserializes a .corr JSON document into a PipelineSession.");

  mod.def(
      "save_pipeline_session",
      [](const std::string &file_path, const PipelineEngine &engine, const std::string &source_path,
         std::size_t frame_index) {
        const auto res =
            PipelineSerializer::saveToFile(file_path, engine, source_path, frame_index);
        if (!res.has_value()) {
          throw std::runtime_error(res.error());
        }
      },
      py::arg("file_path"), py::arg("engine"), py::arg("source_path") = "",
      py::arg("frame_index") = 0U, "Saves a PipelineEngine to a .corr JSON file.");

  mod.def(
      "load_pipeline_session",
      [](const std::string &file_path) {
        auto res = PipelineSerializer::loadFromFile(file_path);
        if (!res.has_value()) {
          throw std::runtime_error(res.error());
        }
        return std::move(*res);
      },
      py::arg("file_path"), "Loads a .corr JSON session file from disk.");

  py::class_<correlation::render3d::PublicationRenderParams>(
      mod, "PublicationRenderParams",
      "Quality, AO, PBR, and Depth-of-Field settings for publication ray tracing.")
      .def(py::init<>())
      .def_readwrite("samples_per_pixel",
                     &correlation::render3d::PublicationRenderParams::samples_per_pixel)
      .def_readwrite("ao_samples", &correlation::render3d::PublicationRenderParams::ao_samples)
      .def_readwrite("ao_radius", &correlation::render3d::PublicationRenderParams::ao_radius)
      .def_readwrite("ao_strength", &correlation::render3d::PublicationRenderParams::ao_strength)
      .def_readwrite("max_bounces", &correlation::render3d::PublicationRenderParams::max_bounces)
      .def_readwrite("roughness", &correlation::render3d::PublicationRenderParams::roughness)
      .def_readwrite("metallic", &correlation::render3d::PublicationRenderParams::metallic)
      .def_readwrite("dof_aperture", &correlation::render3d::PublicationRenderParams::dof_aperture)
      .def_readwrite("dof_focus_distance",
                     &correlation::render3d::PublicationRenderParams::dof_focus_distance);

  mod.def(
      "render_publication_image",
      [](const Cell &cell, std::uint32_t width, std::uint32_t height,
         const correlation::render3d::PublicationRenderParams &params) {
        correlation::render3d::PublicationRenderResult res;
        {
          const py::gil_scoped_release release;
          const auto scene = correlation::render3d::Scene3D::fromCell(cell, 1.05, true, false);
          scene->applyPropertyOverrides(cell);
          correlation::render3d::Camera3D camera;
          camera.setViewport(static_cast<float>(width), static_cast<float>(height));
          const auto center = (scene->boundsMin() + scene->boundsMax()) * 0.5F;
          const float span = correlation::math::norm(scene->boundsMax() - scene->boundsMin());
          camera.setTarget(center);
          camera.setDistance(std::max(span * 1.6F, 5.0F));
          res = correlation::render3d::PublicationRayTracer::render(*scene, camera, width, height,
                                                                    params);
        }
        py::array_t<std::uint8_t> arr({static_cast<py::ssize_t>(res.height),
                                       static_cast<py::ssize_t>(res.width), py::ssize_t{4}});
        std::ranges::copy(res.rgba_pixels, arr.mutable_data());
        return arr;
      },
      py::arg("cell"), py::arg("width") = 256U, py::arg("height") = 256U,
      py::arg("params") = correlation::render3d::PublicationRenderParams(),
      "Renders a publication-grade ray-traced AO/PBR RGBA8 image as a (H, W, 4) uint8 NumPy array.");

  py::class_<correlation::render3d::CameraKeyframe>(mod, "CameraKeyframe",
                                                    "Timestamped camera pose for keyframe movies.")
      .def(py::init<>())
      .def_readwrite("time_sec", &correlation::render3d::CameraKeyframe::time_sec)
      .def_readwrite("target", &correlation::render3d::CameraKeyframe::target)
      .def_readwrite("distance", &correlation::render3d::CameraKeyframe::distance)
      .def_readwrite("azimuth_deg", &correlation::render3d::CameraKeyframe::azimuth_deg)
      .def_readwrite("elevation_deg", &correlation::render3d::CameraKeyframe::elevation_deg)
      .def_readwrite("fov_deg", &correlation::render3d::CameraKeyframe::fov_deg)
      .def_readwrite("orthographic", &correlation::render3d::CameraKeyframe::orthographic);

  py::class_<correlation::render3d::CameraTimeline>(
      mod, "CameraTimeline", "Catmull-Rom spline camera keyframe animation timeline.")
      .def(py::init<>())
      .def("add_keyframe", &correlation::render3d::CameraTimeline::addKeyframe, py::arg("keyframe"))
      .def("remove_keyframe", &correlation::render3d::CameraTimeline::removeKeyframe,
           py::arg("index"))
      .def("clear", &correlation::render3d::CameraTimeline::clear)
      .def_property_readonly("keyframe_count",
                             &correlation::render3d::CameraTimeline::keyframeCount)
      .def_property_readonly("duration_sec", &correlation::render3d::CameraTimeline::durationSec)
      .def_static("make_orbit", &correlation::render3d::CameraTimeline::makeOrbit,
                  py::arg("target"), py::arg("distance"), py::arg("elevation_deg") = 22.0F,
                  py::arg("duration_sec") = 4.0, py::arg("turns") = 1.0F);

  py::enum_<correlation::render3d::ViewportLayout>(mod, "ViewportLayout",
                                                   "Multi-pane viewport layout modes.")
      .value("Single", correlation::render3d::ViewportLayout::Single)
      .value("SplitHorizontal", correlation::render3d::ViewportLayout::SplitHorizontal)
      .value("SplitVertical", correlation::render3d::ViewportLayout::SplitVertical)
      .value("Quad2x2", correlation::render3d::ViewportLayout::Quad2x2);

  mod.def(
      "render_quad_viewport",
      [](const Cell &cell, std::uint32_t width, std::uint32_t height,
         correlation::render3d::ViewportLayout layout) {
        correlation::render3d::MultiViewportImage res;
        {
          const py::gil_scoped_release release;
          const auto scene = correlation::render3d::Scene3D::fromCell(cell, 1.05, true, false);
          scene->applyPropertyOverrides(cell);
          correlation::render3d::Camera3D camera;
          const auto center = (scene->boundsMin() + scene->boundsMax()) * 0.5F;
          const float span = correlation::math::norm(scene->boundsMax() - scene->boundsMin());
          camera.setTarget(center);
          camera.setDistance(std::max(span * 1.6F, 5.0F));
          correlation::render3d::MultiViewportOptions opts;
          opts.layout = layout;
          res = correlation::render3d::MultiViewportRenderer::render(*scene, camera, width, height,
                                                                     opts);
        }
        py::array_t<std::uint8_t> arr({static_cast<py::ssize_t>(res.height),
                                       static_cast<py::ssize_t>(res.width), py::ssize_t{4}});
        std::ranges::copy(res.rgba_pixels, arr.mutable_data());
        return arr;
      },
      py::arg("cell"), py::arg("width") = 256U, py::arg("height") = 256U,
      py::arg("layout") = correlation::render3d::ViewportLayout::Quad2x2,
      "Renders a synchronized Single/Split/Quad2x2 multi-viewport image as a (H, W, 4) uint8 array.");

  py::class_<PipelineEngine>(mod, "PipelineEngine",
                             "Non-destructive modifier stack evaluator with prefix LRU caching.")
      .def(py::init<std::size_t>(), py::arg("max_cache_entries") = 32U)
      .def("append", &PipelineEngine::append, py::arg("modifier"))
      .def("insert", &PipelineEngine::insert, py::arg("index"), py::arg("modifier"))
      .def("remove", &PipelineEngine::remove, py::arg("index"))
      .def("move", &PipelineEngine::move, py::arg("from_index"), py::arg("to_index"))
      .def("clear_modifiers", &PipelineEngine::clearModifiers)
      .def("clear_cache", &PipelineEngine::clearCache)
      .def("set_max_cache_entries", &PipelineEngine::setMaxCacheEntries, py::arg("max_entries"))
      .def_property_readonly("modifier_count", &PipelineEngine::modifierCount)
      .def("modifier_at", &PipelineEngine::modifierAt, py::arg("index"))
      .def("cache_stats", &PipelineEngine::cacheStats)
      .def(
          "evaluate",
          [](const PipelineEngine &self, const Cell &cell, std::size_t frame_index,
             const Cell *reference_cell) {
            EvalContext ctx;
            ctx.frame_index = frame_index;
            ctx.reference_cell = reference_cell;
            const py::gil_scoped_release release;
            return self.evaluate(cell, ctx);
          },
          py::arg("cell"), py::arg("frame_index") = 0U, py::arg("reference_cell") = nullptr,
          "Evaluates all enabled modifiers over cell with prefix LRU caching.")
      .def(
          "evaluate_frame",
          [](const PipelineEngine &self, const Trajectory &traj, std::size_t frame_index,
             const AnalysisSettings &settings) {
            const py::gil_scoped_release release;
            return self.evaluateFrame(traj, frame_index, settings);
          },
          py::arg("trajectory"), py::arg("frame_index") = 0U,
          py::arg("settings") = AnalysisSettings(),
          "Evaluates all enabled modifiers on a Trajectory frame with frame 0 as reference.");

  // OVITO-parity Analysis & Python Script Modifiers
  py::class_<DisplacementVectorsParams>(mod, "DisplacementVectorsParams")
      .def(py::init<>())
      .def_readwrite("reference_frame", &DisplacementVectorsParams::reference_frame)
      .def_readwrite("use_pbc", &DisplacementVectorsParams::use_pbc)
      .def_readwrite("affine_mapping", &DisplacementVectorsParams::affine_mapping)
      .def_readwrite("emit_arrows", &DisplacementVectorsParams::emit_arrows)
      .def_readwrite("arrow_scale", &DisplacementVectorsParams::arrow_scale)
      .def_readwrite("min_magnitude", &DisplacementVectorsParams::min_magnitude);

  py::class_<DisplacementVectorsModifier, IModifier, std::shared_ptr<DisplacementVectorsModifier>>(
      mod, "DisplacementVectorsModifier")
      .def(py::init<DisplacementVectorsParams>(), py::arg("params") = DisplacementVectorsParams{});

  py::class_<CreateBondsParams>(mod, "CreateBondsParams")
      .def(py::init<>())
      .def_readwrite("uniform_cutoff", &CreateBondsParams::uniform_cutoff)
      .def_readwrite("use_element_radii", &CreateBondsParams::use_element_radii)
      .def_readwrite("radius_scale", &CreateBondsParams::radius_scale);

  py::class_<CreateBondsModifier, IModifier, std::shared_ptr<CreateBondsModifier>>(
      mod, "CreateBondsModifier")
      .def(py::init<CreateBondsParams>(), py::arg("params") = CreateBondsParams{});

  py::class_<HistogramModifierParams>(mod, "HistogramModifierParams")
      .def(py::init<>())
      .def_readwrite("property_name", &HistogramModifierParams::property_name)
      .def_readwrite("component", &HistogramModifierParams::component)
      .def_readwrite("num_bins", &HistogramModifierParams::num_bins)
      .def_readwrite("fix_range", &HistogramModifierParams::fix_range)
      .def_readwrite("range_min", &HistogramModifierParams::range_min)
      .def_readwrite("range_max", &HistogramModifierParams::range_max)
      .def_readwrite("only_selected", &HistogramModifierParams::only_selected)
      .def_readwrite("table_name", &HistogramModifierParams::table_name);

  py::class_<HistogramModifier, IModifier, std::shared_ptr<HistogramModifier>>(mod,
                                                                               "HistogramModifier")
      .def(py::init<HistogramModifierParams>(), py::arg("params") = HistogramModifierParams{});

  py::class_<SpatialBinningParams>(mod, "SpatialBinningParams")
      .def(py::init<>())
      .def_readwrite("property_name", &SpatialBinningParams::property_name)
      .def_readwrite("component", &SpatialBinningParams::component)
      .def_readwrite("axis", &SpatialBinningParams::axis)
      .def_readwrite("num_bins", &SpatialBinningParams::num_bins)
      .def_readwrite("table_name", &SpatialBinningParams::table_name);

  py::class_<SpatialBinningModifier, IModifier, std::shared_ptr<SpatialBinningModifier>>(
      mod, "SpatialBinningModifier")
      .def(py::init<SpatialBinningParams>(), py::arg("params") = SpatialBinningParams{});

  py::class_<UnwrapTrajectoriesModifier, IModifier, std::shared_ptr<UnwrapTrajectoriesModifier>>(
      mod, "UnwrapTrajectoriesModifier")
      .def(py::init<>());

  py::class_<TimeAveragingParams>(mod, "TimeAveragingParams")
      .def(py::init<>())
      .def_readwrite("property_name", &TimeAveragingParams::property_name)
      .def_readwrite("start_frame", &TimeAveragingParams::start_frame)
      .def_readwrite("end_frame", &TimeAveragingParams::end_frame)
      .def_readwrite("stride", &TimeAveragingParams::stride)
      .def_readwrite("output_property", &TimeAveragingParams::output_property);

  py::class_<TimeAveragingModifier, IModifier, std::shared_ptr<TimeAveragingModifier>>(
      mod, "TimeAveragingModifier")
      .def(py::init<TimeAveragingParams>(), py::arg("params") = TimeAveragingParams{});

  py::class_<TimeSeriesParams>(mod, "TimeSeriesParams")
      .def(py::init<>())
      .def_readwrite("quantity", &TimeSeriesParams::quantity)
      .def_readwrite("start_frame", &TimeSeriesParams::start_frame)
      .def_readwrite("end_frame", &TimeSeriesParams::end_frame)
      .def_readwrite("stride", &TimeSeriesParams::stride)
      .def_readwrite("table_name", &TimeSeriesParams::table_name);

  py::class_<TimeSeriesModifier, IModifier, std::shared_ptr<TimeSeriesModifier>>(
      mod, "TimeSeriesModifier")
      .def(py::init<TimeSeriesParams>(), py::arg("params") = TimeSeriesParams{});

  py::class_<VoronoiAnalysisParams>(mod, "VoronoiAnalysisParams")
      .def(py::init<>())
      .def_readwrite("use_radical", &VoronoiAnalysisParams::use_radical)
      .def_readwrite("table_name", &VoronoiAnalysisParams::table_name);

  py::class_<VoronoiAnalysisModifier, IModifier, std::shared_ptr<VoronoiAnalysisModifier>>(
      mod, "VoronoiAnalysisModifier")
      .def(py::init<VoronoiAnalysisParams>(), py::arg("params") = VoronoiAnalysisParams{});

  py::class_<ClusterAnalysisParams>(mod, "ClusterAnalysisParams")
      .def(py::init<>())
      .def_readwrite("cutoff", &ClusterAnalysisParams::cutoff)
      .def_readwrite("sort_by_size", &ClusterAnalysisParams::sort_by_size)
      .def_readwrite("only_selected", &ClusterAnalysisParams::only_selected)
      .def_readwrite("table_name", &ClusterAnalysisParams::table_name);

  py::class_<ClusterAnalysisModifier, IModifier, std::shared_ptr<ClusterAnalysisModifier>>(
      mod, "ClusterAnalysisModifier")
      .def(py::init<ClusterAnalysisParams>(), py::arg("params") = ClusterAnalysisParams{});

  py::class_<SmoothTrajectoryParams>(mod, "SmoothTrajectoryParams")
      .def(py::init<>())
      .def_readwrite("window_size", &SmoothTrajectoryParams::window_size)
      .def_readwrite("use_pbc", &SmoothTrajectoryParams::use_pbc);

  py::class_<SmoothTrajectoryModifier, IModifier, std::shared_ptr<SmoothTrajectoryModifier>>(
      mod, "SmoothTrajectoryModifier")
      .def(py::init<SmoothTrajectoryParams>(), py::arg("params") = SmoothTrajectoryParams{});

  py::class_<CoordinationAnalysisParams>(mod, "CoordinationAnalysisParams")
      .def(py::init<>())
      .def_readwrite("cutoff", &CoordinationAnalysisParams::cutoff)
      .def_readwrite("num_bins", &CoordinationAnalysisParams::num_bins)
      .def_readwrite("table_name", &CoordinationAnalysisParams::table_name);

  py::class_<CoordinationAnalysisModifier, IModifier,
             std::shared_ptr<CoordinationAnalysisModifier>>(mod, "CoordinationAnalysisModifier")
      .def(py::init<CoordinationAnalysisParams>(),
           py::arg("params") = CoordinationAnalysisParams{});

  py::class_<TrajectoryLinesParams>(mod, "TrajectoryLinesParams")
      .def(py::init<>())
      .def_readwrite("start_frame", &TrajectoryLinesParams::start_frame)
      .def_readwrite("end_frame", &TrajectoryLinesParams::end_frame)
      .def_readwrite("stride", &TrajectoryLinesParams::stride)
      .def_readwrite("only_selected", &TrajectoryLinesParams::only_selected)
      .def_readwrite("tube_radius", &TrajectoryLinesParams::tube_radius);

  py::class_<TrajectoryLinesModifier, IModifier, std::shared_ptr<TrajectoryLinesModifier>>(
      mod, "TrajectoryLinesModifier")
      .def(py::init<TrajectoryLinesParams>(), py::arg("params") = TrajectoryLinesParams{});

  py::class_<ManualSelectionModifier, IModifier, std::shared_ptr<ManualSelectionModifier>>(
      mod, "ManualSelectionModifier")
      .def(py::init<std::vector<std::size_t>>(),
           py::arg("atom_indices") = std::vector<std::size_t>{})
      .def("add_index", &ManualSelectionModifier::addIndex)
      .def("remove_index", &ManualSelectionModifier::removeIndex)
      .def("clear", &ManualSelectionModifier::clear);

  py::class_<PythonScriptModifier, IModifier, std::shared_ptr<PythonScriptModifier>>(
      mod, "PythonScriptModifier",
      "Wraps a Python callable fn(frame_index, pipeline_state) as a PipelineEngine modifier.")
      .def(py::init<py::function, std::string, std::uint64_t>(), py::arg("callback"),
           py::arg("name") = "Python Script", py::arg("version_tag") = 0U);
}
