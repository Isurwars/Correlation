/**
 * @file pipeline_bindings.cpp
 * @brief Pybind11 bindings for correlation::pipeline (PipelineState, IModifier,
 * CalculatorModifierAdapter, and PipelineEngine).
 * @copyright Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
 * @par License
 * SPDX-License-Identifier: AGPL-3.0-only
 */

#include "pipeline_bindings.hpp"
#include "pipeline/CalculatorModifierAdapter.hpp"
#include "pipeline/IModifier.hpp"
#include "pipeline/PipelineEngine.hpp"
#include "pipeline/PipelineState.hpp"

#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <memory>
#include <string>

namespace py = pybind11;
using namespace correlation::pipeline;
using namespace correlation::calculators;
using namespace correlation::core;
using namespace correlation::analysis;

void init_pipeline(const py::module_ &mod) {
  py::class_<PipelineState>(mod, "PipelineState",
                            "Copy-on-Write pipeline snapshot holding Cell, properties, meshes, "
                            "arrows, histograms, and global attributes.")
      .def(py::init<>())
      .def(py::init<Cell, std::size_t>(), py::arg("cell"), py::arg("frame_index") = 0U)
      .def_property_readonly("frame_index", &PipelineState::frameIndex)
      .def_property_readonly("cell", &PipelineState::cell, py::return_value_policy::reference_internal)
      .def_property_readonly("mesh_count",
                             [](const PipelineState &state) { return state.meshes().size(); })
      .def_property_readonly("arrow_count",
                             [](const PipelineState &state) { return state.arrows().size(); })
      .def_property_readonly("histograms", &PipelineState::histograms,
                             py::return_value_policy::reference_internal)
      .def_property_readonly("attributes", &PipelineState::attributes)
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

  py::class_<DiamondIDModifier, IModifier, std::shared_ptr<DiamondIDModifier>>(
      mod, "DiamondIDModifier")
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
}
