"""
High-level OVITO-compatible Python Pipeline API and headless batch Viewport renderer.

Example usage::

    from correlation.pipeline import Pipeline, Viewport, modifiers

    pipe = Pipeline(cell)
    pipe.modifiers.append(modifiers.PTM())
    pipe.modifiers.append(modifiers.ExpressionSelection("Position.Z < 5.0"))
    pipe.modifiers.append(modifiers.DeleteSelected())
    state = pipe.compute(frame=0)

    vp = Viewport()
    img = vp.render_image(pipe, size=(512, 512), publication=True)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any
import warnings

import numpy as np

import correlation as _corr


class modifiers:  # noqa: N801
    """Namespace of composable C++23 pipeline modifiers."""

    GenericCalculator = _corr.GenericCalculatorModifier
    CSP = _corr.CSPModifier
    AcklandJones = _corr.AcklandJonesModifier
    DiamondID = _corr.DiamondIDModifier
    AtomicStrain = _corr.AtomicStrainModifier
    WignerSeitz = _corr.WignerSeitzModifier
    PTM = _corr.PTMModifier
    GrainSegmentation = _corr.GrainSegmentationModifier
    SurfaceMesh = _corr.SurfaceMeshModifier
    PorousNetwork = _corr.PorousAnalyzerModifier
    DXA = _corr.DXAModifier
    ExpressionSelection = _corr.ExpressionSelectionModifier
    SelectType = _corr.SelectTypeModifier
    ExpandSelection = _corr.ExpandSelectionModifier
    InvertSelection = _corr.InvertSelectionModifier
    DeleteSelected = _corr.DeleteSelectedModifier
    ComputeProperty = _corr.ComputePropertyModifier
    ColorCoding = _corr.ColorCodingModifier
    AssignColor = _corr.AssignColorModifier
    FreezeProperty = _corr.FreezePropertyModifier
    AffineTransform = _corr.AffineTransformModifier
    Replicate = _corr.ReplicateModifier
    WrapUnwrapPBC = _corr.WrapUnwrapPBCModifier
    CombineDatasets = _corr.CombineDatasetsModifier
    DisplacementVectors = _corr.DisplacementVectorsModifier
    CreateBonds = _corr.CreateBondsModifier
    Histogram = _corr.HistogramModifier
    SpatialBinning = _corr.SpatialBinningModifier
    UnwrapTrajectories = _corr.UnwrapTrajectoriesModifier
    TimeAveraging = _corr.TimeAveragingModifier
    TimeSeries = _corr.TimeSeriesModifier
    Voronoi = _corr.VoronoiAnalysisModifier
    ClusterAnalysis = _corr.ClusterAnalysisModifier
    SmoothTrajectory = _corr.SmoothTrajectoryModifier
    CoordinationAnalysis = _corr.CoordinationAnalysisModifier
    TrajectoryLines = _corr.TrajectoryLinesModifier
    ManualSelection = _corr.ManualSelectionModifier
    PythonScript = _corr.PythonScriptModifier


class Pipeline:
    """Non-destructive modifier pipeline supporting C++ modifiers and Python callbacks."""

    def __init__(
        self,
        source: _corr.Cell | _corr.Trajectory | str | Path,
        max_cache_entries: int = 32,
    ) -> None:
        self._source_path = ""
        if isinstance(source, (str, Path)):
            self._source_path = str(source)
            self._source: _corr.Cell | _corr.Trajectory = _corr.read(self._source_path)
        else:
            self._source = source
        self._engine = _corr.PipelineEngine(max_cache_entries=max_cache_entries)
        self.modifiers: list[Any] = []

    @property
    def engine(self) -> _corr.PipelineEngine:
        return self._engine

    def _sync_cpp_modifiers(self, include_python: bool = True) -> int:
        self._engine.clear_modifiers()
        skipped_py = 0
        for item in self.modifiers:
            if isinstance(item, _corr.IModifier):
                if not include_python and item.type_id == "modifier.python_script":
                    skipped_py += 1
                    continue
                self._engine.append(item)
            elif callable(item):
                if include_python:
                    display = getattr(item, "__name__", "Python Script")
                    self._engine.append(_corr.PythonScriptModifier(item, display, id(item)))
                else:
                    skipped_py += 1
            else:
                raise TypeError(f"Unsupported modifier type: {type(item)!r}")
        return skipped_py

    def compute(self, frame: int = 0) -> _corr.PipelineState:
        """Evaluates the modifier stack on the requested frame with prefix LRU caching."""
        self._sync_cpp_modifiers(include_python=True)
        if isinstance(self._source, _corr.Trajectory):
            return self._engine.evaluate_frame(self._source, frame)
        return self._engine.evaluate(self._source, frame)

    def save(self, file_path: str | Path, frame_index: int = 0) -> None:
        """Saves C++ modifiers in this pipeline to a `.corr` JSON session file."""
        skipped = self._sync_cpp_modifiers(include_python=False)
        if skipped > 0:
            warnings.warn(
                f"Skipped {skipped} non-serializable Python modifier(s) when saving {file_path}.",
                UserWarning,
                stacklevel=2,
            )
        try:
            _corr.save_pipeline_session(str(file_path), self._engine, self._source_path, frame_index)
        finally:
            self._sync_cpp_modifiers(include_python=True)

    @classmethod
    def load(
        cls,
        file_path: str | Path,
        source: _corr.Cell | _corr.Trajectory | str | Path | None = None,
    ) -> Pipeline:
        """Loads a `.corr` session file into a Pipeline instance."""
        session = _corr.load_pipeline_session(str(file_path))
        resolved_source = source if source is not None else session.source_path
        pipe = cls(resolved_source)
        pipe.modifiers.extend(session.modifiers)
        return pipe


class Viewport:
    """Headless offscreen 3D viewport for HPC batch figure & animation rendering."""

    def __init__(self, layout: _corr.ViewportLayout = _corr.ViewportLayout.Single) -> None:
        self.layout = layout

    def render_image(
        self,
        source: Pipeline | _corr.PipelineState | _corr.Cell,
        size: tuple[int, int] = (512, 512),
        frame: int = 0,
        publication: bool = True,
        params: _corr.PublicationRenderParams | None = None,
    ) -> np.ndarray:
        """Renders a single frame as a (height, width, 4) uint8 RGBA NumPy array."""
        width, height = int(size[0]), int(size[1])
        if isinstance(source, Pipeline):
            cell = source.compute(frame).cell
        elif isinstance(source, _corr.PipelineState):
            cell = source.cell
        else:
            cell = source

        if self.layout != _corr.ViewportLayout.Single:
            return _corr.render_quad_viewport(cell, width=width, height=height, layout=self.layout)
        if publication:
            render_params = params if params is not None else _corr.PublicationRenderParams()
            return _corr.render_publication_image(
                cell, width=width, height=height, params=render_params
            )
        return _corr.render_quad_viewport(
            cell, width=width, height=height, layout=_corr.ViewportLayout.Single
        )

    def render_anim(
        self,
        source: Pipeline,
        frames: list[int],
        size: tuple[int, int] = (256, 256),
        publication: bool = False,
        params: _corr.PublicationRenderParams | None = None,
    ) -> list[np.ndarray]:
        """Renders a sequence of frames into a list of (H, W, 4) uint8 RGBA NumPy arrays."""
        return [
            self.render_image(source, size=size, frame=idx, publication=publication, params=params)
            for idx in frames
        ]
