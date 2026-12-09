from pathlib import Path
import numpy as np

import correlation as corr
from correlation.pipeline import Pipeline, Viewport, modifiers


def test_python_pipeline_api_custom_modifier_and_headless_viewport(tmp_path: Path) -> None:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Cu", [2.0, 2.0, 2.0])
    cell.add_atom("Cu", [4.0, 2.0, 6.0])
    cell.add_atom("Fe", [7.0, 7.0, 8.0])

    callback_frames: list[int] = []

    def custom_py_modifier(frame: int, state: corr.PipelineState) -> None:
        callback_frames.append(frame)
        assert state.cell.atom_count == 2

    pipe = Pipeline(cell)
    pipe.modifiers.append(modifiers.ComputeProperty("r_xy", "hypot(Position.X, Position.Y)"))
    pipe.modifiers.append(modifiers.ExpressionSelection("Position.Z < 5.0"))
    pipe.modifiers.append(modifiers.DeleteSelected())
    pipe.modifiers.append(custom_py_modifier)

    state = pipe.compute(frame=0)
    assert state.cell.atom_count == 2
    assert callback_frames == [0]
    assert "r_xy" in state.cell.properties

    # Save & reload .corr session
    corr_file = tmp_path / "batch.corr"
    pipe.save(corr_file)
    reloaded = Pipeline.load(corr_file, source=cell)
    assert reloaded.compute(frame=0).cell.atom_count == 2

    # Headless batch viewport rendering (Publication + Quad2x2)
    vp_pub = Viewport()
    params = corr.PublicationRenderParams()
    params.samples_per_pixel = 1
    params.ao_samples = 2
    img = vp_pub.render_image(pipe, size=(48, 48), publication=True, params=params)
    assert isinstance(img, np.ndarray)
    assert img.shape == (48, 48, 4)

    vp_quad = Viewport(layout=corr.ViewportLayout.Quad2x2)
    quad_img = vp_quad.render_image(pipe, size=(64, 64))
    assert quad_img.shape == (64, 64, 4)
