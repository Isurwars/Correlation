import numpy as np
import correlation as corr


def test_python_camera_timeline_and_quad_viewport() -> None:
    orbit = corr.CameraTimeline.make_orbit([5.0, 5.0, 5.0], 15.0, 20.0, 4.0, 1.0)
    assert orbit.keyframe_count == 9
    assert abs(orbit.duration_sec - 4.0) < 1e-6

    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Cu", [4.0, 5.0, 5.0])
    cell.add_atom("Fe", [6.0, 5.0, 5.0])

    img = corr.render_quad_viewport(cell, width=128, height=128, layout=corr.ViewportLayout.Quad2x2)
    assert isinstance(img, np.ndarray)
    assert img.shape == (128, 128, 4)
    assert img.dtype == np.uint8
