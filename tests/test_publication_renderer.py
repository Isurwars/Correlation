import numpy as np
import correlation as corr


def test_python_render_publication_image() -> None:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Cu", [5.0, 5.0, 5.0])
    cell.add_atom("Cu", [7.0, 5.0, 5.0])

    params = corr.PublicationRenderParams()
    params.samples_per_pixel = 2
    params.ao_samples = 4

    img = corr.render_publication_image(cell, width=64, height=48, params=params)
    assert isinstance(img, np.ndarray)
    assert img.shape == (48, 64, 4)
    assert img.dtype == np.uint8
    # Image must contain both background (white=255) and shaded atoms (<255)
    assert int(img[:, :, :3].max()) == 255
    assert int(img[:, :, :3].min()) < 220
