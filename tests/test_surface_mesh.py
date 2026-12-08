"""Python tests for M1.6a Connolly SES/SAS and Gaussian Density Surface Mesh analysis."""

import math
import correlation as corr


def test_python_connolly_ses_single_carbon_sphere() -> None:
    cell = corr.Cell([16.0, 16.0, 16.0, 90.0, 90.0, 90.0])
    cell.add_atom("C", [8.0, 8.0, 8.0])

    params = corr.SurfaceMeshParams()
    params.mode = corr.SurfaceMeshMode.ConnollySES
    params.probe_gas = corr.ProbeGas.Helium
    params.grid_spacing = 0.30
    params.max_grid_dim = 56

    res = corr.compute_surface_mesh(cell, params)
    expected_vol = (4.0 / 3.0) * math.pi * (1.70**3)
    assert abs(res.solid_volume_ang3 - expected_vol) < 4.0
    assert res.open_pore_channels == 1
    assert res.closed_pore_cavities == 0
    assert res.triangle_count > 50
    assert res.gravimetric_surface_area_m2g > 1000.0
