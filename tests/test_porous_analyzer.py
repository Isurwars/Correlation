"""Python tests for M1.6b PorousAnalyzer (LCD, PLD, PSD, dimensionality, tortuosity)."""

import math
import correlation as corr


def test_python_porous_analyzer_simple_cubic_sphere_packing() -> None:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("C", [0.0, 0.0, 0.0])

    params = corr.PorousAnalysisParams()
    params.custom_radii = {"C": 3.0}
    params.probe_radius = 1.28
    params.grid_spacing = 0.25
    params.max_grid_dim = 48

    res = corr.analyze_porous_network(cell, params)
    expected_lcd = 2.0 * (0.5 * math.sqrt(3.0) * 10.0 - 3.0)
    expected_pld = 2.0 * (0.5 * math.sqrt(2.0) * 10.0 - 3.0)
    assert abs(res.lcd_ang - expected_lcd) < 0.5
    assert abs(res.pld_ang - expected_pld) < 0.5
    assert res.channel_dimensionality == 3
    assert all(res.percolates_axis)
    assert all(abs(t - 1.0) < 0.05 for t in res.tortuosity)
    assert res.skeleton_segment_count > 5
