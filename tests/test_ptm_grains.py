"""Python tests for M1.5 Polyhedral Template Matching (PTM) and Grain Segmentation."""

import math
import numpy as np

import correlation as corr


def _make_fcc(reps: int = 2, a: float = 3.615) -> corr.Cell:
    cell = corr.Cell([a * reps, a * reps, a * reps, 90.0, 90.0, 90.0])
    basis = [(0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5)]
    for ix in range(reps):
        for iy in range(reps):
            for iz in range(reps):
                for bx, by, bz in basis:
                    cell.add_atom("Cu", [(ix + bx) * a, (iy + by) * a, (iz + bz) * a])
    return cell


def test_python_ptm_and_grain_segmentation() -> None:
    cell = _make_fcc(2)
    cols = corr.compute_ptm(cell)
    assert "ptm.structure_type" in cols
    assert "ptm.orientation" in cols
    assert "ptm.ipf_color" in cols
    assert np.all(cell.properties["ptm.structure_type"] == int(corr.PTMStructureType.FCC))
    assert cell.properties["ptm.orientation"].shape == (32, 4)

    gres = corr.compute_grain_segmentation(cell)
    assert len(gres.grains) == 1
    assert gres.grains[0].atom_count == 32
    assert "grain.id" in cell.properties

    angle = math.radians(36.87)
    mis = corr.compute_misorientation_deg(
        [1.0, 0.0, 0.0, 0.0],
        [math.cos(angle / 2.0), 0.0, 0.0, math.sin(angle / 2.0)],
        corr.PTMStructureType.FCC,
    )
    assert abs(mis - 36.87) < 0.05
