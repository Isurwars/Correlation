"""Python tests for M1.4 Wigner-Seitz point-defect analysis."""

import numpy as np

import correlation as corr


def _make_fcc(reps: int = 3, a: float = 3.615) -> corr.Cell:
    cell = corr.Cell([a * reps, a * reps, a * reps, 90.0, 90.0, 90.0])
    basis = [(0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5)]
    for ix in range(reps):
        for iy in range(reps):
            for iz in range(reps):
                for bx, by, bz in basis:
                    cell.add_atom("Cu", [(ix + bx) * a, (iy + by) * a, (iz + bz) * a])
    return cell


def test_python_wigner_seitz_frenkel_pair() -> None:
    ref = _make_fcc(3)
    cur = _make_fcc(3)
    pos1 = np.array(cur.positions[1], copy=True)
    cur.positions[0] = pos1 + np.array([0.25, 0.0, 0.0])

    res = corr.compute_wigner_seitz(ref, cur)
    assert res.vacancy_count == 1
    assert res.interstitial_count == 1
    assert res.antisite_count == 0
    assert "ws.site_occupancy" in cur.properties

    defects = corr.build_wigner_seitz_defect_cell(ref, res)
    assert defects.atom_count == 2
    assert list(defects.properties["ws.occupancy"]) == [0, 2]
