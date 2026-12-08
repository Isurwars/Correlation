"""Python tests for M1.3 crystal & defect calculators (CSP, Ackland-Jones, Diamond ID, Strain)."""

import numpy as np
import pytest

import correlation as corr


def _make_fcc_cu(reps: int = 2, a: float = 3.615) -> corr.Cell:
    cell = corr.Cell([a * reps, a * reps, a * reps, 90.0, 90.0, 90.0])
    basis = [(0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5)]
    for ix in range(reps):
        for iy in range(reps):
            for iz in range(reps):
                for bx, by, bz in basis:
                    cell.add_atom("Cu", [(ix + bx) * a, (iy + by) * a, (iz + bz) * a])
    return cell


def test_python_csp_and_ackland_jones_on_fcc() -> None:
    cell = _make_fcc_cu(2)
    csp = corr.compute_csp(cell)
    assert csp.shape == (32,)
    np.testing.assert_allclose(csp, 0.0, atol=1e-4)
    assert "csp" in cell.properties

    aj = corr.compute_ackland_jones(cell)
    assert np.all(aj == int(corr.AcklandJonesType.FCC))
    assert "aj.structure_type" in cell.properties


def test_python_atomic_strain_writes_property_table() -> None:
    ref = _make_fcc_cu(3)
    # Uniform 5% isotropic expansion
    a = 3.615 * 1.05
    cur = _make_fcc_cu(3, a=a)
    cols = corr.compute_atomic_strain(ref, cur, corr.AtomicStrainParams())
    assert "strain.tensor" in cols
    assert "strain.volumetric" in cols
    assert "displacement" in cols

    expected_e = 0.5 * (1.05 * 1.05 - 1.0)
    np.testing.assert_allclose(cur.properties["strain.volumetric"], expected_e, atol=1e-4)
    np.testing.assert_allclose(cur.properties["strain.von_mises"], 0.0, atol=1e-4)
    np.testing.assert_allclose(cur.properties["strain.d2min"], 0.0, atol=1e-5)
