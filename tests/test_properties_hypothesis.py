"""Property-based (Hypothesis) tests for metamorphic invariants and pipeline algebra."""

from __future__ import annotations

import numpy as np
import pytest

corr = pytest.importorskip("correlation")
hypothesis = pytest.importorskip("hypothesis")
from hypothesis import given, settings, strategies as st  # noqa: E402


def _make_fcc_cu(rep: int = 2, a0: float = 3.615) -> corr.Cell:
    box_l = rep * a0
    cell = corr.Cell([box_l, box_l, box_l, 90.0, 90.0, 90.0])
    basis = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
    for ix in range(rep):
        for iy in range(rep):
            for iz in range(rep):
                for bx, by, bz in basis:
                    cell.add_atom("Cu", [(ix + bx) * a0, (iy + by) * a0, (iz + bz) * a0])
    return cell


@settings(max_examples=12, deadline=None)
@given(
    shift_x=st.floats(min_value=-10.0, max_value=10.0, allow_nan=False, allow_infinity=False),
    shift_y=st.floats(min_value=-10.0, max_value=10.0, allow_nan=False, allow_infinity=False),
    shift_z=st.floats(min_value=-10.0, max_value=10.0, allow_nan=False, allow_infinity=False),
)
def test_rdf_translation_invariance(shift_x: float, shift_y: float, shift_z: float) -> None:
    """Rigid translation under PBC must leave g(r) invariant."""
    base = _make_fcc_cu(2)
    shifted = _make_fcc_cu(2)
    pos = shifted.positions
    pos[:, 0] += shift_x
    pos[:, 1] += shift_y
    pos[:, 2] += shift_z

    df_base = corr.DistributionFunctions(base, 4.5)
    df_shift = corr.DistributionFunctions(shifted, 4.5)
    df_base.calculate_rdf(4.5, 0.05)
    df_shift.calculate_rdf(4.5, 0.05)

    g_base = np.asarray(df_base.get_histogram("g_r").partials["Total"], dtype=np.float64)
    g_shift = np.asarray(df_shift.get_histogram("g_r").partials["Total"], dtype=np.float64)
    np.testing.assert_allclose(g_base, g_shift, atol=1e-4)


@settings(max_examples=15, deadline=None)
@given(threshold=st.floats(min_value=-1.0, max_value=8.0, allow_nan=False, allow_infinity=False))
def test_expression_selection_partition_law(threshold: float) -> None:
    """Selecting (Z < t) and (Z >= t) must partition the atom set exactly: |A| + |!A| == N."""
    cell = _make_fcc_cu(2)
    n_total = cell.atom_count

    eng_lt = corr.PipelineEngine()
    eng_lt.append(corr.ExpressionSelectionModifier(f"Position.Z < {threshold:.6f}"))
    eng_lt.append(corr.DeleteSelectedModifier())
    rem_lt = eng_lt.evaluate(cell).cell.atom_count

    eng_ge = corr.PipelineEngine()
    eng_ge.append(corr.ExpressionSelectionModifier(f"Position.Z >= {threshold:.6f}"))
    eng_ge.append(corr.DeleteSelectedModifier())
    rem_ge = eng_ge.evaluate(cell).cell.atom_count

    assert rem_lt + rem_ge == n_total


@settings(max_examples=10, deadline=None)
@given(
    nx=st.integers(min_value=1, max_value=3),
    ny=st.integers(min_value=1, max_value=3),
    nz=st.integers(min_value=1, max_value=2),
)
def test_replicate_supercell_atom_count_and_rdf_invariance(nx: int, ny: int, nz: int) -> None:
    """Replicating a periodic crystal by (nx, ny, nz) scales N by nx*ny*nz and preserves g(r)."""
    base = _make_fcc_cu(2)
    eng = corr.PipelineEngine()
    eng.append(corr.ReplicateModifier(nx, ny, nz))
    rep_cell = eng.evaluate(base).cell

    assert rep_cell.atom_count == base.atom_count * nx * ny * nz

    df_base = corr.DistributionFunctions(base, 3.5)
    df_rep = corr.DistributionFunctions(rep_cell, 3.5)
    df_base.calculate_rdf(3.5, 0.05)
    df_rep.calculate_rdf(3.5, 0.05)

    g_base = np.asarray(df_base.get_histogram("g_r").partials["Total"], dtype=np.float64)
    g_rep = np.asarray(df_rep.get_histogram("g_r").partials["Total"], dtype=np.float64)
    np.testing.assert_allclose(g_base, g_rep, atol=1e-4)
