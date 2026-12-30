# SPDX-License-Identifier: AGPL-3.0-only
# Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
"""Python tests for v5.3 OVITO-parity modifiers, DataTable zero-copy views, and PythonScriptModifier."""

import importlib
from typing import Any

import numpy as np
import pytest

cc: Any = importlib.import_module("_correlation")


def _make_cell(shift_x: float = 0.0) -> Any:
    cell = cc.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Si", [1.0 + shift_x, 1.0, 1.0])
    cell.add_atom("Si", [3.35, 1.0, 1.0])
    return cell


def test_python_script_modifier_and_data_table_zero_copy():
    engine = cc.PipelineEngine()

    def custom_mod(frame_idx: int, state: Any) -> None:
        state.set_attribute("py.frame_seen", int(frame_idx))
        state.set_attribute("py.atom_count", int(state.cell.atom_count))

    engine.append(cc.DisplacementVectorsModifier())
    engine.append(cc.CreateBondsModifier())
    engine.append(cc.HistogramModifier())
    engine.append(cc.PythonScriptModifier(custom_mod, "Custom Python Step", 1))

    ref = _make_cell(0.0)
    cur = _make_cell(1.5)
    state = engine.evaluate(cur, 3, ref)

    assert state.attributes["py.frame_seen"] == 3
    assert state.attributes["py.atom_count"] == 2
    assert pytest.approx(state.attributes["displacement.max"], abs=1e-4) == 1.5
    assert state.attributes["bonds.total_count"] == 1
    assert state.has_table("histogram")

    table = state.tables["histogram"]
    v1 = table.column_view("bin_center")
    v2 = table.column_view("bin_center")
    assert v1.dtype == np.float64
    assert np.shares_memory(v1, v2)
