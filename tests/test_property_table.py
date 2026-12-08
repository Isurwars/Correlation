"""Tests for zero-copy SoA PropertyTable Python bindings on Cell."""

import gc
import numpy as np
import pytest

import correlation as corr


def _make_sample_cell() -> corr.Cell:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Cu", [0.0, 0.0, 0.0])
    cell.add_atom("Cu", [2.5, 2.5, 2.5])
    cell.add_atom("Cu", [5.0, 5.0, 5.0])
    return cell


def test_property_table_zero_copy_roundtrip() -> None:
    cell = _make_sample_cell()
    assert not cell.has_properties
    assert len(cell.properties) == 0

    csp = np.array([0.0, 1.25, 4.5], dtype=np.float32)
    cell.properties["csp"] = csp
    assert cell.has_properties
    assert "csp" in cell.properties
    assert cell.properties.keys() == ["csp"]

    view = cell.properties["csp"]
    assert view.dtype == np.float32
    assert view.shape == (3,)
    np.testing.assert_allclose(view, csp)

    # Zero-copy mutation propagates back into C++ storage
    view[1] = 9.75
    assert cell.properties["csp"][1] == pytest.approx(9.75)


def test_property_table_multicomponent_shapes() -> None:
    cell = _make_sample_cell()
    disp = np.array([[1.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 3.0]], dtype=np.float32)
    quat = np.tile(np.array([1.0, 0.0, 0.0, 0.0], dtype=np.float32), (3, 1))
    strain = np.zeros((3, 6), dtype=np.float32)

    cell.properties.set("disp", disp, unit="A")
    cell.properties["quat"] = quat
    cell.properties["strain"] = strain

    assert cell.properties["disp"].shape == (3, 3)
    assert cell.properties["quat"].shape == (3, 4)
    assert cell.properties["strain"].shape == (3, 6)

    col = cell.properties.get_column("disp")
    assert col.unit == "A"
    assert col.component_names == ["x", "y", "z"]
    assert col.type == corr.PropertyType.Vec3f


def test_property_table_lifetime_anchor_survives_cell_gc() -> None:
    cell = _make_sample_cell()
    cell.properties["q6"] = np.array([0.5, 0.6, 0.7], dtype=np.float32)
    arr = cell.properties["q6"]
    del cell
    gc.collect()
    np.testing.assert_allclose(arr, [0.5, 0.6, 0.7])
