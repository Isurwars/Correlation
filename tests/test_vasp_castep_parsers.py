# SPDX-License-Identifier: AGPL-3.0-only
# Copyright © 2013-2026 Isaías Rodríguez (isurwars@gmail.com)
"""Python binding parity and zero-copy tests for v5.2 VASP/CASTEP/cube parsers and analyses."""

import importlib
from pathlib import Path
from typing import Any

import numpy as np
import pytest

cc: Any = importlib.import_module("_correlation")

DATA = Path(__file__).resolve().parent / "data"


def test_outcar_and_oszicar_bindings():
    res = cc.parse_calculation_dir(str(DATA / "vasp" / "si_relax"))
    assert res.converged
    assert res.code_version == "vasp.6.4.2"
    assert pytest.approx(res.total_energy_ev, abs=1e-6) == -10.84250617
    assert pytest.approx(res.fermi_energy_ev, abs=1e-6) == 5.62
    assert len(res.ionic_history) == 3
    assert len(res.ionic_history[0].scf_steps) == 4


def test_outcar_lepsilon_dielectric_born_and_phonons():
    res = cc.parse_calculation_file(str(DATA / "vasp" / "gaas_lepsilon" / "OUTCAR"))
    assert res.dielectric is not None
    assert pytest.approx(res.dielectric.epsilon_electronic[0][0], abs=1e-4) == 13.2041
    assert pytest.approx(res.dielectric.epsilon_static[0][0], abs=1e-4) == 15.0164
    assert res.dielectric.born_asr_residual() < 0.05
    assert res.phonons is not None
    assert len(res.phonons.modes_by_qpoint[0]) == 6


def test_procar_zero_copy_view_filter_and_fat_bands():
    procar_path = str(DATA / "vasp" / "si_bands" / "PROCAR")
    full = cc.parse_calculation_file(procar_path)
    assert full.projections is not None
    arr = full.projections.data_view
    assert arr.dtype == np.float32
    assert arr.shape == (1, 3, 6, 2, 9)
    # Zero-copy check: two views of the same ProjectionStore share underlying C++ memory.
    arr2 = full.projections.data_view
    assert np.shares_memory(arr, arr2)

    opts = cc.ParseOptions()
    opts.projection_filter.ions = [1]
    opts.projection_filter.orbitals = ["s", "p"]
    opts.projection_filter.sum_m = True
    filt = cc.parse_calculation_file(procar_path, opts)
    assert filt.projections.data_view.shape == (1, 3, 6, 1, 2)
    assert filt.projections.memory_bytes() < full.projections.memory_bytes()

    groups = [
        cc.FatBandGroup("Si s", [], ["s"]),
        cc.FatBandGroup("Si p", [], ["p"]),
        cc.FatBandGroup("Si d", [], ["d"]),
    ]
    fb = cc.FatBandAnalyzer.compute_fat_bands(full.bands, full.projections, groups)
    assert fb.num_kpoints == 3
    assert fb.num_bands == 6
    for k in range(3):
        for b in range(6):
            s = sum(fb.weight(g, 0, k, b) for g in range(3))
            assert pytest.approx(s, abs=1e-5) == full.projections.state_sum(0, k, b)


def test_castep_geom_magres_and_cube_roundtrip(tmp_path: Path):
    geom = cc.parse_calculation_file(str(DATA / "castep" / "si_relax.geom"))
    assert len(geom.ionic_history) == 3
    assert geom.trajectory is not None

    mag = cc.parse_calculation_file(str(DATA / "castep" / "water.magres"))
    assert mag.nmr is not None
    assert len(mag.nmr.atoms) == 3
    assert pytest.approx(mag.nmr.atoms[0].shielding_iso, abs=1e-4) == 333.866667

    cube = cc.parse_calculation_file(str(DATA / "cube" / "water_density.cube"))
    assert len(cube.grids) == 1
    out_cube = tmp_path / "rt.cube"
    cc.write_cube(cube.grids[0], str(out_cube), "pytest roundtrip")
    rt = cc.parse_calculation_file(str(out_cube))
    assert pytest.approx(rt.grids[0].integrate(), rel=1e-4) == cube.grids[0].integrate()


def test_eos_fitter_and_work_function():
    pts = [
        cc.VolumeEnergyPoint(
            40.0 * (1.0 + 0.03 * i),
            cc.EquationOfStateFitter.evaluate_model(
                cc.EosModel.BirchMurnaghan3, 40.0 * (1.0 + 0.03 * i), -10.8, 40.0, 98.5, 4.2
            ),
        )
        for i in range(-3, 4)
    ]
    fit = cc.EquationOfStateFitter.fit(pts, cc.EosModel.BirchMurnaghan3)
    assert pytest.approx(fit.b0_gpa, abs=1e-3) == 98.5
    assert pytest.approx(fit.v0_a3, abs=1e-5) == 40.0
    assert not fit.ill_conditioned
