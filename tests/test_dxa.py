import math
import correlation as corr


def _periodic_dipole_uz(pos_x: float, pos_y: float, box_x: float, box_y: float, b_mag: float) -> float:
    x1, y1 = 0.25 * box_x, 0.50 * box_y
    x2, y2 = 0.75 * box_x, 0.50 * box_y
    disp = 0.0
    for img_x in range(-2, 3):
        for img_y in range(-2, 3):
            sx = img_x * box_x
            sy = img_y * box_y
            disp += math.atan2(pos_y - (y1 + sy), pos_x - (x1 + sx))
            disp -= math.atan2(pos_y - (y2 + sy), pos_x - (x2 + sx))
    return (b_mag / (2.0 * math.pi)) * disp


def test_python_dxa_fcc_screw_dipole() -> None:
    a0 = 3.615
    ux = a0 / math.sqrt(2.0)
    uy = a0
    uz = a0 / math.sqrt(2.0)
    rep_x, rep_y, rep_z = 12, 8, 6
    bx, by, bz = rep_x * ux, rep_y * uy, rep_z * uz

    cell = corr.Cell([bx, by, bz, 90.0, 90.0, 90.0])
    basis = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.5))
    for ix in range(rep_x):
        for iy in range(rep_y):
            for iz in range(rep_z):
                for bx_f, by_f, bz_f in basis:
                    px = (ix + bx_f) * ux
                    py = (iy + by_f) * uy
                    pz = (iz + bz_f) * uz + _periodic_dipole_uz(px, py, bx, by, uz)
                    pz -= math.floor(pz / bz) * bz
                    cell.add_atom("Cu", [px, py, pz])

    params = corr.DXAParams()
    params.crystal_structure = corr.DXACrystalStructure.FCC
    params.ptm_rmsd_cutoff = 0.08

    res = corr.compute_dxa(cell, params, write_property=True)
    assert res.detected_structure == corr.DXACrystalStructure.FCC
    assert abs(res.lattice_constant_ang - a0) < 0.05
    assert len(res.segments) >= 2
    assert res.total_line_length_ang > 20.0
    assert res.dislocation_density_m2 > 0.0
    assert res.tube_count > 0
    assert "dxa.defect_mask" in cell.properties

    perfect = [s for s in res.segments if s.type == corr.DislocationType.FCC_Perfect_110]
    assert len(perfect) >= 2
    for seg in perfect:
        b_norm = math.sqrt(sum(c * c for c in seg.burgers_vector_crystal))
        assert abs(b_norm - math.sqrt(0.5)) < 1e-3
