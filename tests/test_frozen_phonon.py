"""Python binding tests for FrozenPhononCalculator."""

import math
import numpy as np
import pytest

import correlation as corr


class HarmonicChainPythonMLIP(corr.MLIPInterface):
    """Exact 1D periodic harmonic chain implemented in Python."""

    def __init__(self, kx: float, ky: float, kz: float, eq_spacing: float) -> None:
        super().__init__()
        self.kx = kx
        self.ky = ky
        self.kz = kz
        self.eq_spacing = eq_spacing

    def get_model_name(self) -> str:
        return "HarmonicChainPythonMLIP"

    def evaluate(self, cell: corr.Cell) -> corr.MLIPOutput:
        atoms = cell.atoms
        n = len(atoms)
        forces = np.zeros((n, 3), dtype=np.float32)
        lx = float(cell.lattice_vectors[0][0])
        for i in range(n):
            nxt = (i + 1) % n
            pi = atoms[i].position
            pn = atoms[nxt].position
            dx = float(pn[0]) - float(pi[0])
            dx -= lx * round(dx / lx)
            fx = self.kx * (dx - self.eq_spacing)
            fy = self.ky * (float(pn[1]) - float(pi[1]))
            fz = self.kz * (float(pn[2]) - float(pi[2]))
            forces[i, 0] += fx
            forces[i, 1] += fy
            forces[i, 2] += fz
            forces[nxt, 0] -= fx
            forces[nxt, 1] -= fy
            forces[nxt, 2] -= fz

        out = corr.MLIPOutput()
        out.forces = forces
        return out


def test_python_mlip_frozen_phonon_dispersion_and_dos() -> None:
    prim = corr.Cell([3.0, 0.0, 0.0], [0.0, 12.0, 0.0], [0.0, 0.0, 12.0])
    prim.add_atom("Si", [0.0, 0.0, 0.0])

    model = HarmonicChainPythonMLIP(kx=10.0, ky=4.0, kz=2.0, eq_spacing=3.0)
    params = corr.FrozenPhononParams()
    params.model = model
    params.displacement_step = 0.02
    params.supercell_dims = [4, 1, 1]
    params.q_mesh = [8, 1, 1]
    params.band_path = [corr.QPointPathSegment([0.0, 0.0, 0.0], [0.5, 0.0, 0.0], "G", "X", 9)]
    params.temperatures_k = [0.0, 300.0]

    res = corr.FrozenPhononCalculator.calculate(prim, params)
    assert res.num_prim_atoms == 1
    assert res.num_super_atoms == 4
    assert res.imaginary_mode_count == 0
    assert res.force_constants.shape == (3, 12)
    assert res.gamma_modes.eigenvectors.shape == (3, 3)

    # Check exact zone-boundary longitudinal frequency (Si mass = 28.085 Da)
    expected_x = 2.0 * math.sqrt(10.0 / 28.085) * 15.633302300230191
    assert res.dispersion.bands_thz[-1][2] == pytest.approx(expected_x, abs=0.05)

    # Check Phonon DOS histogram & thermodynamics
    assert "Total" in res.phonon_dos.partials
    assert "Si" in res.phonon_dos.partials
    assert len(res.thermodynamics) == 2
    assert res.thermodynamics[0].zpe_ev_per_atom > 0.0
    assert res.thermodynamics[1].heat_capacity_kb_per_atom > 0.0


def test_calculate_from_precomputed_force_constants() -> None:
    prim = corr.Cell([3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0])
    prim.add_atom("Si", [0.0, 0.0, 0.0])
    mapping = corr.FrozenPhononCalculator.build_supercell(prim, [1, 1, 1])

    fc = np.diag([-4.0, 5.0, 5.0]).astype(np.float64)
    params = corr.FrozenPhononParams()
    params.temperatures_k = [300.0]

    res = corr.FrozenPhononCalculator.calculate_from_force_constants(prim, mapping, fc, params)
    assert res.imaginary_mode_count == 1
    assert res.gamma_modes.frequencies_thz[0] < -1.0
    assert res.gamma_modes.frequencies_thz[1] > 1.0
