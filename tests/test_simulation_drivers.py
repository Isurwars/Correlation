"""Python binding & physics validation tests for v5.4 ML Compute drivers and IR/Raman."""

import importlib
import numpy as np

corr = importlib.import_module("_correlation")


class HarmonicPythonModel(corr.MLIPInterface):
    """Analytic harmonic potential implemented in Python via MLIPInterface trampoline."""

    def __init__(self, eq_positions: np.ndarray, spring_k: float = 4.0) -> None:
        super().__init__()
        self._eq = np.asarray(eq_positions, dtype=np.float64)
        self._k = float(spring_k)

    def get_model_name(self) -> str:
        return "HarmonicPythonModel"

    def evaluate(self, cell: object) -> object:
        pos = np.array([atom.position for atom in cell.atoms], dtype=np.float64)  # type: ignore[attr-defined]
        disp = pos - self._eq
        out = corr.MLIPOutput()
        out.total_energy = float(0.5 * self._k * np.sum(disp * disp))
        out.forces = -self._k * disp
        return out


class DoubleWellPythonModel(corr.MLIPInterface):
    """Analytic double-well V(x) = E_b * ((x - 5)^2 - 1)^2 + 2*(y-5)^2 + 2*(z-5)^2."""

    def __init__(self, barrier_ev: float = 0.75) -> None:
        super().__init__()
        self._eb = float(barrier_ev)

    def get_model_name(self) -> str:
        return "DoubleWellPythonModel"

    def evaluate(self, cell: object) -> object:
        pos = np.array([atom.position for atom in cell.atoms], dtype=np.float64)  # type: ignore[attr-defined]
        dx = pos[:, 0] - 5.0
        dy = pos[:, 1] - 5.0
        dz = pos[:, 2] - 5.0
        term = dx * dx - 1.0
        energy = float(np.sum(self._eb * term * term + 2.0 * (dy * dy + dz * dz)))
        forces = np.column_stack((-4.0 * self._eb * dx * term, -4.0 * dy, -4.0 * dz))
        out = corr.MLIPOutput()
        out.total_energy = energy
        out.forces = forces
        return out


def _make_cell(positions: list[list[float]]) -> object:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    for pos in positions:
        cell.add_atom("Si", pos)
    return cell


def test_python_mlip_geometry_optimizer_fire_and_lbfgs() -> None:
    eq_pos = np.array([[2.0, 2.0, 2.0], [6.0, 6.0, 6.0]])
    model = HarmonicPythonModel(eq_pos, spring_k=4.0)
    cell = _make_cell([[2.3, 1.8, 2.2], [5.7, 6.4, 5.9]])

    fire_opts = corr.GeometryOptimizationOptions()
    fire_opts.method = corr.OptimizerMethod.FIRE
    fire_opts.fmax_ev_a = 1e-4
    fire_res = corr.GeometryOptimizer.optimize(cell, model, fire_opts)
    assert fire_res.converged
    assert fire_res.final_fmax_ev_a < 1e-4
    assert abs(fire_res.final_energy_ev) < 1e-6

    lbfgs_opts = corr.GeometryOptimizationOptions()
    lbfgs_opts.method = corr.OptimizerMethod.LBFGS
    lbfgs_opts.fmax_ev_a = 1e-4
    lbfgs_res = corr.GeometryOptimizer.optimize(cell, model, lbfgs_opts)
    assert lbfgs_res.converged
    assert lbfgs_res.final_fmax_ev_a < 1e-4


def test_python_mlip_md_driver_nve_and_nvt() -> None:
    eq_pos = np.array([[2.5, 2.5, 2.5], [7.5, 7.5, 7.5]])
    model = HarmonicPythonModel(eq_pos, spring_k=3.0)
    cell = _make_cell([[2.7, 2.5, 2.5], [7.3, 7.5, 7.5]])

    nve_opts = corr.MDOptions()
    nve_opts.ensemble = corr.MDEnsemble.NVE
    nve_opts.num_steps = 100
    nve_opts.timestep_fs = 0.5
    nve_opts.trajectory_stride = 25
    nve_res = corr.MDDriver.run(cell, model, nve_opts)
    assert abs(nve_res.energy_drift_ev) < 1e-2

    nvt_opts = corr.MDOptions()
    nvt_opts.ensemble = corr.MDEnsemble.NVTLangevin
    nvt_opts.num_steps = 80
    nvt_opts.temperature_k = 300.0
    nvt_res = corr.MDDriver.run(cell, model, nvt_opts)
    assert nvt_res.mean_temperature_k > 0.0


def test_python_mlip_ci_neb_barrier() -> None:
    model = DoubleWellPythonModel(barrier_ev=0.75)
    start_cell = _make_cell([[4.0, 5.0, 5.0]])
    end_cell = _make_cell([[6.0, 5.0, 5.0]])

    neb_opts = corr.NEBOptions()
    neb_opts.num_images = 7
    neb_opts.climbing_image = True
    neb_opts.fmax_ev_a = 1e-3
    neb_opts.max_steps = 400
    neb_res = corr.NEBDriver.run(start_cell, end_cell, model, neb_opts)
    assert neb_res.converged
    assert abs(neb_res.forward_barrier_ev - 0.75) < 0.02
    assert abs(neb_res.reverse_barrier_ev - 0.75) < 0.02


def test_python_infrared_raman_calculator_binding() -> None:
    assert hasattr(corr, "InfraredRamanCalculator")
    assert hasattr(corr, "VibrationalSpectrumOptions")
    assert hasattr(corr, "VibrationalSpectrumResult")


def test_python_optical_properties_and_mtk_npt() -> None:
    energies = np.linspace(0.0, 20.0, 201)
    eps2 = 5.0 * np.exp(-0.5 * ((energies - 4.0) / 0.6) ** 2)
    opt = corr.OpticalPropertiesCalculator.from_imaginary_dielectric(
        energies.tolist(), eps2.tolist(), 0.05
    )
    assert opt.static_dielectric_eps0 > 1.2
    assert opt.f_sum_integral_ev2 > 5.0
    assert hasattr(corr.MDEnsemble, "NPTMTK")
    assert hasattr(corr, "PhonopyExporter")
