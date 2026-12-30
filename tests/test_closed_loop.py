"""Python binding & physics validation tests for v6.0 Closed Loop workflows."""

import importlib
from pathlib import Path
import numpy as np

corr = importlib.import_module("_correlation")


class VariancePythonModel(corr.MLIPInterface):
    """Analytic MLIP returning committee variance proportional to bond stretch."""

    def get_model_name(self) -> str:
        return "VariancePythonModel"

    def evaluate(self, cell: object) -> object:
        pos = np.array([atom.position for atom in cell.atoms], dtype=np.float64)  # type: ignore[attr-defined]
        dist = float(np.linalg.norm(pos[1] - pos[0]))
        out = corr.MLIPOutput()
        out.total_energy = 0.5 * (dist - 2.0) ** 2
        out.energy_variance = (dist - 2.0) ** 2
        out.force_variances = [abs(dist - 2.0), abs(dist - 2.0)]
        return out


def _make_cell(d_x: float) -> object:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Si", [2.0, 5.0, 5.0])
    cell.add_atom("Si", [2.0 + d_x, 5.0, 5.0])
    return cell


def test_active_learning_uncertainty_and_deck_export(tmp_path: Path) -> None:
    traj = corr.Trajectory()
    for dx in (2.0, 4.2, 2.1, 3.0):
        traj.add_frame(_make_cell(dx))

    opts = corr.ActiveLearningOptions()
    opts.strategy = corr.SelectionStrategy.CommitteeUncertainty
    opts.num_select = 2
    res = corr.ActiveLearningSelector.select(traj, VariancePythonModel(), opts)
    assert len(res.selected) == 2
    assert res.selected[0].frame_index == 1

    dirs = corr.ActiveLearningSelector.export_decks(traj, res.selected, str(tmp_path), opts)
    assert len(dirs) == 2
    assert (tmp_path / dirs[0] / "POSCAR").exists()


def test_convergence_sweep_and_hpc_batcher(tmp_path: Path) -> None:
    cell = _make_cell(2.35)
    spec = corr.ConvergenceSweepSpec()
    spec.code = corr.ConvergenceCode.VASP
    spec.kind = corr.ConvergenceSweepKind.CutoffEnergy
    spec.values = [350.0, 450.0, 550.0]

    deck = corr.ConvergenceWorkflow.generate_sweep(cell, spec)
    assert "encut_350/INCAR" in deck.files
    assert "encut_550/POSCAR" in deck.files

    job = corr.HpcJobSpec()
    job.scheduler = corr.HpcScheduler.Slurm
    job.use_job_array = True
    script_path = corr.HpcJobBatcher.write_batch_script(
        str(tmp_path), ["encut_350", "encut_450", "encut_550"], job
    )
    content = Path(script_path).read_text(encoding="utf-8")
    assert "#SBATCH --array=0-2" in content


def test_convex_hull_binary_phase_stability() -> None:
    entries = [
        corr.PhaseEntry("Li", {"Li": 1.0}, -1.0),
        corr.PhaseEntry("Si", {"Si": 1.0}, -5.0),
        corr.PhaseEntry("LiSi", {"Li": 1.0, "Si": 1.0}, -6.8),
        corr.PhaseEntry("LiSi_meta", {"Li": 1.0, "Si": 1.0}, -6.5),
    ]
    res = corr.ConvexHullAnalyzer.analyze(entries)
    assert res.entries[2].is_stable
    assert not res.entries[3].is_stable
    assert abs(res.entries[3].energy_above_hull_ev_per_atom - 0.15) < 1e-6
