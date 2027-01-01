"""Integration tests for 4-code DFT decks, workspaces, workflow DAGs, NEB, and thermochemistry."""

import math
from pathlib import Path

import correlation


def _make_si_cell() -> correlation.Cell:
    cell = correlation.Cell([5.43, 5.43, 5.43, 90.0, 90.0, 90.0])
    cell.add_atom("Si", [0.0, 0.0, 0.0])
    cell.add_atom("Si", [1.3575, 1.3575, 1.3575])
    return cell


def test_generate_dft_decks_all_four_codes() -> None:
    cell = _make_si_cell()
    for code, expected_file in [
        (correlation.DftCode.VASP, "INCAR"),
        (correlation.DftCode.CASTEP, "si.param"),
        (correlation.DftCode.QuantumEspresso, "si.pw.in"),
        (correlation.DftCode.DMol3, "si.input"),
    ]:
        spec = correlation.DftTaskSpec()
        spec.code = code
        spec.task = correlation.DftTaskType.Relax
        spec.seed_name = "si"
        files = correlation.generate_dft_deck(cell, spec)
        assert expected_file in files


def test_workspace_and_workflow_dag_roundtrip(tmp_path: Path) -> None:
    ws_dir = tmp_path / "si_project"
    manifest = correlation.create_workspace(str(ws_dir), "Si_Study")
    assert manifest.project_name == "Si_Study"

    dag = correlation.WorkflowDag.make_relax_bands_dos_template(
        correlation.DftCode.QuantumEspresso
    )
    assert dag.topological_order()[0] == "relax"

    wf_dir = ws_dir / "workflows" / "si_bands"
    stages = correlation.generate_workflow(_make_si_cell(), dag, str(wf_dir))
    assert len(stages) == 4
    assert (wf_dir / "submit_all.sh").exists()

    summary = correlation.aggregate_workflow(str(wf_dir))
    assert len(summary) == 4
    assert summary[0].node_id == "relax"


def test_thermochemistry_and_neb_profile() -> None:
    thermo = correlation.compute_thermochemistry(-100.0, [1000.0, 2000.0], 300.0)
    assert math.isclose(thermo.zpe_ev, 0.5 * 3000.0 * 1.239841984e-4, rel_tol=1e-6)

    neb = correlation.analyze_neb_profile([0.0, 0.5, 1.1, 0.3, -0.2], 20)
    assert math.isclose(neb.reaction_energy_ev, -0.2, abs_tol=1e-9)
    assert neb.forward_barrier_ev >= 1.1 - 1e-9
