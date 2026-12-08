import math
import correlation as corr


def test_python_expression_vm_and_core_modifiers() -> None:
    cell = corr.Cell([10.0, 10.0, 10.0, 90.0, 90.0, 90.0])
    cell.add_atom("Cu", [1.0, 2.0, 1.0])
    cell.add_atom("Cu", [3.0, 4.0, 6.0])
    cell.add_atom("Fe", [7.0, 8.0, 9.0])

    vals = corr.evaluate_expression(cell, "hypot(Position.X, Position.Y) + ParticleIndex")
    assert len(vals) == 3
    assert abs(vals[0] - math.hypot(1.0, 2.0)) < 1e-6
    assert abs(vals[1] - (math.hypot(3.0, 4.0) + 1.0)) < 1e-6

    engine = corr.PipelineEngine()
    engine.append(corr.ComputePropertyModifier("r_xy", "hypot(Position.X, Position.Y)"))
    engine.append(corr.ExpressionSelectionModifier("Position.Z < 5.0"))
    engine.append(corr.DeleteSelectedModifier())
    engine.append(corr.ReplicateModifier(2, 1, 1))

    state = engine.evaluate(cell)
    assert state.cell.atom_count == 4
    assert state.attributes["delete.count"] == 1
    assert "r_xy" in state.cell.properties
