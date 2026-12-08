from pathlib import Path
import correlation as corr


def test_python_pipeline_serializer_round_trip(tmp_path: Path) -> None:
    engine = corr.PipelineEngine()
    engine.append(corr.PTMModifier())
    engine.append(corr.ExpressionSelectionModifier("Position.Z < 5.0"))
    engine.append(corr.DeleteSelectedModifier())
    engine.append(corr.ReplicateModifier(2, 1, 1))

    corr_file = tmp_path / "session.corr"
    corr.save_pipeline_session(str(corr_file), engine, source_path="sim.dump", frame_index=3)
    assert corr_file.exists()

    session = corr.load_pipeline_session(str(corr_file))
    assert session.schema_version == 1
    assert session.source_path == "sim.dump"
    assert session.frame_index == 3
    assert len(session.modifiers) == 4
    assert session.modifiers[0].type_id == "calculator.ptm"
    assert session.modifiers[1].type_id == "modifier.expression_selection"
    assert session.modifiers[3].type_id == "modifier.replicate"

    # Also test JSON string round-trip
    json_str = corr.pipeline_to_json(engine, "sim.dump", 3)
    parsed = corr.pipeline_from_json(json_str)
    assert len(parsed.modifiers) == 4
