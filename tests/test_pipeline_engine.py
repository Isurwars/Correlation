import correlation as corr


def _make_fcc_cu(rep: int = 3) -> corr.Cell:
    a0 = 3.615
    box_l = rep * a0
    cell = corr.Cell([box_l, box_l, box_l, 90.0, 90.0, 90.0])
    basis = ((0.0, 0.0, 0.0), (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5))
    for ix in range(rep):
        for iy in range(rep):
            for iz in range(rep):
                for bx, by, bz in basis:
                    cell.add_atom("Cu", [(ix + bx) * a0, (iy + by) * a0, (iz + bz) * a0])
    return cell


def test_python_pipeline_engine_chaining_and_prefix_cache() -> None:
    cell = _make_fcc_cu(3)
    engine = corr.PipelineEngine(max_cache_entries=16)

    ptm_mod = corr.PTMModifier()
    csp_mod = corr.CSPModifier()
    engine.append(ptm_mod)
    engine.append(csp_mod)
    assert engine.modifier_count == 2

    state1 = engine.evaluate(cell)
    assert state1.attributes["ptm.fcc_count"] == 108
    assert "ptm.structure_type" in state1.cell.properties
    assert "csp" in state1.cell.properties
    assert engine.cache_stats().modifier_executions == 2

    # Identical evaluation hits full cache
    state2 = engine.evaluate(cell)
    assert state2.attributes["ptm.fcc_count"] == 108
    assert engine.cache_stats().hits == 1
    assert engine.cache_stats().modifier_executions == 2

    # Changing downstream CSP parameter reuses cached PTM prefix (only 1 execution!)
    new_csp = corr.CSPParams()
    new_csp.num_neighbors = 8
    csp_mod.params = new_csp
    state3 = engine.evaluate(cell)
    assert state3.attributes["ptm.fcc_count"] == 108
    assert engine.cache_stats().hits == 2
    assert engine.cache_stats().modifier_executions == 3
