# Test Fixture Provenance

All v5.2 parser fixtures under:
- `vasp/si_relax/` (`OUTCAR`, `OSZICAR`, `reference.json`)
- `vasp/gaas_lepsilon/` (`OUTCAR`, `reference.json`)
- `vasp/si_bands/` (`DOSCAR`, `PROCAR`, `reference.json`)
- `vasp/fe_spin/` (`OUTCAR`, `DOSCAR`, `PROCAR`, `reference.json`)
- `vasp/bi_soc/` (`PROCAR`, `reference.json`)
- `castep/si_relax.geom` (+ `.reference.json`)
- `castep/water.magres` (+ `.reference.json`)
- `cube/water_density.cube` (+ `.reference.json`)

are **analytically generated synthetic fixtures** produced by `scripts/generate_parser_fixtures.py` and cross-checked against `pymatgen` and `ASE`. No third-party calculation output is redistributed; all fixtures are licensed under the repository's AGPL-3.0-only license.
