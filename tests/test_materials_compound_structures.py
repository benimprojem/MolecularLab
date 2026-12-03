"""Regression tests for the initial COD-backed compound crystal set."""
from pathlib import Path

from molecular_lab.structures.io import read_crystal_structure


ROOT = Path(__file__).resolve().parents[1]
STRUCTURES = {
    "nacl_halite.json": ({"Na": 4.0, "Cl": 4.0}, "Fm-3m (No. 225)", "9008678"),
    "mgo_periclase.json": ({"Mg": 4.0, "O": 4.0}, "Fm-3m (No. 225)", "9008671"),
    "zns_sphalerite.json": ({"Zn": 4.0, "S": 4.0}, "F-43m (No. 216)", "9000107"),
    "gaas_zincblende.json": ({"As": 4.0, "Ga": 4.0}, "F-43m (No. 216)", "9008845"),
    "tio2_rutile.json": ({"O": 4.0, "Ti": 2.0}, "P42/mnm (No. 136)", "9009083"),
}


def test_initial_cod_compound_structures_parse_and_preserve_provenance():
    root = ROOT / "molecular_lab" / "materials" / "data" / "structures"
    assert (root / "LICENSE.CC0-1.0.txt").is_file()
    for filename, (composition, space_group, cod_id) in STRUCTURES.items():
        structure = read_crystal_structure(root / filename)
        assert structure.composition_by_site == composition
        assert structure.space_group == space_group
        assert len(structure.sites) == sum(composition.values())
        assert f"COD) {cod_id}" in structure.source
        assert f"/{cod_id}.cif" in structure.source
        assert "Wyckoff" in structure.source or "Skinner" in structure.source
        assert any("CC0" in note for note in structure.notes)
        assert structure.cell_volume_angstrom3 > 0
        assert len({
            tuple(round(value % 1.0, 8) for value in site.fractional_coordinates)
            for site in structure.sites
        }) == len(structure.sites)
