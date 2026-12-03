"""Regression tests for the initial COD-backed elemental crystal set."""
from pathlib import Path

from molecular_lab.structures.io import read_crystal_structure


ROOT = Path(__file__).resolve().parents[1]
STRUCTURES = {
    "fe_alpha_bcc.json": ("Fe", 2, "Im-3m (No. 229)", "9008536"),
    "al_fcc.json": ("Al", 4, "Fm-3m (No. 225)", "9008460"),
    "cu_fcc.json": ("Cu", 4, "Fm-3m (No. 225)", "9008468"),
    "mg_hcp.json": ("Mg", 2, "P63/mmc (No. 194)", "9008506"),
    "zn_hcp.json": ("Zn", 2, "P63/mmc (No. 194)", "9008522"),
    "au_fcc.json": ("Au", 4, "Fm-3m (No. 225)", "9008463"),
    "ag_fcc.json": ("Ag", 4, "Fm-3m (No. 225)", "9008459"),
    "c_diamond_cubic.json": ("C", 8, "Fd-3m (No. 227)", "9008564"),
}


def test_initial_cod_elemental_structures_parse_and_preserve_provenance():
    root = ROOT / "molecular_lab" / "materials" / "data" / "structures"
    assert len(STRUCTURES) == 8
    assert (root / "LICENSE.CC0-1.0.txt").is_file()
    for filename, (symbol, site_count, space_group, cod_id) in STRUCTURES.items():
        structure = read_crystal_structure(root / filename)
        assert structure.sites
        assert structure.space_group == space_group
        assert len(structure.sites) == site_count
        assert structure.composition_by_site == {symbol: float(site_count)}
        assert f"COD) {cod_id}" in structure.source
        assert f"/{cod_id}.cif" in structure.source
        assert any("CC0" in note for note in structure.notes)
        assert len({site.site_id for site in structure.sites}) == site_count
        assert all(
            0.0 <= coordinate < 1.0
            for site in structure.sites
            for coordinate in site.fractional_coordinates
        )
        assert structure.cell_volume_angstrom3 > 0


def test_elemental_structures_are_distinct_reference_phases_not_material_guesses():
    root = ROOT / "molecular_lab" / "materials" / "data" / "structures"
    fe = read_crystal_structure(root / "fe_alpha_bcc.json")
    c = read_crystal_structure(root / "c_diamond_cubic.json")
    assert fe.structure_id == "iron-alpha-bcc"
    assert c.structure_id == "carbon-diamond-cubic"
    assert fe.space_group != c.space_group
    assert any("temperature is not specified" in note for note in fe.notes)
