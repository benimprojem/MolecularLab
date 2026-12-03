"""Tests for deterministic supercells and defect materialization."""
from dataclasses import replace
from pathlib import Path

import pytest

from molecular_lab.structures import (
    CrystalDefect,
    DefectKind,
    apply_crystal_defects,
    make_supercell,
    read_crystal_structure,
)


ROOT = Path(__file__).resolve().parents[1]
SILICON = ROOT / "molecular_lab" / "materials" / "data" / "structures" / "si_diamond_primitive.json"


def silicon():
    return read_crystal_structure(SILICON)


def test_make_supercell_repeats_sites_and_scales_cell_volume():
    source = silicon()
    expanded = make_supercell(source, (2, 2, 2))
    assert len(expanded.sites) == len(source.sites) * 8
    assert len({site.site_id for site in expanded.sites}) == len(expanded.sites)
    assert expanded.cell_volume_angstrom3 == pytest.approx(
        source.cell_volume_angstrom3 * 8
    )
    assert expanded.lattice_vectors_angstrom[0][0] == pytest.approx(
        source.lattice_vectors_angstrom[0][0] * 2
    )
    assert all(
        0.0 <= coordinate < 1.0
        for site in expanded.sites
        for coordinate in site.fractional_coordinates
    )
    assert expanded.defects == ()
    assert expanded.space_group is None
    assert any("symmetry was not re-determined" in note for note in expanded.notes)


@pytest.mark.parametrize("repeats", [(0, 1, 1), (1, -1, 1), (True, 1, 1), (1, 1)])
def test_make_supercell_rejects_invalid_repeats(repeats):
    with pytest.raises(ValueError, match="three positive integers"):
        make_supercell(silicon(), repeats)


def test_make_supercell_rejects_repeating_a_nonperiodic_axis():
    source = replace(silicon(), periodic_boundary_conditions=(True, True, False))
    with pytest.raises(ValueError, match="non-periodic axis 2"):
        make_supercell(source, (1, 1, 2))


def test_make_supercell_requires_defects_to_be_materialized_explicitly():
    source = silicon()
    defect = CrystalDefect(
        defect_id="vac-si-1", kind=DefectKind.VACANCY,
        host_site_id=source.sites[0].site_id,
    )
    annotated = replace(source, defects=(defect,))
    with pytest.raises(ValueError, match="materialize defects explicitly"):
        make_supercell(annotated, (2, 2, 2))


def test_apply_vacancy_removes_host_site_and_updates_known_charge():
    source = silicon()
    host = source.sites[0]
    defect = CrystalDefect(
        defect_id="vac-si-1", kind=DefectKind.VACANCY,
        host_site_id=host.site_id, charge_state=1,
    )
    annotated = replace(source, defects=(defect,))
    result = apply_crystal_defects(annotated)
    assert len(result.sites) == len(source.sites) - 1
    assert host.site_id not in {site.site_id for site in result.sites}
    assert result.total_charge == 1
    assert result.defects == ()
    assert any("Applied vacancy" in note for note in result.notes)


def test_apply_substitution_preserves_site_identity_and_clears_stale_site_properties():
    source = silicon()
    host = source.sites[0]
    defect = CrystalDefect(
        defect_id="sub-si-b", kind=DefectKind.SUBSTITUTION,
        host_site_id=host.site_id, inserted_element="B", charge_state=0,
    )
    result = apply_crystal_defects(replace(source, defects=(defect,)))
    replaced = next(site for site in result.sites if site.site_id == host.site_id)
    assert replaced.element == "B"
    assert replaced.fractional_coordinates == host.fractional_coordinates
    assert replaced.oxidation_state is None
    assert replaced.magnetic_moment_mu_b is None
    assert result.total_charge == source.total_charge


def test_apply_interstitial_adds_a_new_site_and_records_charge():
    source = silicon()
    defect = CrystalDefect(
        defect_id="li-interstitial-1", kind=DefectKind.INTERSTITIAL,
        inserted_element="Li", fractional_coordinates=(0.5, 0.5, 0.5),
        charge_state=1,
    )
    result = apply_crystal_defects(source, (defect,))
    inserted = next(site for site in result.sites if site.site_id == defect.defect_id)
    assert inserted.element == "Li"
    assert inserted.fractional_coordinates == (0.5, 0.5, 0.5)
    assert result.total_charge == 1


def test_apply_antisite_materializes_as_site_species_exchange():
    source = silicon()
    host = source.sites[0]
    defect = CrystalDefect(
        defect_id="antisite-1", kind=DefectKind.ANTISITE,
        host_site_id=host.site_id, inserted_element="Ge",
    )
    result = apply_crystal_defects(source, (defect,))
    assert next(site for site in result.sites if site.site_id == host.site_id).element == "Ge"
    assert result.total_charge is None


def test_unknown_defect_charge_makes_total_charge_unknown_and_empty_input_is_noop():
    source = silicon()
    assert apply_crystal_defects(source) is source
    defect = CrystalDefect(
        defect_id="vac-unknown-charge", kind=DefectKind.VACANCY,
        host_site_id=source.sites[0].site_id,
    )
    result = apply_crystal_defects(source, (defect,))
    assert result.total_charge is None


def test_applying_two_defects_to_a_removed_host_is_rejected():
    source = silicon()
    host_id = source.sites[0].site_id
    defects = (
        CrystalDefect("vac-1", DefectKind.VACANCY, host_site_id=host_id),
        CrystalDefect("sub-1", DefectKind.SUBSTITUTION, host_site_id=host_id, inserted_element="B"),
    )
    with pytest.raises(ValueError, match="missing or already removed site"):
        apply_crystal_defects(source, defects)
