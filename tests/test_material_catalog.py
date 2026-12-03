"""Regression tests for the versioned local material candidate catalog."""
import json
from pathlib import Path

import pytest

from molecular_lab.materials.catalog import (
    CATALOG_FORMAT,
    EvidenceKind,
    MaterialCandidate,
    MaterialCatalog,
    MaterialProperty,
    PropertyConstraint,
    load_bundled_material_catalog,
)


def sample_catalog():
    return MaterialCatalog((
        MaterialCandidate(
            material_id="si-pbe",
            formula="Si",
            elements=("Si",),
            evidence=EvidenceKind.LITERATURE,
            source="fixture source",
            properties={
                "band_gap": MaterialProperty(
                    1.12, "eV", EvidenceKind.EXPERIMENTAL,
                    source="fixture measurement", method="illustrative",
                ),
                "density": MaterialProperty(
                    2.33, "g/cm3", EvidenceKind.LITERATURE,
                    source="fixture reference",
                ),
            },
        ),
        MaterialCandidate(
            material_id="sio2-generated",
            formula="SiO2",
            elements=("O", "Si"),
            evidence=EvidenceKind.GENERATED,
            properties={},
        ),
        MaterialCandidate(
            material_id="unknown-gap",
            formula="SiC",
            elements=("Si", "C"),
            properties={
                "band_gap": MaterialProperty(2.4, "Ha", EvidenceKind.CALCULATED),
            },
        ),
    ))


def test_catalog_json_round_trip_preserves_evidence_and_property_provenance(tmp_path):
    catalog = sample_catalog()
    path = tmp_path / "catalog.json"

    catalog.write(path)
    restored = MaterialCatalog.read(path)

    assert restored.to_dict() == catalog.to_dict()
    prop = restored.candidates[0].properties["band_gap"]
    assert prop.evidence is EvidenceKind.EXPERIMENTAL
    assert prop.source == "fixture measurement"
    assert prop.method == "illustrative"
    assert not path.with_suffix(".json.tmp").exists()


def test_catalog_filter_formula_is_case_insensitive_and_elements_are_required():
    catalog = sample_catalog()

    matches = catalog.filter(formula="si", required_elements=("O",))

    assert [item.material_id for item in matches] == ["sio2-generated"]


def test_property_filter_uses_inclusive_bounds_and_exact_units():
    catalog = sample_catalog()

    matches = catalog.filter(constraints=(
        PropertyConstraint("band_gap", "eV", minimum=1.12, maximum=1.12),
    ))

    assert [item.material_id for item in matches] == ["si-pbe"]


def test_unknown_or_unit_mismatched_properties_do_not_match():
    catalog = sample_catalog()

    assert catalog.filter(constraints=(
        PropertyConstraint("band_gap", "eV", minimum=2.0),
    )) == ()


def test_duplicate_candidate_ids_are_rejected():
    item = sample_catalog().candidates[0]

    with pytest.raises(ValueError, match="IDs must be unique"):
        MaterialCatalog((item, item))


def test_catalog_rejects_unknown_format_and_invalid_candidate_container():
    with pytest.raises(ValueError, match="unsupported material catalog format"):
        MaterialCatalog.from_dict({"format": "future/v2", "candidates": []})

    with pytest.raises(ValueError, match="candidates must be a list"):
        MaterialCatalog.from_dict({"format": CATALOG_FORMAT, "candidates": {}})


def test_non_finite_property_values_are_rejected():
    with pytest.raises(ValueError, match="finite number"):
        MaterialProperty(float("nan"), "eV", EvidenceKind.CALCULATED)


def test_read_rejects_non_object_json_root(tmp_path):
    path = tmp_path / "bad.json"
    path.write_text(json.dumps([]), encoding="utf-8")

    with pytest.raises(ValueError, match="root must be an object"):
        MaterialCatalog.read(path)



def test_bundled_material_catalog_loads_offline_and_links_all_structure_records():
    root = Path(__file__).resolve().parents[1]
    catalog = load_bundled_material_catalog()
    assert len(catalog.candidates) == 14
    for item in catalog.candidates:
        structure_path = root / item.structure_file
        assert structure_path.is_file()
        assert item.source and ("COD" in item.source or "IUCr" in item.source)
        assert item.properties["lattice_a"].unit == "angstrom"
        assert item.properties["cell_volume"].unit == "angstrom^3"
        assert item.notes
    assert [item.material_id for item in catalog.filter(formula="NaCl")] == [
        "nacl-halite"
    ]
    assert [item.material_id for item in catalog.filter(
        required_elements=("Ti", "O")
    )] == ["tio2-rutile"]


def test_bundled_catalog_property_search_uses_exact_units_and_source_evidence():
    catalog = load_bundled_material_catalog()
    matches = catalog.filter(constraints=(
        PropertyConstraint("lattice_a", "angstrom", minimum=5.6, maximum=5.7),
    ))
    assert {item.material_id for item in matches} >= {
        "nacl-halite", "gaas-zincblende"
    }
    assert all(
        item.properties["lattice_a"].evidence is EvidenceKind.LITERATURE
        for item in matches
    )



def test_bundled_catalog_exposes_structured_phase_class_tags_and_license_metadata():
    catalog = load_bundled_material_catalog()
    assert [item.material_id for item in catalog.filter(
        material_class="semiconductor"
    )] == ["gaas-zincblende"]
    assert [item.material_id for item in catalog.filter(phase="rutile")] == [
        "tio2-rutile"
    ]
    assert {item.material_id for item in catalog.filter(tags=("oxide",))} == {
        "mgo-periclase", "tio2-rutile"
    }
    assert all(
        item.material_class and item.phase and item.structure_type
        and item.space_group and item.conditions and item.tags and item.license
        for item in catalog.candidates
    )
    restored = MaterialCatalog.from_dict(catalog.to_dict())
    assert restored.to_dict() == catalog.to_dict()
