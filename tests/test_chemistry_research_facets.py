"""Tests for independent, evidence-backed periodic-table research facets."""
import pytest

from molecular_lab.chemistry import all_elements
from molecular_lab.chemistry.research_facets import (
    get_element_research_facets,
    get_elements_by_research_facet,
    get_research_facet_definitions,
    research_facet_names,
    get_research_source,
)


def test_facet_model_covers_all_118_elements_and_keeps_unknown_distinct():
    assert len(all_elements()) == 118
    assert len(research_facet_names()) == 5
    for element in all_elements():
        facets = get_element_research_facets(element.symbol)
        assert set(facets) == set(research_facet_names())
        for facet_name, item in facets.items():
            seeded = (
                element.symbol == "Si" and facet_name == "elemental_phase"
            ) or (
                element.symbol in {"H", "N", "C", "O", "Cl", "F", "P", "S", "Si", "Br", "B", "I"}
                and facet_name == "molecular_bonding"
            ) or (
                element.symbol in {"Na", "Cl", "Mg", "O", "Zn", "S", "Ga", "As", "Ti"}
                and facet_name == "compound_crystal_roles"
            )
            assert (item["status"] == "unknown") is (not seeded)
            assert bool(item["evidence"]) is seeded


def test_silicon_elemental_phase_is_supported_by_cited_crystal_record():
    facet = get_element_research_facets("Si")["elemental_phase"]
    assert facet["status"] == "supported"
    assert facet["evidence"][0]["source_id"] == "iucr-silicon-diamond-reference"
    assert facet["evidence"][0]["confidence"] == "high"


def test_sourced_molecular_records_are_discoverable_and_unknown_is_not_negative():
    supported = {e.symbol for e in get_elements_by_research_facet("molecular_bonding")}
    unknown = {e.symbol for e in get_elements_by_research_facet(
        "molecular_bonding", statuses=("unknown",)
    )}
    assert {"H", "N", "C", "O", "Cl", "F"} <= supported
    assert len(unknown) == 106


def test_facets_are_independent_and_unknown_elements_remain_selectable():
    si = get_element_research_facets("Si")
    assert si["elemental_phase"]["status"] == "supported"
    assert si["molecular_bonding"]["status"] == "supported"
    assert si["compound_crystal_roles"]["status"] == "unknown"
    assert any(element.symbol == "Og" for element in all_elements())


def test_facet_definitions_are_available_and_unknown_facet_is_rejected():
    assert "coordination_complex_chemistry" in get_research_facet_definitions()
    with pytest.raises(ValueError, match="Unknown research facet"):
        get_elements_by_research_facet("not-a-facet")


def test_facet_results_are_defensive_copies():
    facets = get_element_research_facets("Si")
    facets["elemental_phase"]["status"] = "unknown"
    assert get_element_research_facets("Si")["elemental_phase"]["status"] == "supported"


def test_unknown_elements_remain_selectable_even_when_facet_search_is_narrow():
    # Facet queries are filters, not the source of the periodic-table selector.
    assert len(all_elements()) == 118
    assert get_element_research_facets("Og")["molecular_bonding"]["status"] == "unknown"


def test_molecular_evidence_points_to_nist_species_records():
    for symbol in ("H", "N", "C", "O", "Cl", "F", "P", "S", "Si", "Br", "B", "I"):
        evidence = get_element_research_facets(symbol)["molecular_bonding"]["evidence"]
        assert evidence
        assert evidence[0]["source_id"].startswith("nist-")



def test_expanded_nist_molecular_records_cover_sulfur_phosphorus_silicon_and_bromine():
    expected_sources = {
        "S": "nist-sulfur-dioxide-record",
        "P": "nist-phosphine-record",
        "Si": "nist-silane-record",
        "Br": "nist-hydrogen-bromide-record",
        "B": "nist-boron-trifluoride-record",
        "I": "nist-hydrogen-iodide-record",
    }
    for symbol, source_id in expected_sources.items():
        facet = get_element_research_facets(symbol)["molecular_bonding"]
        assert facet["status"] == "supported"
        assert any(item["source_id"] == source_id for item in facet["evidence"])


def test_silicon_has_independent_molecular_and_elemental_phase_evidence():
    facets = get_element_research_facets("Si")
    assert facets["molecular_bonding"]["status"] == "supported"
    assert facets["elemental_phase"]["status"] == "supported"
    assert facets["compound_crystal_roles"]["status"] == "unknown"



def test_research_source_lookup_returns_complete_defensive_source_metadata():
    source = get_research_source("nist-silane-record")
    assert source["publisher"] == "National Institute of Standards and Technology"
    assert source["url"].startswith("https://webbook.nist.gov/")
    source["url"] = "https://invalid.example/"
    assert get_research_source("nist-silane-record")["url"].startswith(
        "https://webbook.nist.gov/"
    )
    with pytest.raises(ValueError, match="Unknown research source"):
        get_research_source("not-a-source")



def test_every_non_unknown_facet_record_has_typed_evidence_and_complete_source_metadata():
    allowed_evidence_types = {
        "molecular_species_record",
        "crystallographic_reference",
    }
    for element in all_elements():
        for facet in get_element_research_facets(element.symbol).values():
            for evidence in facet["evidence"]:
                assert evidence["evidence_type"] in allowed_evidence_types
                assert evidence["conditions"]
                source = get_research_source(evidence["source_id"])
                assert source["title"]
                assert source["publisher"]
                assert source["source_type"] in {
                    "molecular_species_reference",
                    "crystallographic_reference",
                }
                assert source["accessed"]
                assert source["url"].startswith("https://")



def test_compound_crystal_roles_are_linked_to_bundled_cod_structures():
    expected_sources = {
        "Na": "cod-halite-9008678",
        "Cl": "cod-halite-9008678",
        "Mg": "cod-periclase-9008671",
        "O": "cod-periclase-9008671",
        "Zn": "cod-sphalerite-9000107",
        "S": "cod-sphalerite-9000107",
        "Ga": "cod-gaas-9008845",
        "As": "cod-gaas-9008845",
        "Ti": "cod-rutile-9009083",
    }
    for symbol, source_id in expected_sources.items():
        facet = get_element_research_facets(symbol)["compound_crystal_roles"]
        assert facet["status"] == "supported"
        assert any(item["source_id"] == source_id for item in facet["evidence"])
    supported = {
        item.symbol
        for item in get_elements_by_research_facet(
            "compound_crystal_roles", statuses=("supported",)
        )
    }
    assert supported == set(expected_sources)
