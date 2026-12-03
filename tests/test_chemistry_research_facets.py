"""Tests for independent, evidence-backed periodic-table research facets."""
import pytest

from molecular_lab.chemistry import all_elements
from molecular_lab.chemistry.research_facets import (
    get_element_research_facets,
    get_elements_by_research_facet,
    get_research_facet_definitions,
    research_facet_names,
)


def test_facet_model_covers_all_118_elements_and_keeps_unknown_distinct():
    assert len(all_elements()) == 118
    assert len(research_facet_names()) == 5
    for element in all_elements():
        facets = get_element_research_facets(element.symbol)
        assert set(facets) == set(research_facet_names())
        expected_unknown = not (
            element.symbol == "Si"
        )
        for facet_name, item in facets.items():
            is_seeded = element.symbol == "Si" and facet_name == "elemental_phase"
            assert (item["status"] == "unknown") is (not is_seeded)
            assert bool(item["evidence"]) is is_seeded


def test_silicon_elemental_phase_is_supported_by_cited_crystal_record():
    facet = get_element_research_facets("Si")["elemental_phase"]
    assert facet["status"] == "supported"
    assert facet["evidence"][0]["source_id"] == "iucr-silicon-diamond-reference"
    assert facet["evidence"][0]["confidence"] == "high"


def test_unknown_is_not_returned_as_a_negative_or_supported_result():
    supported = {e.symbol for e in get_elements_by_research_facet("elemental_phase")}
    unknown = {e.symbol for e in get_elements_by_research_facet(
        "molecular_bonding", statuses=("unknown",)
    )}
    assert "Si" in supported
    assert len(unknown) == 118


def test_facets_are_independent_and_unknown_elements_remain_selectable():
    si = get_element_research_facets("Si")
    assert si["elemental_phase"]["status"] == "supported"
    assert si["molecular_bonding"]["status"] == "unknown"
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
