"""Tests for overlapping, non-exclusive element research sets."""
import pytest

from molecular_lab.chemistry.elements import all_elements
from molecular_lab.chemistry.research_sets import (
    get_research_starting_set,
    get_research_starting_set_description,
    research_starting_set_names,
)


def test_all_118_elements_are_available_in_full_research_set():
    elements = get_research_starting_set("all_elements")
    assert len(elements) == 118
    assert elements == all_elements()


def test_research_starting_sets_are_overlapping_not_exclusive():
    molecular = {item.symbol for item in get_research_starting_set("molecular_bonding_starters")}
    crystal = {item.symbol for item in get_research_starting_set("crystal_structure_starters")}
    combined = {item.symbol for item in get_research_starting_set("combined_starters")}
    assert molecular & crystal
    assert combined == molecular | crystal
    assert {"H", "C", "N", "O"} <= molecular
    assert {"Si", "Fe", "Cu"} <= crystal


def test_every_named_set_has_unique_known_elements_and_description():
    for name in research_starting_set_names():
        elements = get_research_starting_set(name)
        assert elements
        assert len(elements) == len({item.symbol for item in elements})
        assert get_research_starting_set_description(name)


def test_unknown_research_set_is_rejected():
    with pytest.raises(ValueError, match="Unknown research starting set"):
        get_research_starting_set("does-not-exist")
