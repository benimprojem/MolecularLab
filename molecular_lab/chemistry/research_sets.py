"""Overlapping element research starting sets.

These sets help users choose an initial search scope; they are not chemical
capability classifications and never replace the complete periodic table.
"""
from __future__ import annotations

import json
from functools import lru_cache
from importlib.resources import files

from molecular_lab.chemistry.elements import Element, all_elements

_FORMAT = "molecular-lab-research-starting-sets/v1"


@lru_cache(maxsize=1)
def _payload() -> dict:
    path = files("molecular_lab.chemistry").joinpath(
        "data/research_starting_sets.json"
    )
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("format") != _FORMAT:
        raise RuntimeError(f"Unsupported research starting-set format: {data.get('format')!r}")
    known = {element.symbol for element in all_elements()}
    for key, record in data.get("sets", {}).items():
        symbols = record.get("symbols")
        if not isinstance(symbols, list) or len(symbols) != len(set(symbols)):
            raise RuntimeError(f"Invalid or duplicate symbols in research set {key!r}")
        unknown = set(symbols) - known
        if unknown:
            raise RuntimeError(f"Unknown element symbols in research set {key!r}: {sorted(unknown)}")
    return data


def research_starting_set_names() -> tuple[str, ...]:
    """Return available named starting-set IDs."""
    return tuple(_payload()["sets"])


def get_research_starting_set(name: str) -> tuple[Element, ...]:
    """Resolve a named starter set to periodic-table Element records."""
    try:
        symbols = _payload()["sets"][name]["symbols"]
    except KeyError as exc:
        raise ValueError(f"Unknown research starting set: {name!r}") from exc
    by_symbol = {element.symbol: element for element in all_elements()}
    return tuple(by_symbol[symbol] for symbol in symbols)


def get_research_starting_set_description(name: str) -> str:
    """Return the descriptive note for a named starting set."""
    try:
        return _payload()["sets"][name]["description"]
    except KeyError as exc:
        raise ValueError(f"Unknown research starting set: {name!r}") from exc


__all__ = [
    "research_starting_set_names",
    "get_research_starting_set",
    "get_research_starting_set_description",
]
