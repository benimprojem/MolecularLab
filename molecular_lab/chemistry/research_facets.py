"""Evidence-backed, independent research facets for periodic-table elements."""
from __future__ import annotations

import json
from functools import lru_cache
from importlib.resources import files

from molecular_lab.chemistry.elements import Element, all_elements

_FORMAT = "molecular-lab-element-research-facets/v1"
_ALLOWED_STATUSES = {"unknown", "supported", "condition_dependent", "not_supported"}
_REQUIRED_FACETS = {
    "molecular_bonding",
    "elemental_phase",
    "compound_crystal_roles",
    "coordination_complex_chemistry",
    "special_conditions",
}


@lru_cache(maxsize=1)
def _payload() -> dict:
    path = files("molecular_lab.chemistry").joinpath(
        "data/element_research_facets.json"
    )
    data = json.loads(path.read_text(encoding="utf-8"))
    if data.get("format") != _FORMAT:
        raise RuntimeError("Unsupported element research-facet format")
    known = {element.symbol: element for element in all_elements()}
    records = data.get("elements")
    if not isinstance(records, dict) or set(records) != set(known):
        raise RuntimeError("Research facets must cover exactly all 118 elements")
    facets = data.get("facets")
    if not isinstance(facets, dict) or set(facets) != _REQUIRED_FACETS:
        raise RuntimeError("Research-facet definitions do not match the required schema")
    sources = data.get("sources", {})
    for symbol, record in records.items():
        if record.get("atomic_number") != known[symbol].atomic_number:
            raise RuntimeError(f"Atomic-number mismatch for {symbol}")
        values = record.get("facets")
        if not isinstance(values, dict) or set(values) != _REQUIRED_FACETS:
            raise RuntimeError(f"Facet coverage mismatch for {symbol}")
        for facet_name, facet in values.items():
            status = facet.get("status")
            evidence = facet.get("evidence")
            if status not in _ALLOWED_STATUSES or not isinstance(evidence, list):
                raise RuntimeError(f"Invalid facet record: {symbol}.{facet_name}")
            if status == "unknown" and evidence:
                raise RuntimeError(f"Unknown facet cannot contain evidence: {symbol}.{facet_name}")
            if status != "unknown" and not evidence:
                raise RuntimeError(f"Classified facet requires evidence: {symbol}.{facet_name}")
            for item in evidence:
                if item.get("applies_to") != facet_name:
                    raise RuntimeError(f"Evidence facet mismatch: {symbol}.{facet_name}")
                if item.get("source_id") not in sources:
                    raise RuntimeError(f"Missing source for {symbol}.{facet_name}")
                if not item.get("statement") or not item.get("confidence"):
                    raise RuntimeError(f"Incomplete evidence for {symbol}.{facet_name}")
    return data


def research_facet_names() -> tuple[str, ...]:
    """Return independent facet identifiers in schema order."""
    return tuple(_payload()["facets"])


def get_element_research_facets(symbol: str) -> dict:
    """Return a defensive copy of one element's independent facet records."""
    import copy

    try:
        return copy.deepcopy(_payload()["elements"][symbol]["facets"])
    except KeyError as exc:
        raise ValueError(f"Unknown element symbol: {symbol!r}") from exc


def get_elements_by_research_facet(
    facet: str, *, statuses: tuple[str, ...] = ("supported", "condition_dependent")
) -> tuple[Element, ...]:
    """Find elements matching a facet status; this never limits explicit selection."""
    data = _payload()
    if facet not in data["facets"]:
        raise ValueError(f"Unknown research facet: {facet!r}")
    if not statuses or set(statuses) - _ALLOWED_STATUSES:
        raise ValueError("statuses must contain one or more supported facet statuses")
    by_symbol = {item.symbol: item for item in all_elements()}
    return tuple(
        by_symbol[symbol]
        for symbol, record in data["elements"].items()
        if record["facets"][facet]["status"] in statuses
    )


def get_research_facet_definitions() -> dict:
    """Return a defensive copy of the facet descriptions."""
    import copy

    return copy.deepcopy(_payload()["facets"])


__all__ = [
    "research_facet_names",
    "get_element_research_facets",
    "get_elements_by_research_facet",
    "get_research_facet_definitions",
]
