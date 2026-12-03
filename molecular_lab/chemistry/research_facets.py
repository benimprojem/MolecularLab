"""Evidence-backed, independent research facets for periodic-table elements."""
from __future__ import annotations

import json
from functools import lru_cache
from importlib.resources import files

from molecular_lab.chemistry.elements import Element, all_elements

_FORMAT = "molecular-lab-element-research-facets/v1"
_ALLOWED_STATUSES = {"unknown", "supported", "condition_dependent", "not_supported"}
_ALLOWED_EVIDENCE_TYPES = {"molecular_species_record", "crystallographic_reference"}
_ALLOWED_SOURCE_TYPES = {"molecular_species_reference", "crystallographic_reference"}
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
                source = sources.get(item.get("source_id"))
                if not isinstance(source, dict) or not source.get("url", "").startswith(("https://", "http://")):
                    raise RuntimeError(f"Missing or invalid source for {symbol}.{facet_name}")
                if source.get("source_type") not in _ALLOWED_SOURCE_TYPES:
                    raise RuntimeError(f"Unknown source type for {symbol}.{facet_name}")
                if not all(source.get(field) for field in ("title", "publisher", "accessed")):
                    raise RuntimeError(f"Incomplete source metadata for {symbol}.{facet_name}")
                if not item.get("evidence_id") or not item.get("statement"):
                    raise RuntimeError(f"Incomplete evidence identity/statement for {symbol}.{facet_name}")
                if item.get("confidence") not in {"high", "medium", "low"}:
                    raise RuntimeError(f"Invalid evidence confidence for {symbol}.{facet_name}")
                if item.get("evidence_type") not in _ALLOWED_EVIDENCE_TYPES:
                    raise RuntimeError(f"Unknown evidence type for {symbol}.{facet_name}")
                if not item.get("conditions"):
                    raise RuntimeError(f"Evidence needs explicit conditions: {symbol}.{facet_name}")
                if status == "not_supported" and not item.get("search_scope"):
                    raise RuntimeError(f"Not-supported claims need a documented search scope: {symbol}.{facet_name}")
    evidence_ids = []
    for record in records.values():
        for facet in record["facets"].values():
            evidence_ids.extend(item["evidence_id"] for item in facet["evidence"])
    if len(evidence_ids) != len(set(evidence_ids)):
        raise RuntimeError("Evidence IDs must be globally unique")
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


def get_research_source(source_id: str) -> dict:
    """Return a defensive copy of source metadata referenced by evidence records."""
    import copy

    try:
        return copy.deepcopy(_payload()["sources"][source_id])
    except KeyError as exc:
        raise ValueError(f"Unknown research source: {source_id!r}") from exc


def get_research_facet_definitions() -> dict:
    """Return a defensive copy of the facet descriptions."""
    import copy

    return copy.deepcopy(_payload()["facets"])


__all__ = [
    "research_facet_names",
    "get_element_research_facets",
    "get_elements_by_research_facet",
    "get_research_facet_definitions",
    "get_research_source",
]
