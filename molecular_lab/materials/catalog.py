"""Versioned, provenance-aware local material candidate catalog.

The catalog stores evidence records; it does not infer missing physical properties.
"""
from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
import json
import math
from pathlib import Path
from importlib.resources import files
from typing import Any, Mapping

CATALOG_FORMAT = "molecular-lab-material-catalog/v1"

BUNDLED_CATALOG_RESOURCE = "materials/data/material_catalog.json"


def load_bundled_material_catalog() -> "MaterialCatalog":
    """Load the versioned built-in material catalog without network access."""
    resource = files("molecular_lab").joinpath(*BUNDLED_CATALOG_RESOURCE.split("/"))
    data = json.loads(resource.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError("bundled material catalog root must be an object")
    return MaterialCatalog.from_dict(data)



class EvidenceKind(str, Enum):
    GENERATED = "generated"
    CALCULATED = "calculated"
    LITERATURE = "literature"
    EXPERIMENTAL = "experimentally_validated"


@dataclass(frozen=True, slots=True)
class MaterialProperty:
    value: float
    unit: str
    evidence: EvidenceKind
    source: str = ""
    method: str = ""

    def __post_init__(self):
        if isinstance(self.value, bool) or not isinstance(self.value, (int, float)) or not math.isfinite(self.value):
            raise ValueError("property value must be a finite number")
        if not isinstance(self.unit, str) or not self.unit.strip():
            raise ValueError("property unit is required")
        if not isinstance(self.evidence, EvidenceKind):
            object.__setattr__(self, "evidence", EvidenceKind(self.evidence))


@dataclass(frozen=True, slots=True)
class MaterialCandidate:
    material_id: str
    formula: str
    elements: tuple[str, ...]
    structure_file: str = ""
    properties: Mapping[str, MaterialProperty] | None = None
    evidence: EvidenceKind = EvidenceKind.GENERATED
    source: str = ""
    notes: str = ""

    def __post_init__(self):
        if not self.material_id.strip():
            raise ValueError("material_id is required")
        if not self.formula.strip():
            raise ValueError("formula is required")
        elements = tuple(sorted(set(self.elements)))
        if not elements or any(not item or not item[0].isupper() for item in elements):
            raise ValueError("elements must contain canonical element symbols")
        if not isinstance(self.evidence, EvidenceKind):
            object.__setattr__(self, "evidence", EvidenceKind(self.evidence))
        properties = dict(self.properties or {})
        if any(not key.strip() or not isinstance(value, MaterialProperty) for key, value in properties.items()):
            raise ValueError("properties must map non-empty names to MaterialProperty records")
        object.__setattr__(self, "elements", elements)
        object.__setattr__(self, "properties", properties)


@dataclass(frozen=True, slots=True)
class PropertyConstraint:
    name: str
    unit: str
    minimum: float | None = None
    maximum: float | None = None

    def __post_init__(self):
        if not self.name.strip() or not self.unit.strip():
            raise ValueError("property constraint requires name and unit")
        for value in (self.minimum, self.maximum):
            if value is not None and (isinstance(value, bool) or not math.isfinite(value)):
                raise ValueError("property bounds must be finite")
        if self.minimum is not None and self.maximum is not None and self.minimum > self.maximum:
            raise ValueError("property minimum cannot exceed maximum")


@dataclass(frozen=True, slots=True)
class MaterialCatalog:
    candidates: tuple[MaterialCandidate, ...]

    def __post_init__(self):
        ids = [item.material_id for item in self.candidates]
        if len(ids) != len(set(ids)):
            raise ValueError("material candidate IDs must be unique")

    def filter(
        self, *, formula: str = "", required_elements: tuple[str, ...] = (),
        constraints: tuple[PropertyConstraint, ...] = (),
    ) -> tuple[MaterialCandidate, ...]:
        formula_key = formula.strip().casefold()
        required = set(required_elements)
        result = []
        for item in self.candidates:
            if formula_key and formula_key not in item.formula.casefold():
                continue
            if not required.issubset(set(item.elements)):
                continue
            matched = True
            for constraint in constraints:
                prop = item.properties.get(constraint.name)
                if prop is None or prop.unit != constraint.unit:
                    matched = False
                    break
                if constraint.minimum is not None and prop.value < constraint.minimum:
                    matched = False
                    break
                if constraint.maximum is not None and prop.value > constraint.maximum:
                    matched = False
                    break
            if matched:
                result.append(item)
        return tuple(result)

    def to_dict(self) -> dict[str, Any]:
        candidates = []
        for item in self.candidates:
            candidates.append({
                "material_id": item.material_id,
                "formula": item.formula,
                "elements": list(item.elements),
                "structure_file": item.structure_file,
                "evidence": item.evidence.value,
                "source": item.source,
                "notes": item.notes,
                "properties": {
                    name: {
                        "value": prop.value, "unit": prop.unit,
                        "evidence": prop.evidence.value, "source": prop.source,
                        "method": prop.method,
                    }
                    for name, prop in item.properties.items()
                },
            })
        return {"format": CATALOG_FORMAT, "candidates": candidates}

    @classmethod
    def from_dict(cls, data: Mapping[str, Any]) -> "MaterialCatalog":
        if data.get("format") != CATALOG_FORMAT:
            raise ValueError(f"unsupported material catalog format; expected {CATALOG_FORMAT}")
        records = data.get("candidates")
        if not isinstance(records, list):
            raise ValueError("catalog candidates must be a list")
        candidates = []
        for record in records:
            if not isinstance(record, dict):
                raise ValueError("candidate record must be an object")
            properties = {
                name: MaterialProperty(
                    value=prop["value"], unit=prop["unit"],
                    evidence=EvidenceKind(prop["evidence"]),
                    source=prop.get("source", ""), method=prop.get("method", ""),
                )
                for name, prop in (record.get("properties") or {}).items()
            }
            candidates.append(MaterialCandidate(
                material_id=record["material_id"], formula=record["formula"],
                elements=tuple(record["elements"]),
                structure_file=record.get("structure_file", ""),
                properties=properties,
                evidence=EvidenceKind(record.get("evidence", EvidenceKind.GENERATED.value)),
                source=record.get("source", ""), notes=record.get("notes", ""),
            ))
        return cls(tuple(candidates))

    @classmethod
    def read(cls, path: str | Path) -> "MaterialCatalog":
        data = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(data, dict):
            raise ValueError("material catalog root must be an object")
        return cls.from_dict(data)

    def write(self, path: str | Path) -> None:
        target = Path(path)
        target.parent.mkdir(parents=True, exist_ok=True)
        payload = json.dumps(self.to_dict(), indent=2, ensure_ascii=False, allow_nan=False) + "\n"
        temporary = target.with_suffix(target.suffix + ".tmp")
        temporary.write_text(payload, encoding="utf-8")
        temporary.replace(target)


__all__ = [
    "CATALOG_FORMAT", "EvidenceKind", "MaterialProperty", "MaterialCandidate",
    "PropertyConstraint", "MaterialCatalog", "load_bundled_material_catalog",
]
