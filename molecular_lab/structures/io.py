"""JSON serialization for backend-neutral crystal structure records."""
from __future__ import annotations
import json
from pathlib import Path
from typing import Any
from molecular_lab.structures.crystal import CrystalDefect, CrystalSite, CrystalStructure, DefectKind

FORMAT = "molecular-lab-crystal/v1"

def crystal_structure_to_dict(structure: CrystalStructure) -> dict[str, Any]:
    return {
        "format": FORMAT,
        "structure_id": structure.structure_id,
        "lattice_vectors_angstrom": [list(row) for row in structure.lattice_vectors_angstrom],
        "periodic_boundary_conditions": list(structure.periodic_boundary_conditions),
        "sites": [{
            "site_id": s.site_id, "element": s.element,
            "fractional_coordinates": list(s.fractional_coordinates),
            "occupancy": s.occupancy, "oxidation_state": s.oxidation_state,
            "magnetic_moment_mu_b": s.magnetic_moment_mu_b, "label": s.label,
        } for s in structure.sites],
        "defects": [{
            "defect_id": d.defect_id, "kind": d.kind.value,
            "host_site_id": d.host_site_id, "inserted_element": d.inserted_element,
            "fractional_coordinates": list(d.fractional_coordinates) if d.fractional_coordinates is not None else None,
            "charge_state": d.charge_state, "notes": d.notes,
        } for d in structure.defects],
        "space_group": structure.space_group, "magnetic_ordering": structure.magnetic_ordering,
        "total_charge": structure.total_charge, "source": structure.source, "notes": list(structure.notes),
    }

def crystal_structure_from_dict(data: dict[str, Any]) -> CrystalStructure:
    if not isinstance(data, dict) or data.get("format") != FORMAT:
        raise ValueError(f"expected structure format {FORMAT!r}")
    try:
        sites = tuple(CrystalSite(
            site_id=s["site_id"], element=s["element"],
            fractional_coordinates=tuple(s["fractional_coordinates"]),
            occupancy=s.get("occupancy", 1.0), oxidation_state=s.get("oxidation_state"),
            magnetic_moment_mu_b=s.get("magnetic_moment_mu_b"), label=s.get("label", ""),
        ) for s in data["sites"])
        defects = tuple(CrystalDefect(
            defect_id=d["defect_id"], kind=DefectKind(d["kind"]),
            host_site_id=d.get("host_site_id"), inserted_element=d.get("inserted_element"),
            fractional_coordinates=tuple(d["fractional_coordinates"]) if d.get("fractional_coordinates") is not None else None,
            charge_state=d.get("charge_state"), notes=d.get("notes", ""),
        ) for d in data.get("defects", []))
        return CrystalStructure(
            structure_id=data["structure_id"],
            lattice_vectors_angstrom=tuple(tuple(row) for row in data["lattice_vectors_angstrom"]),
            sites=sites, periodic_boundary_conditions=tuple(data.get("periodic_boundary_conditions", (True, True, True))),
            defects=defects, space_group=data.get("space_group"), magnetic_ordering=data.get("magnetic_ordering"),
            total_charge=data.get("total_charge", 0), source=data.get("source", ""), notes=tuple(data.get("notes", [])),
        )
    except (KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"invalid {FORMAT} structure record: {exc}") from exc

def read_crystal_structure(path: str | Path) -> CrystalStructure:
    source = Path(path)
    try:
        payload = json.loads(source.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise ValueError(f"cannot read crystal structure {source}: {exc}") from exc
    return crystal_structure_from_dict(payload)

def write_crystal_structure(structure: CrystalStructure, path: str | Path) -> Path:
    destination = Path(path)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(crystal_structure_to_dict(structure), indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return destination
