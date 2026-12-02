"""Versioned, validated JSON persistence for electronic-structure datasets.

This module stores domain records; it does not run a solver or assert scientific
validity. Only explicitly supported model types are accepted.
"""
from __future__ import annotations

import json
import os
import tempfile
from pathlib import Path
from typing import Any

from molecular_lab.materials.electronic_structure import (
    BandChannelData, BandStructureData, DensityOfStatesChannel,
    DensityOfStatesData, KPoint, ProjectedDOSComponent,
    ProjectedDOSRecord, ProjectedDensityOfStatesData,
)
from molecular_lab.calculations.fatband import (
    FatBandContribution, FatBandDataset, FatBandPoint,
    FatBandProjectionWarning,
)

FORMAT = "molecular-lab-electronic-structure/v1"
SUPPORTED_TYPES = {
    "band_structure": BandStructureData,
    "dos": DensityOfStatesData,
    "pdos": ProjectedDensityOfStatesData,
    "fatband": FatBandDataset,
}


def _tuple_tree(value: Any) -> Any:
    from dataclasses import fields, is_dataclass
    if is_dataclass(value):
        return {field.name: _tuple_tree(getattr(value, field.name)) for field in fields(value)}
    if isinstance(value, tuple):
        return [_tuple_tree(item) for item in value]
    if isinstance(value, list):
        return [_tuple_tree(item) for item in value]
    if isinstance(value, dict):
        return {str(key): _tuple_tree(item) for key, item in value.items()}
    return value


def _pack(data: Any) -> tuple[str, dict[str, Any]]:
    if isinstance(data, BandStructureData):
        return "band_structure", {
            "kpoints": [_tuple_tree(vars_record(k)) for k in data.kpoints],
            "channels": [_tuple_tree(vars_record(c)) for c in data.channels],
            "fermi_level_ev": data.fermi_level_ev,
            "occupation_tolerance": data.occupation_tolerance,
            "method": data.method, "backend": data.backend,
            "backend_version": data.backend_version,
            "exchange_correlation": data.exchange_correlation,
            "pseudopotential_set": data.pseudopotential_set,
            "notes": list(data.notes),
        }
    if isinstance(data, DensityOfStatesData):
        return "dos", {
            "energies_ev": list(data.energies_ev),
            "channels": [_tuple_tree(vars_record(c)) for c in data.channels],
            "fermi_level_ev": data.fermi_level_ev,
            "projection": data.projection, "normalization": data.normalization,
            "method": data.method, "backend": data.backend,
            "backend_version": data.backend_version, "notes": list(data.notes),
        }
    if isinstance(data, ProjectedDensityOfStatesData):
        return "pdos", {
            "energies_ev": list(data.energies_ev),
            "records": [_tuple_tree(vars_record(record)) for record in data.records],
            "fermi_level_ev": data.fermi_level_ev,
            "method": data.method, "backend": data.backend,
            "backend_version": data.backend_version, "notes": list(data.notes),
        }
    if isinstance(data, FatBandDataset):
        return "fatband", {
            "kpoints": [_tuple_tree(vars_record(k)) for k in data.kpoints],
            "spin_channels": list(data.spin_channels),
            "number_of_bands": data.number_of_bands,
            "points": [_tuple_tree(vars_record(p)) for p in data.points],
            "method": data.method, "notes": list(data.notes),
            "projection_warnings": [_tuple_tree(vars_record(w)) for w in data.projection_warnings],
        }
    raise TypeError(f"unsupported electronic-structure data type: {type(data).__name__}")


def vars_record(record: Any) -> dict[str, Any]:
    """Extract dataclass fields without depending on __dict__ (slots records)."""
    from dataclasses import fields, is_dataclass
    if not is_dataclass(record):
        raise TypeError("expected a dataclass record")
    return {field.name: getattr(record, field.name) for field in fields(record)}


def _construct(data_type: str, p: dict[str, Any]) -> Any:
    if data_type == "band_structure":
        return BandStructureData(
            kpoints=tuple(KPoint(**k) for k in p["kpoints"]),
            channels=tuple(BandChannelData(
                spin_channel=c["spin_channel"],
                energies_ev=tuple(tuple(row) for row in c["energies_ev"]),
                occupations=None if c.get("occupations") is None else tuple(tuple(row) for row in c["occupations"]),
                maximum_occupation=c.get("maximum_occupation", 2.0),
            ) for c in p["channels"]),
            fermi_level_ev=p.get("fermi_level_ev"),
            occupation_tolerance=p.get("occupation_tolerance", 1e-3),
            method=p.get("method", ""), backend=p.get("backend", ""),
            backend_version=p.get("backend_version", ""),
            exchange_correlation=p.get("exchange_correlation", ""),
            pseudopotential_set=p.get("pseudopotential_set", ""),
            notes=tuple(p.get("notes", ())),
        )
    if data_type == "dos":
        return DensityOfStatesData(
            energies_ev=tuple(p["energies_ev"]),
            channels=tuple(DensityOfStatesChannel(
                spin_channel=c["spin_channel"],
                density_states_per_ev=tuple(c["density_states_per_ev"]),
            ) for c in p["channels"]),
            fermi_level_ev=p.get("fermi_level_ev"),
            projection=p.get("projection", "total"),
            normalization=p.get("normalization", "per_cell"),
            method=p.get("method", ""), backend=p.get("backend", ""),
            backend_version=p.get("backend_version", ""),
            notes=tuple(p.get("notes", ())),
        )
    if data_type == "pdos":
        records = []
        for record in p["records"]:
            records.append(ProjectedDOSRecord(
                atom_index=record["atom_index"], element=record["element"],
                wavefunction_index=record["wavefunction_index"],
                angular_momentum=record["angular_momentum"],
                spin_channel=record["spin_channel"],
                local_dos_states_per_ev=tuple(record["local_dos_states_per_ev"]),
                components=tuple(ProjectedDOSComponent(
                    component_index=c["component_index"],
                    component_label=c["component_label"],
                    density_states_per_ev=tuple(c["density_states_per_ev"]),
                ) for c in record["components"]),
            ))
        return ProjectedDensityOfStatesData(
            energies_ev=tuple(p["energies_ev"]), records=tuple(records),
            fermi_level_ev=p.get("fermi_level_ev"), method=p.get("method", ""),
            backend=p.get("backend", ""), backend_version=p.get("backend_version", ""),
            notes=tuple(p.get("notes", ())),
        )
    if data_type == "fatband":
        points = []
        for point in p["points"]:
            points.append(FatBandPoint(
                kpoint_index=point["kpoint_index"], band_index=point["band_index"],
                spin_channel=point["spin_channel"], energy_ev=point["energy_ev"],
                contributions=tuple(FatBandContribution(
                    atom_index=c["atom_index"], element=c["element"],
                    angular_momentum=c["angular_momentum"],
                    magnetic_number=c.get("magnetic_number"),
                    total_angular_momentum=c.get("total_angular_momentum"),
                    orbital_label=c["orbital_label"],
                    source_wavefunction_indices=tuple(c["source_wavefunction_indices"]),
                    raw_weight=c["raw_weight"],
                ) for c in point["contributions"]),
            ))
        return FatBandDataset(
            kpoints=tuple(KPoint(**k) for k in p["kpoints"]),
            spin_channels=tuple(p["spin_channels"]),
            number_of_bands=p["number_of_bands"], points=tuple(points),
            method=p.get("method", ""), notes=tuple(p.get("notes", ())),
            projection_warnings=tuple(FatBandProjectionWarning(**w) for w in p.get("projection_warnings", ())),
        )
    raise ValueError(f"unsupported electronic-structure data type: {data_type!r}")


def write_electronic_structure_artifact(
    path: str | Path, data: Any, *, provenance: dict[str, Any] | None = None,
) -> Path:
    """Validate and atomically write a versioned artifact; return its path."""
    data_type, payload = _pack(data)
    document = {
        "format": FORMAT, "data_type": data_type, "data": payload,
        "provenance": provenance or {},
    }
    destination = Path(path).expanduser()
    destination.parent.mkdir(parents=True, exist_ok=True)
    encoded = json.dumps(document, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    fd, temporary = tempfile.mkstemp(prefix=f".{destination.name}.", suffix=".tmp", dir=destination.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8", newline="\n") as stream:
            stream.write(encoded)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, destination)
    except BaseException:
        try:
            os.unlink(temporary)
        except OSError:
            pass
        raise
    return destination


def read_electronic_structure_artifact(path: str | Path) -> Any:
    """Read an artifact and reconstruct its whitelisted domain record."""
    source = Path(path).expanduser()
    document = json.loads(source.read_text(encoding="utf-8"))
    if not isinstance(document, dict) or document.get("format") != FORMAT:
        raise ValueError("unsupported electronic-structure artifact format")
    data_type = document.get("data_type")
    if data_type not in SUPPORTED_TYPES:
        raise ValueError(f"unsupported electronic-structure artifact type: {data_type!r}")
    payload = document.get("data")
    if not isinstance(payload, dict):
        raise ValueError("artifact data must be a JSON object")
    result = _construct(data_type, payload)
    if not isinstance(result, SUPPORTED_TYPES[data_type]):
        raise ValueError("artifact reconstructed an unexpected data type")
    return result
