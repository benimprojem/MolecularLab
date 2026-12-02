"""Versioned JSON serialization for backend-neutral molecular and crystal records."""
from __future__ import annotations
import json
from pathlib import Path
from typing import Any
from molecular_lab.structures.crystal import CrystalDefect,CrystalSite,CrystalStructure,DefectKind
from molecular_lab.structures.molecule import MolecularAtom,MolecularBond,MolecularStructure
FORMAT="molecular-lab-crystal/v1"
MOLECULE_FORMAT="molecular-lab-molecule/v1"

def crystal_structure_to_dict(structure: CrystalStructure) -> dict[str,Any]:
    return {"format":FORMAT,"structure_id":structure.structure_id,"lattice_vectors_angstrom":[list(r) for r in structure.lattice_vectors_angstrom],
        "periodic_boundary_conditions":list(structure.periodic_boundary_conditions),
        "sites":[{"site_id":s.site_id,"element":s.element,"fractional_coordinates":list(s.fractional_coordinates),"occupancy":s.occupancy,
                  "oxidation_state":s.oxidation_state,"magnetic_moment_mu_b":s.magnetic_moment_mu_b,"label":s.label} for s in structure.sites],
        "defects":[{"defect_id":d.defect_id,"kind":d.kind.value,"host_site_id":d.host_site_id,"inserted_element":d.inserted_element,
                    "fractional_coordinates":list(d.fractional_coordinates) if d.fractional_coordinates is not None else None,
                    "charge_state":d.charge_state,"notes":d.notes} for d in structure.defects],
        "space_group":structure.space_group,"magnetic_ordering":structure.magnetic_ordering,"total_charge":structure.total_charge,
        "source":structure.source,"notes":list(structure.notes)}

def crystal_structure_from_dict(data: dict[str,Any]) -> CrystalStructure:
    if not isinstance(data,dict) or data.get("format")!=FORMAT:
        raise ValueError(f"expected structure format {FORMAT!r}")
    try:
        sites=tuple(CrystalSite(site_id=s["site_id"],element=s["element"],fractional_coordinates=tuple(s["fractional_coordinates"]),
            occupancy=s.get("occupancy",1.0),oxidation_state=s.get("oxidation_state"),magnetic_moment_mu_b=s.get("magnetic_moment_mu_b"),label=s.get("label","")) for s in data["sites"])
        defects=tuple(CrystalDefect(defect_id=d["defect_id"],kind=DefectKind(d["kind"]),host_site_id=d.get("host_site_id"),inserted_element=d.get("inserted_element"),
            fractional_coordinates=tuple(d["fractional_coordinates"]) if d.get("fractional_coordinates") is not None else None,
            charge_state=d.get("charge_state"),notes=d.get("notes","")) for d in data.get("defects",[]))
        return CrystalStructure(structure_id=data["structure_id"],lattice_vectors_angstrom=tuple(tuple(r) for r in data["lattice_vectors_angstrom"]),
            sites=sites,periodic_boundary_conditions=tuple(data.get("periodic_boundary_conditions",(True,True,True))),defects=defects,
            space_group=data.get("space_group"),magnetic_ordering=data.get("magnetic_ordering"),total_charge=data.get("total_charge",0),
            source=data.get("source",""),notes=tuple(data.get("notes",[])))
    except (KeyError,TypeError,ValueError) as exc:
        raise ValueError(f"invalid {FORMAT} structure record: {exc}") from exc

def molecule_structure_to_dict(structure: MolecularStructure) -> dict[str,Any]:
    return {"format":MOLECULE_FORMAT,"structure_id":structure.structure_id,
        "atoms":[{"atom_id":a.atom_id,"element":a.element,"cartesian_coordinates_angstrom":list(a.cartesian_coordinates_angstrom),
                  "formal_charge":a.formal_charge,"label":a.label} for a in structure.atoms],
        "bonds":[{"atom_id_1":b.atom_id_1,"atom_id_2":b.atom_id_2,"order":b.order,"aromatic":b.aromatic} for b in structure.bonds],
        "net_charge":structure.net_charge,"spin_multiplicity":structure.spin_multiplicity,"source":structure.source,"notes":list(structure.notes)}

def molecule_structure_from_dict(data: dict[str,Any]) -> MolecularStructure:
    if not isinstance(data,dict) or data.get("format")!=MOLECULE_FORMAT:
        raise ValueError(f"expected structure format {MOLECULE_FORMAT!r}")
    try:
        atoms=tuple(MolecularAtom(atom_id=a["atom_id"],element=a["element"],cartesian_coordinates_angstrom=tuple(a["cartesian_coordinates_angstrom"]),
            formal_charge=a.get("formal_charge"),label=a.get("label","")) for a in data["atoms"])
        bonds=tuple(MolecularBond(atom_id_1=b["atom_id_1"],atom_id_2=b["atom_id_2"],order=b.get("order",1.0),aromatic=b.get("aromatic",False)) for b in data.get("bonds",[]))
        return MolecularStructure(structure_id=data["structure_id"],atoms=atoms,bonds=bonds,net_charge=data.get("net_charge",0),
            spin_multiplicity=data.get("spin_multiplicity",1),source=data.get("source",""),notes=tuple(data.get("notes",[])))
    except (KeyError,TypeError,ValueError) as exc:
        raise ValueError(f"invalid {MOLECULE_FORMAT} structure record: {exc}") from exc

def structure_from_dict(data: dict[str,Any]) -> CrystalStructure | MolecularStructure:
    if isinstance(data,dict) and data.get("format")==FORMAT: return crystal_structure_from_dict(data)
    if isinstance(data,dict) and data.get("format")==MOLECULE_FORMAT: return molecule_structure_from_dict(data)
    raise ValueError("unsupported Molecular Lab structure JSON format")

def read_structure(path: str | Path) -> CrystalStructure | MolecularStructure:
    source=Path(path)
    try: data=json.loads(source.read_text(encoding="utf-8"))
    except (OSError,json.JSONDecodeError) as exc: raise ValueError(f"cannot read structure {source}: {exc}") from exc
    return structure_from_dict(data)

def read_crystal_structure(path: str | Path) -> CrystalStructure:
    structure=read_structure(path)
    if not isinstance(structure,CrystalStructure): raise ValueError(f"expected a crystal structure file: {path}")
    return structure

def read_molecular_structure(path: str | Path) -> MolecularStructure:
    structure=read_structure(path)
    if not isinstance(structure,MolecularStructure): raise ValueError(f"expected a molecular structure file: {path}")
    return structure

def _write(data: dict[str,Any],path: str | Path) -> Path:
    destination=Path(path); destination.parent.mkdir(parents=True,exist_ok=True)
    destination.write_text(json.dumps(data,indent=2,ensure_ascii=False)+"\n",encoding="utf-8")
    return destination

def write_crystal_structure(structure: CrystalStructure,path: str | Path) -> Path:
    return _write(crystal_structure_to_dict(structure),path)

def write_molecular_structure(structure: MolecularStructure,path: str | Path) -> Path:
    return _write(molecule_structure_to_dict(structure),path)
