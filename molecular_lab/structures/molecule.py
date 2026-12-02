"""Backend-neutral finite molecular structure records in Cartesian angstrom."""
from __future__ import annotations
from dataclasses import dataclass
from math import isfinite

@dataclass(frozen=True, slots=True)
class MolecularAtom:
    atom_id: str
    element: str
    cartesian_coordinates_angstrom: tuple[float, float, float]
    formal_charge: int | None = None
    label: str = ""
    def __post_init__(self):
        coords=tuple(self.cartesian_coordinates_angstrom)
        if not self.atom_id.strip():
            raise ValueError("atom_id cannot be empty")
        if not self.element or not self.element[0].isupper() or not self.element.isalpha():
            raise ValueError("element must be a canonical element-like symbol")
        if len(coords)!=3 or any(not isfinite(v) for v in coords):
            raise ValueError("Cartesian coordinates must contain three finite angstrom values")
        if self.formal_charge is not None and (isinstance(self.formal_charge,bool) or not isinstance(self.formal_charge,int)):
            raise ValueError("formal_charge must be an integer or None")
        object.__setattr__(self,"cartesian_coordinates_angstrom",coords)

@dataclass(frozen=True, slots=True)
class MolecularBond:
    atom_id_1: str
    atom_id_2: str
    order: float = 1.0
    aromatic: bool = False
    def __post_init__(self):
        if not self.atom_id_1 or not self.atom_id_2 or self.atom_id_1==self.atom_id_2:
            raise ValueError("bond endpoints must be two distinct atom IDs")
        if not isfinite(self.order) or self.order<=0.0:
            raise ValueError("bond order must be a finite positive value")
        if type(self.aromatic) is not bool:
            raise ValueError("aromatic must be a boolean")

@dataclass(frozen=True, slots=True)
class MolecularStructure:
    structure_id: str
    atoms: tuple[MolecularAtom,...]
    bonds: tuple[MolecularBond,...]=()
    net_charge: int | None=0
    spin_multiplicity: int | None=1
    source: str=""
    notes: tuple[str,...]=()
    def __post_init__(self):
        atoms,bonds=tuple(self.atoms),tuple(self.bonds)
        if not self.structure_id.strip():
            raise ValueError("structure_id cannot be empty")
        if not atoms:
            raise ValueError("molecular structure must contain at least one atom")
        ids=[a.atom_id for a in atoms]
        if len(ids)!=len(set(ids)):
            raise ValueError("molecular atom IDs must be unique")
        known=set(ids)
        edges=set()
        for bond in bonds:
            if bond.atom_id_1 not in known or bond.atom_id_2 not in known:
                raise ValueError("bond references an unknown atom ID")
            edge=tuple(sorted((bond.atom_id_1,bond.atom_id_2)))
            if edge in edges:
                raise ValueError("duplicate bond between the same atom pair")
            edges.add(edge)
        if self.net_charge is not None and (isinstance(self.net_charge,bool) or not isinstance(self.net_charge,int)):
            raise ValueError("net_charge must be an integer or None")
        if self.spin_multiplicity is not None and (isinstance(self.spin_multiplicity,bool) or not isinstance(self.spin_multiplicity,int) or self.spin_multiplicity<1):
            raise ValueError("spin_multiplicity must be a positive integer or None")
        object.__setattr__(self,"atoms",atoms)
        object.__setattr__(self,"bonds",bonds)
        object.__setattr__(self,"notes",tuple(self.notes))
