"""Unit-safe adapter from crystal domain records to renderer-neutral atom tuples."""
from __future__ import annotations
from dataclasses import dataclass
from math import acos, degrees, sqrt
from molecular_lab.structures.crystal import CrystalStructure

@dataclass(frozen=True, slots=True)
class RenderAtom:
    label: str
    element: str
    x_angstrom: float
    y_angstrom: float
    z_angstrom: float
    part: int = 0

def crystal_to_render_atoms(structure: CrystalStructure) -> tuple[RenderAtom, ...]:
    """Convert to Cartesian Å while preserving the exact domain site order."""
    coordinates = structure.cartesian_coordinates_angstrom
    return tuple(
        RenderAtom(site.site_id, site.element, xyz[0], xyz[1], xyz[2], 0)
        for site, xyz in zip(structure.sites, coordinates, strict=True)
    )

def crystal_cell_parameters(structure: CrystalStructure) -> tuple[float, float, float, float, float, float]:
    """Return (a,b,c,alpha,beta,gamma) in Å and degrees."""
    vectors = structure.lattice_vectors_angstrom
    lengths = tuple(sqrt(sum(component * component for component in v)) for v in vectors)
    def angle(u, v, lu, lv):
        cosine = sum(x * y for x, y in zip(u, v, strict=True)) / (lu * lv)
        return degrees(acos(max(-1.0, min(1.0, cosine))))
    a, b, c = lengths
    alpha = angle(vectors[1], vectors[2], b, c)
    beta = angle(vectors[0], vectors[2], a, c)
    gamma = angle(vectors[0], vectors[1], a, b)
    return a, b, c, alpha, beta, gamma

def molecule_to_render_atoms(structure):
    """Convert Cartesian molecular atom records without changing their order."""
    return tuple(RenderAtom(atom.atom_id, atom.element, *atom.cartesian_coordinates_angstrom, 0) for atom in structure.atoms)
