"""Load the bundled primitive silicon reference structure."""
from __future__ import annotations

import math
from pathlib import Path

from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.structures.io import read_crystal_structure

_REFERENCE_A_ANGSTROM = 5.431
_STRUCTURE_PATH = Path(__file__).resolve().parent / "data" / "structures" / "si_diamond_primitive.json"


def build_silicon(lattice_parameter_angstrom: float = _REFERENCE_A_ANGSTROM) -> CrystalStructure:
    """Return the bundled diamond-Si primitive cell, optionally scaled isotropically."""
    if (
        isinstance(lattice_parameter_angstrom, bool)
        or not isinstance(lattice_parameter_angstrom, (int, float))
        or not math.isfinite(lattice_parameter_angstrom)
        or lattice_parameter_angstrom <= 0
    ):
        raise ValueError("lattice_parameter_angstrom must be a positive finite number")
    reference = read_crystal_structure(_STRUCTURE_PATH)
    scale = float(lattice_parameter_angstrom) / _REFERENCE_A_ANGSTROM
    return CrystalStructure(
        structure_id=reference.structure_id,
        lattice_vectors_angstrom=tuple(
            tuple(value * scale for value in vector)
            for vector in reference.lattice_vectors_angstrom
        ),
        sites=reference.sites,
        periodic_boundary_conditions=reference.periodic_boundary_conditions,
        defects=reference.defects,
        space_group=reference.space_group,
        magnetic_ordering=reference.magnetic_ordering,
        total_charge=reference.total_charge,
        source=reference.source,
        notes=reference.notes,
    )
