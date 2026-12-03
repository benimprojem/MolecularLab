"""Optional ASE bridge for periodic crystal structures.

The bridge is deliberately strict: it refuses disorder and defect annotations
that cannot be represented faithfully as a plain ASE Atoms object.
"""
from __future__ import annotations

from importlib.util import find_spec
from typing import Any

from molecular_lab.structures.crystal import CrystalStructure
from molecular_lab.structures.molecule import MolecularStructure


class ASEBridgeError(RuntimeError):
    """Base error raised while converting a crystal to ASE."""


class ASEUnavailableError(ASEBridgeError):
    """ASE is not installed or cannot be imported."""


class ASEUnsupportedStructureError(ASEBridgeError):
    """The current ASE bridge cannot represent the supplied structure."""


def ase_availability() -> tuple[bool, str]:
    """Return whether ASE appears importable without importing it eagerly."""
    try:
        available = find_spec("ase") is not None
    except (ImportError, ValueError):
        available = False
    return (available, "" if available else "Optional dependency 'ase' is not installed")


def to_ase_atoms(structure: CrystalStructure | MolecularStructure) -> Any:
    """Convert a crystal or finite molecule to ase.Atoms without losing metadata.

    Crystals use scaled fractional positions and their lattice/PBC. Molecules
    use Cartesian angstrom coordinates and non-periodic boundaries; explicit
    bond records are retained in atoms.info because ASE Atoms is not a bond graph.
    """
    if isinstance(structure, MolecularStructure):
        return _molecule_to_ase_atoms(structure)
    if not isinstance(structure, CrystalStructure):
        raise TypeError("structure must be a CrystalStructure or MolecularStructure")
    if structure.defects:
        raise ASEUnsupportedStructureError(
            "defect annotations must be materialized into an explicit structure first"
        )
    if any(site.occupancy != 1.0 for site in structure.sites):
        raise ASEUnsupportedStructureError(
            "partial occupancies/disorder require an explicit ordered supercell model"
        )

    available, reason = ase_availability()
    if not available:
        raise ASEUnavailableError(reason)

    try:
        from ase import Atoms
    except ImportError as exc:
        raise ASEUnavailableError("ASE was detected but could not be imported") from exc

    try:
        atoms = Atoms(
            symbols=[site.element for site in structure.sites],
            scaled_positions=[site.fractional_coordinates for site in structure.sites],
            cell=structure.lattice_vectors_angstrom,
            pbc=structure.periodic_boundary_conditions,
        )
    except (ValueError, TypeError) as exc:
        raise ASEUnsupportedStructureError(
            f"ASE rejected the crystal structure: {exc}"
        ) from exc

    atoms.info.update({
        "structure_id": structure.structure_id,
        "source": structure.source,
        "space_group": structure.space_group or "",
        "magnetic_ordering": structure.magnetic_ordering or "",
        "total_charge": structure.total_charge,
        "notes": list(structure.notes),
        "site_ids": [site.site_id for site in structure.sites],
        "oxidation_states": [site.oxidation_state for site in structure.sites],
    })
    if any(site.magnetic_moment_mu_b is not None for site in structure.sites):
        atoms.set_initial_magnetic_moments([
            0.0 if site.magnetic_moment_mu_b is None else site.magnetic_moment_mu_b
            for site in structure.sites
        ])
    return atoms



def _molecule_to_ase_atoms(structure: MolecularStructure) -> Any:
    available, reason = ase_availability()
    if not available:
        raise ASEUnavailableError(reason)
    try:
        from ase import Atoms
    except ImportError as exc:
        raise ASEUnavailableError("ASE was detected but could not be imported") from exc

    try:
        atoms = Atoms(
            symbols=[atom.element for atom in structure.atoms],
            positions=[atom.cartesian_coordinates_angstrom for atom in structure.atoms],
            pbc=False,
        )
    except (ValueError, TypeError) as exc:
        raise ASEUnsupportedStructureError(
            f"ASE rejected the molecular structure: {exc}"
        ) from exc

    atoms.info.update({
        "structure_id": structure.structure_id,
        "source": structure.source,
        "net_charge": structure.net_charge,
        "spin_multiplicity": structure.spin_multiplicity,
        "atom_ids": [atom.atom_id for atom in structure.atoms],
        "formal_charges": [atom.formal_charge for atom in structure.atoms],
        "labels": [atom.label for atom in structure.atoms],
        "bonds": [
            {
                "atom_id_1": bond.atom_id_1,
                "atom_id_2": bond.atom_id_2,
                "order": bond.order,
                "aromatic": bond.aromatic,
            }
            for bond in structure.bonds
        ],
        "notes": list(structure.notes),
    })
    if any(atom.formal_charge is not None for atom in structure.atoms):
        atoms.set_initial_charges([
            0.0 if atom.formal_charge is None else float(atom.formal_charge)
            for atom in structure.atoms
        ])
    return atoms
