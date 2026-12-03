"""Optional RDKit-based 3D conformer generation and force-field minimization."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


class RDKitUnavailableError(RuntimeError):
    """Raised when the optional RDKit dependency is not installed."""


class ConformerGenerationError(RuntimeError):
    """Raised when molecular embedding or force-field setup fails."""


@dataclass(frozen=True, slots=True)
class MolecularConformer:
    conformer_id: str
    structure: MolecularStructure
    method: str
    force_field: str
    energy_kcal_mol: float
    converged: bool
    max_iterations: int
    random_seed: int
    rdkit_version: str

    def __post_init__(self) -> None:
        if not self.conformer_id.strip() or not self.method.strip() or not self.force_field.strip():
            raise ValueError("conformer identity and method metadata cannot be empty")
        if not isfinite(self.energy_kcal_mol):
            raise ValueError("conformer energy must be finite")
        if type(self.converged) is not bool:
            raise ValueError("converged must be a boolean")
        if isinstance(self.max_iterations, bool) or self.max_iterations < 1:
            raise ValueError("max_iterations must be positive")
        if isinstance(self.random_seed, bool) or self.random_seed < 0:
            raise ValueError("random_seed must be non-negative")


def _load_rdkit():
    try:
        from rdkit import Chem, rdBase
        from rdkit.Chem import AllChem
    except ImportError as exc:
        raise RDKitUnavailableError(
            "3D conformer generation requires the optional RDKit dependency"
        ) from exc
    return Chem, AllChem, rdBase.rdkitVersion


def _build_rdkit_molecule(structure: MolecularStructure, Chem):
    if structure.spin_multiplicity not in (None, 1):
        raise ConformerGenerationError(
            "force-field conformer generation currently supports closed-shell singlets only"
        )
    declared_charge = sum(atom.formal_charge or 0 for atom in structure.atoms)
    if structure.net_charge is not None and declared_charge != structure.net_charge:
        raise ConformerGenerationError(
            "net_charge does not match the sum of per-atom formal charges; "
            "assign explicit atom charges before conformer generation"
        )

    editable = Chem.RWMol()
    atom_ids = {}
    for atom in structure.atoms:
        rd_atom = Chem.Atom(atom.element)
        rd_atom.SetFormalCharge(atom.formal_charge or 0)
        if atom.label:
            rd_atom.SetProp("_MolLabLabel", atom.label)
        atom_ids[atom.atom_id] = editable.AddAtom(rd_atom)

    bond_types = {
        1.0: Chem.BondType.SINGLE,
        2.0: Chem.BondType.DOUBLE,
        3.0: Chem.BondType.TRIPLE,
    }
    for bond in structure.bonds:
        if bond.aromatic or abs(bond.order - 1.5) < 1e-8:
            bond_type = Chem.BondType.AROMATIC
        else:
            order = float(bond.order)
            if order not in bond_types:
                raise ConformerGenerationError(
                    f"unsupported force-field bond order: {bond.order}"
                )
            bond_type = bond_types[order]
        editable.AddBond(atom_ids[bond.atom_id_1], atom_ids[bond.atom_id_2], bond_type)
        if bond_type == Chem.BondType.AROMATIC:
            editable.GetBondBetweenAtoms(
                atom_ids[bond.atom_id_1], atom_ids[bond.atom_id_2]
            ).SetIsAromatic(True)

    molecule = editable.GetMol()
    try:
        Chem.SanitizeMol(molecule)
    except Exception as exc:
        raise ConformerGenerationError(f"RDKit could not sanitize the molecular graph: {exc}") from exc
    return molecule


def generate_conformers(
    structure: MolecularStructure,
    *,
    num_conformers: int = 10,
    random_seed: int = 2026,
    force_field: str = "auto",
    max_iterations: int = 500,
    add_hydrogens: bool = True,
    prune_rms_threshold: float = 0.5,
    num_threads: int = 0,
) -> tuple[MolecularConformer, ...]:
    """Embed and minimize conformers with MMFF94s/MMFF94 or UFF.

    The returned energies are force-field energies in kcal/mol, not quantum
    chemical energies. The input structure is never mutated.
    """
    if not isinstance(structure, MolecularStructure):
        raise TypeError("structure must be a MolecularStructure")
    if isinstance(num_conformers, bool) or not isinstance(num_conformers, int) or num_conformers < 1:
        raise ValueError("num_conformers must be a positive integer")
    if isinstance(random_seed, bool) or not isinstance(random_seed, int) or random_seed < 0:
        raise ValueError("random_seed must be a non-negative integer")
    if isinstance(max_iterations, bool) or not isinstance(max_iterations, int) or max_iterations < 1:
        raise ValueError("max_iterations must be a positive integer")
    if type(add_hydrogens) is not bool:
        raise ValueError("add_hydrogens must be a boolean")
    if not isfinite(prune_rms_threshold) or prune_rms_threshold < 0:
        raise ValueError("prune_rms_threshold must be finite and non-negative")
    if isinstance(num_threads, bool) or not isinstance(num_threads, int) or num_threads < 0:
        raise ValueError("num_threads must be a non-negative integer")

    requested_force_field = force_field.strip().upper()
    if requested_force_field not in {"AUTO", "MMFF94S", "MMFF94", "UFF"}:
        raise ValueError("force_field must be auto, MMFF94s, MMFF94 or UFF")

    Chem, AllChem, rdkit_version = _load_rdkit()
    molecule = _build_rdkit_molecule(structure, Chem)
    if add_hydrogens:
        molecule = Chem.AddHs(molecule)

    mmff_available = bool(AllChem.MMFFHasAllMoleculeParams(molecule))
    uff_available = bool(AllChem.UFFHasAllMoleculeParams(molecule))
    if requested_force_field == "AUTO":
        selected_force_field = "MMFF94s" if mmff_available else "UFF"
    else:
        selected_force_field = "MMFF94s" if requested_force_field == "MMFF94S" else requested_force_field
    if selected_force_field.startswith("MMFF") and not mmff_available:
        raise ConformerGenerationError(
            f"{selected_force_field} parameters are unavailable for this molecular graph"
        )
    if selected_force_field == "UFF" and not uff_available:
        raise ConformerGenerationError("UFF parameters are unavailable for this molecular graph")

    parameters = AllChem.ETKDGv3()
    parameters.randomSeed = random_seed
    parameters.numThreads = num_threads
    parameters.pruneRmsThresh = prune_rms_threshold if prune_rms_threshold > 0 else -1.0
    try:
        conformer_ids = tuple(AllChem.EmbedMultipleConfs(
            molecule, numConfs=num_conformers, params=parameters
        ))
    except Exception as exc:
        raise ConformerGenerationError(f"RDKit conformer embedding failed: {exc}") from exc
    if not conformer_ids:
        raise ConformerGenerationError("RDKit did not generate any conformers")

    if selected_force_field.startswith("MMFF"):
        optimized = AllChem.MMFFOptimizeMoleculeConfs(
            molecule, numThreads=num_threads, maxIters=max_iterations,
            mmffVariant=selected_force_field,
        )
    else:
        optimized = AllChem.UFFOptimizeMoleculeConfs(
            molecule, numThreads=num_threads, maxIters=max_iterations,
        )

    original_atom_count = len(structure.atoms)
    results = []
    for conformer_id, optimization in zip(conformer_ids, optimized):
        not_converged, energy = optimization
        conformer = molecule.GetConformer(conformer_id)
        atoms = []
        for index, rd_atom in enumerate(molecule.GetAtoms()):
            position = conformer.GetAtomPosition(index)
            atom_id = (
                structure.atoms[index].atom_id
                if index < original_atom_count
                else f"hydrogen_{index - original_atom_count + 1}"
            )
            label = (
                structure.atoms[index].label
                if index < original_atom_count
                else "generated hydrogen"
            )
            atoms.append(MolecularAtom(
                atom_id=atom_id,
                element=rd_atom.GetSymbol(),
                cartesian_coordinates_angstrom=(position.x, position.y, position.z),
                formal_charge=rd_atom.GetFormalCharge(),
                label=label,
            ))
        bonds = []
        for rd_bond in molecule.GetBonds():
            order = (
                1.5 if rd_bond.GetIsAromatic()
                else float(rd_bond.GetBondTypeAsDouble())
            )
            bonds.append(MolecularBond(
                atom_id_1=atoms[rd_bond.GetBeginAtomIdx()].atom_id,
                atom_id_2=atoms[rd_bond.GetEndAtomIdx()].atom_id,
                order=order,
                aromatic=rd_bond.GetIsAromatic(),
            ))
        generated_structure = MolecularStructure(
            structure_id=f"{structure.structure_id}-conf-{conformer_id:03d}",
            atoms=tuple(atoms),
            bonds=tuple(bonds),
            net_charge=structure.net_charge,
            spin_multiplicity=structure.spin_multiplicity,
            source=structure.source,
            notes=tuple(structure.notes) + (
                f"Generated with RDKit {rdkit_version} ETKDGv3 and {selected_force_field}.",
                "Energy is a force-field value in kcal/mol; it is not a quantum-chemical result.",
            ),
        )
        results.append(MolecularConformer(
            conformer_id=f"{structure.structure_id}-conf-{conformer_id:03d}",
            structure=generated_structure,
            method="ETKDGv3 embedding + force-field minimization",
            force_field=selected_force_field,
            energy_kcal_mol=float(energy),
            converged=int(not_converged) == 0,
            max_iterations=max_iterations,
            random_seed=random_seed,
            rdkit_version=rdkit_version,
        ))
    return tuple(sorted(results, key=lambda item: (item.energy_kcal_mol, item.conformer_id)))


__all__ = [
    "ConformerGenerationError", "MolecularConformer", "RDKitUnavailableError",
    "generate_conformers",
]
