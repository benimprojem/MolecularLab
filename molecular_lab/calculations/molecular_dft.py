"""GPAW execution for isolated finite molecules.

This is intentionally separate from the periodic crystal DFT runner: finite
molecules use a vacuum box, an LCAO basis, explicit charge/spin state and an
ASE ionic optimizer. No periodic k-point mesh is inferred.
"""
from __future__ import annotations

from dataclasses import dataclass, replace
from importlib.metadata import PackageNotFoundError, version
from math import isfinite
from pathlib import Path
from typing import Any

from molecular_lab.calculations.ase_bridge import to_ase_atoms
from molecular_lab.structures.molecule import MolecularStructure


class MolecularDFTInputError(ValueError):
    """The molecular DFT request is incomplete or internally inconsistent."""


@dataclass(frozen=True, slots=True)
class MolecularDFTSettings:
    task: str = "relax"
    exchange_correlation: str = "PBE"
    mode: str = "lcao"
    basis: str = "dzp"
    vacuum_angstrom: float = 5.0
    max_scf_iterations: int = 200
    scf_energy_tolerance_ev: float = 1e-6
    force_tolerance_ev_per_angstrom: float = 0.03
    max_optimizer_steps: int = 100

    def __post_init__(self) -> None:
        if self.task not in {"energy", "relax"}:
            raise MolecularDFTInputError("task must be 'energy' or 'relax'")
        if self.mode != "lcao":
            raise MolecularDFTInputError("the initial molecular GPAW adapter supports LCAO mode only")
        if not self.exchange_correlation or not self.basis:
            raise MolecularDFTInputError("exchange_correlation and basis must be non-empty")
        for name, value in (
            ("vacuum_angstrom", self.vacuum_angstrom),
            ("scf_energy_tolerance_ev", self.scf_energy_tolerance_ev),
            ("force_tolerance_ev_per_angstrom", self.force_tolerance_ev_per_angstrom),
        ):
            if isinstance(value, bool) or not isinstance(value, (int, float)) or not isfinite(value) or value <= 0:
                raise MolecularDFTInputError(f"{name} must be finite and positive")
        for name, value in (
            ("max_scf_iterations", self.max_scf_iterations),
            ("max_optimizer_steps", self.max_optimizer_steps),
        ):
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise MolecularDFTInputError(f"{name} must be a positive integer")


@dataclass(frozen=True, slots=True)
class MolecularOrbitalChannel:
    """Kohn-Sham orbital eigenvalues and occupations for one spin channel."""
    spin_channel: str
    energies_ev: tuple[float, ...]
    occupations: tuple[float, ...]
    maximum_occupation: float

    def __post_init__(self) -> None:
        energies = tuple(float(value) for value in self.energies_ev)
        occupations = tuple(float(value) for value in self.occupations)
        if not self.spin_channel.strip() or not energies or len(energies) != len(occupations):
            raise ValueError("orbital channel requires a name and matching non-empty energy/occupation arrays")
        if not isfinite(self.maximum_occupation) or self.maximum_occupation <= 0:
            raise ValueError("maximum_occupation must be finite and positive")
        if any(not isfinite(value) for value in energies):
            raise ValueError("orbital eigenvalues must be finite")
        if any(not isfinite(value) or value < 0 or value > self.maximum_occupation
               for value in occupations):
            raise ValueError("orbital occupations must be within the allowed range")
        object.__setattr__(self, "energies_ev", energies)
        object.__setattr__(self, "occupations", occupations)


@dataclass(frozen=True, slots=True)
class MolecularDFTResult:
    backend: str
    backend_version: str
    task: str
    total_energy_ev: float
    forces_ev_per_angstrom: tuple[tuple[float, float, float], ...]
    final_structure: MolecularStructure
    scf_iterations: int
    optimization_steps: int
    scf_converged: bool
    geometry_converged: bool | None
    method: str
    notes: tuple[str, ...] = ()
    orbital_channels: tuple[MolecularOrbitalChannel, ...] = ()


def molecular_spin_setup(structure: MolecularStructure) -> tuple[bool, tuple[float, ...]]:
    """Validate electron-count/multiplicity parity and create neutral initial moments.

    The total initial moment is multiplicity-1 Bohr magnetons, distributed
    equally over atoms as a neutral starting guess. This is not a local-moment
    prediction; users may need a chemically informed initial spin density.
    """
    if not isinstance(structure, MolecularStructure):
        raise TypeError("structure must be MolecularStructure")
    if structure.net_charge is None or structure.spin_multiplicity is None:
        raise MolecularDFTInputError(
            "molecular net_charge and spin_multiplicity must be explicit for DFT"
        )
    from molecular_lab.chemistry.elements import get_element

    try:
        electron_count = sum(get_element(atom.element).atomic_number for atom in structure.atoms) - structure.net_charge
    except ValueError as exc:
        raise MolecularDFTInputError(str(exc)) from exc
    multiplicity = structure.spin_multiplicity
    unpaired = multiplicity - 1
    if electron_count < 1 or multiplicity > electron_count + 1 or (electron_count - unpaired) % 2:
        raise MolecularDFTInputError(
            f"charge/multiplicity are incompatible with {electron_count} electrons"
        )
    spin_polarized = multiplicity > 1
    moment_per_atom = unpaired / len(structure.atoms)
    return spin_polarized, tuple(moment_per_atom for _ in structure.atoms)


def _updated_molecule(
    original: MolecularStructure,
    positions: Any,
) -> MolecularStructure:
    if len(positions) != len(original.atoms):
        raise ValueError("backend returned a different atom count from the input molecule")
    atoms = tuple(
        replace(
            atom,
            cartesian_coordinates_angstrom=tuple(float(value) for value in position),
        )
        for atom, position in zip(original.atoms, positions)
    )
    return replace(original, atoms=atoms)


def execute_gpaw_molecular_calculation(
    structure: MolecularStructure,
    settings: MolecularDFTSettings,
    *,
    log_file: str | Path | None = None,
) -> MolecularDFTResult:
    """Run GPAW LCAO molecular energy/force evaluation and optional relaxation.

    Successful return means the SCF energy/forces were obtained. For a relax
    task, geometry_converged separately reports whether ASE reached fmax before
    the optimizer step limit.
    """
    if not isinstance(structure, MolecularStructure):
        raise TypeError("structure must be MolecularStructure")
    if not isinstance(settings, MolecularDFTSettings):
        raise TypeError("settings must be MolecularDFTSettings")
    spin_polarized, initial_moments = molecular_spin_setup(structure)

    try:
        from gpaw import GPAW
        from ase.optimize import BFGS
    except ImportError as exc:
        raise RuntimeError("GPAW and ASE are required for molecular DFT execution") from exc

    atoms = to_ase_atoms(structure)
    atoms.center(vacuum=settings.vacuum_angstrom)
    atoms.set_pbc(False)
    if spin_polarized:
        atoms.set_initial_magnetic_moments(initial_moments)

    output_path = str(log_file) if log_file is not None else None
    calculator = GPAW(
        mode=settings.mode,
        basis=settings.basis,
        xc=settings.exchange_correlation,
        charge=structure.net_charge,
        spinpol=spin_polarized,
        maxiter=settings.max_scf_iterations,
        convergence={"energy": settings.scf_energy_tolerance_ev},
        symmetry="off",
        kpts=(1, 1, 1),
        txt=output_path,
    )
    atoms.calc = calculator
    optimization_steps = 0
    geometry_converged = None
    if settings.task == "relax":
        optimizer_log = None
        if log_file is not None:
            optimizer_log = str(Path(log_file).with_suffix(".optimizer.log"))
        optimizer = BFGS(atoms, logfile=optimizer_log)
        geometry_converged = bool(optimizer.run(
            fmax=settings.force_tolerance_ev_per_angstrom,
            steps=settings.max_optimizer_steps,
        ))
        optimization_steps = int(optimizer.nsteps)
    energy = float(atoms.get_potential_energy())
    forces = tuple(tuple(float(value) for value in row) for row in atoms.get_forces())
    if not isfinite(energy) or any(not isfinite(value) for row in forces for value in row):
        raise RuntimeError("GPAW returned non-finite molecular energy or forces")
    iterations_getter = getattr(calculator, "get_number_of_iterations", None)
    scf_iterations = int(iterations_getter()) if callable(iterations_getter) else 0
    orbital_channels = []
    spin_count = 2 if spin_polarized else 1
    maximum_occupation = 1.0 if spin_polarized else 2.0
    for spin_index in range(spin_count):
        eigenvalues = tuple(float(value) for value in calculator.get_eigenvalues(kpt=0, spin=spin_index))
        occupations = tuple(float(value) for value in calculator.get_occupation_numbers(kpt=0, spin=spin_index))
        orbital_channels.append(MolecularOrbitalChannel(
            spin_channel=("alpha" if spin_index == 0 else "beta") if spin_polarized else "restricted",
            energies_ev=eigenvalues,
            occupations=occupations,
            maximum_occupation=maximum_occupation,
        ))
    try:
        gpaw_version = version("gpaw")
    except PackageNotFoundError:
        gpaw_version = "unknown"

    return MolecularDFTResult(
        backend="GPAW",
        backend_version=gpaw_version,
        task=settings.task,
        total_energy_ev=energy,
        forces_ev_per_angstrom=forces,
        final_structure=_updated_molecule(structure, atoms.positions),
        scf_iterations=scf_iterations,
        optimization_steps=optimization_steps,
        scf_converged=True,
        geometry_converged=geometry_converged,
        method=f"{settings.exchange_correlation}/{settings.mode} ({settings.basis})",
        orbital_channels=tuple(orbital_channels),
        notes=(
            "Finite molecule evaluated in a vacuum box with non-periodic ASE boundary conditions.",
            "Charge and multiplicity are explicit; the initial total magnetic moment is distributed uniformly over atoms.",
            "LCAO basis quality and vacuum size require system-specific convergence checks.",
            "Geometry convergence is separate from SCF convergence.",
            "Orbital output contains Kohn-Sham eigenvalues and occupations only; it does not include real-space orbital wavefunctions or atom/orbital projections.",
        ),
    )
