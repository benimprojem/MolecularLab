"""Real GPAW PBE/LCAO H2 molecular relaxation smoke test."""
from __future__ import annotations

import json
import math
from pathlib import Path

from molecular_lab.calculations.molecular_dft import (
    MolecularDFTSettings, execute_gpaw_molecular_calculation,
)
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


def main() -> int:
    work = Path("calculations/gpaw-h2-molecular").resolve()
    work.mkdir(parents=True, exist_ok=True)
    log = work / "gpaw-h2.log"
    molecule = MolecularStructure(
        structure_id="h2-gpaw-reference",
        atoms=(
            MolecularAtom("H1", "H", (0.0, 0.0, 0.0)),
            MolecularAtom("H2", "H", (0.0, 0.0, 0.90)),
        ),
        bonds=(MolecularBond("H1", "H2", 1.0),),
        net_charge=0,
        spin_multiplicity=1,
        source="Deterministic H2 molecular DFT smoke reference",
    )
    settings = MolecularDFTSettings(
        task="relax",
        exchange_correlation="PBE",
        mode="lcao",
        basis="dzp",
        vacuum_angstrom=5.0,
        max_scf_iterations=150,
        scf_energy_tolerance_ev=1e-6,
        force_tolerance_ev_per_angstrom=0.05,
        max_optimizer_steps=60,
    )
    result = execute_gpaw_molecular_calculation(molecule, settings, log_file=log, orbital_cube_directory=work / 'orbitals', orbital_indices=((0, 0), (0, 1)))
    distance = math.dist(
        result.final_structure.atoms[0].cartesian_coordinates_angstrom,
        result.final_structure.atoms[1].cartesian_coordinates_angstrom,
    )
    max_force = max(math.sqrt(sum(value * value for value in force))
                    for force in result.forces_ev_per_angstrom)
    manifest = {
        "workflow": "gpaw_h2_molecular_relax_smoke",
        "backend": result.backend,
        "backend_version": result.backend_version,
        "method": result.method,
        "task": result.task,
        "scf_converged": result.scf_converged,
        "geometry_converged": result.geometry_converged,
        "scf_iterations": result.scf_iterations,
        "optimization_steps": result.optimization_steps,
        "total_energy_ev": result.total_energy_ev,
        "bond_distance_angstrom": distance,
        "max_force_ev_per_angstrom": max_force,
        "charge": molecule.net_charge,
        "spin_multiplicity": molecule.spin_multiplicity,
        "settings": {
            "basis": settings.basis,
            "vacuum_angstrom": settings.vacuum_angstrom,
            "force_tolerance_ev_per_angstrom": settings.force_tolerance_ev_per_angstrom,
            "max_optimizer_steps": settings.max_optimizer_steps,
        },
        "orbital_grids": [{"spin_channel": g.spin_channel, "band_index": g.band_index, "energy_ev": g.energy_ev, "occupation": g.occupation, "file_path": g.file_path, "grid_shape": list(g.grid_shape), "minimum": g.minimum, "maximum": g.maximum} for g in result.orbital_grids],
        "orbital_channels": [
            {
                "spin_channel": channel.spin_channel,
                "energies_ev": list(channel.energies_ev),
                "occupations": list(channel.occupations),
                "maximum_occupation": channel.maximum_occupation,
            }
            for channel in result.orbital_channels
        ],
        "final_positions_angstrom": [
            atom.cartesian_coordinates_angstrom for atom in result.final_structure.atoms
        ],
        "log_file": str(log),
        "notes": list(result.notes),
    }
    manifest_path = work / "run_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    if len(result.orbital_grids) != 2 or any(not Path(g.file_path).is_file() for g in result.orbital_grids):
        raise RuntimeError("Expected real HOMO/LUMO pseudo-wavefunction cube files")
    if not result.scf_converged or result.geometry_converged is not True:
        raise RuntimeError("GPAW H2 SCF/geometry optimization did not converge")
    if not math.isfinite(result.total_energy_ev) or not 0.60 <= distance <= 0.90:
        raise RuntimeError(f"Unexpected H2 relaxed bond distance: {distance}")
    if max_force > settings.force_tolerance_ev_per_angstrom * 1.05:
        raise RuntimeError(f"Final H2 force exceeds tolerance: {max_force}")
    print(f"GPAW H2 energy: {result.total_energy_ev:.10f} eV")
    print(f"Relaxed H-H distance: {distance:.6f} Å")
    print(f"Maximum force: {max_force:.6f} eV/Å")
    print(f"Manifest: {manifest_path}")
    print("Reminder: this is an LCAO/vacuum smoke reference, not a basis/vacuum convergence study.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
