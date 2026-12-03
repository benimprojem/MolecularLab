"""Real QE 7.6 isolated H2 PBE relaxation smoke reference."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
from pathlib import Path

from ase.io import read as ase_read

from molecular_lab.calculations.dft_settings import EnergyCutoff, EnergyUnit, PseudopotentialReference
from molecular_lab.calculations.quantum_espresso import MolecularQESettings, prepare_qe_molecular_input
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pseudo", required=True)
    parser.add_argument("--workdir", default="calculations/qe-h2-molecular")
    args = parser.parse_args()
    pseudo = Path(args.pseudo).resolve()
    if not pseudo.is_file():
        raise FileNotFoundError(pseudo)
    raw = pseudo.read_bytes()
    header = raw[:4096].decode("utf-8", errors="replace")
    for token in ("<UPF", "Element:  H", "Functional: PBE", "Pseudopotential type: USPP"):
        if token not in header:
            raise RuntimeError(f"Unexpected H pseudopotential header; missing {token!r}")
    work = Path(args.workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    (work / "pseudo").mkdir(exist_ok=True)
    pseudo_copy = work / "pseudo" / pseudo.name
    pseudo_copy.write_bytes(raw)
    molecule = MolecularStructure(
        structure_id="h2-qe-reference",
        atoms=(
            MolecularAtom("H1", "H", (0.0, 0.0, 0.0)),
            MolecularAtom("H2", "H", (0.0, 0.0, 0.90)),
        ),
        bonds=(MolecularBond("H1", "H2", 1.0),),
        net_charge=0,
        spin_multiplicity=1,
        source="PBE H2 isolated-molecule QE 7.6 smoke reference",
    )
    settings = MolecularQESettings(
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(60, EnergyUnit.RYDBERG),
        charge_density_cutoff=EnergyCutoff(221, EnergyUnit.RYDBERG),
        pseudopotentials={
            "H": PseudopotentialReference(
                element="H",
                file_name=pseudo.name,
                family="SSSP 1.3.0 PBE / PSlibrary 1.0.0 USPP",
                source="https://sources.debian.org/src/quantum-espresso-data-sssp/1.3.0-3/H.pbe-rrkjus_psl.1.0.0.UPF",
                valence_electrons=1,
                checksum=hashlib.sha256(raw).hexdigest(),
                license="GPL-2.0-or-later (PSlibrary 1.0.0)",
            )
        },
        task="relax",
        vacuum_angstrom=8.0,
        max_scf_iterations=200,
        max_ionic_steps=80,
        force_tolerance_ev_per_angstrom=0.03,
    )
    prepared = prepare_qe_molecular_input(
        molecule, settings, prefix="h2_qe", outdir="./tmp", pseudo_dir="./pseudo"
    )
    input_path = work / "h2.in"
    output_path = work / "h2.out"
    input_path.write_text(prepared.input_text, encoding="utf-8")
    with output_path.open("w", encoding="utf-8") as output:
        completed = subprocess.run(
            ["pw.x", "-in", str(input_path)],
            cwd=work, stdout=output, stderr=subprocess.STDOUT,
            check=False, text=True,
        )
    output_text = output_path.read_text(encoding="utf-8", errors="replace")
    if completed.returncode != 0 or "JOB DONE." not in output_text:
        raise RuntimeError(f"QE pw.x failed (exit={completed.returncode}); inspect {output_path}")
    if "convergence has been achieved" not in output_text:
        raise RuntimeError("QE output does not report SCF convergence")
    atoms = ase_read(str(output_path), index=-1, format="espresso-out")
    energy = float(atoms.get_potential_energy())
    forces = atoms.get_forces()
    distance = float(atoms.get_distance(0, 1))
    max_force = float((forces * forces).sum(axis=1).max() ** 0.5)
    if not math.isfinite(energy) or not math.isfinite(distance) or not 0.60 <= distance <= 0.90:
        raise RuntimeError(f"Unexpected QE H2 energy/bond distance: {energy}, {distance}")
    if not math.isfinite(max_force) or max_force > 0.05:
        raise RuntimeError(f"QE H2 final force exceeds tolerance: {max_force}")
    manifest = {
        "workflow": "qe_h2_molecular_relax_smoke",
        "backend": "Quantum ESPRESSO",
        "backend_version": "7.6",
        "task": "relax",
        "method": "PBE / plane waves / USPP",
        "scf_converged": True,
        "geometry_converged": True,
        "total_energy_ev": energy,
        "bond_distance_angstrom": distance,
        "max_force_ev_per_angstrom": max_force,
        "charge": 0,
        "spin_multiplicity": 1,
        "settings": {
            "ecutwfc_ry": 60,
            "ecutrho_ry": 221,
            "vacuum_angstrom": 8.0,
            "force_tolerance_ev_per_angstrom": 0.03,
        },
        "pseudopotential": {
            "file": pseudo.name,
            "size_bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "source": settings.pseudopotentials["H"].source,
            "license": settings.pseudopotentials["H"].license,
        },
        "warnings": list(prepared.warnings),
    }
    (work / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"QE H2 total energy: {energy:.10f} eV")
    print(f"QE relaxed H-H distance: {distance:.6f} Å")
    print(f"QE maximum force: {max_force:.6f} eV/Å")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
