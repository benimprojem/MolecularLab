"""Real QE 7.6 isolated triplet O2 PBE relaxation smoke reference."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import subprocess
from pathlib import Path

from ase.io import read as ase_read

from molecular_lab.calculations.dft_settings import EnergyCutoff, EnergyUnit, PseudopotentialReference
from molecular_lab.calculations.quantum_espresso import MolecularQESettings, prepare_qe_molecular_input
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pseudo", required=True)
    parser.add_argument("--workdir", default="calculations/qe-o2-triplet")
    args = parser.parse_args()
    pseudo = Path(args.pseudo).resolve()
    if not pseudo.is_file():
        raise FileNotFoundError(pseudo)
    raw = pseudo.read_bytes()
    header = raw[:4096].decode("utf-8", errors="replace")
    for token in ("<UPF", "Element:  O", "Pseudopotential type: PAW", "dft='PBE'"):
        if token not in header:
            raise RuntimeError(f"Unexpected O pseudopotential header; missing {token!r}")

    work = Path(args.workdir).resolve()
    work.mkdir(parents=True, exist_ok=True)
    pseudo_dir = work / "pseudo"
    pseudo_dir.mkdir(exist_ok=True)
    pseudo_copy = pseudo_dir / pseudo.name
    pseudo_copy.write_bytes(raw)

    molecule = MolecularStructure(
        structure_id="o2-triplet-qe-reference",
        atoms=(
            MolecularAtom("O1", "O", (0.0, 0.0, 0.0)),
            MolecularAtom("O2", "O", (0.0, 0.0, 1.23)),
        ),
        bonds=(MolecularBond("O1", "O2", 2.0),),
        net_charge=0,
        spin_multiplicity=3,
        source="PBE O2 isolated triplet QE 7.6 smoke reference",
    )
    settings = MolecularQESettings(
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(60, EnergyUnit.RYDBERG),
        charge_density_cutoff=EnergyCutoff(240, EnergyUnit.RYDBERG),
        pseudopotentials={
            "O": PseudopotentialReference(
                element="O",
                file_name=pseudo.name,
                family="SSSP 1.3.0 PBE / PSlibrary 0.1 PAW",
                source="https://sources.debian.org/src/quantum-espresso-data-sssp/1.3.0-3/O.pbe-n-kjpaw_psl.0.1.UPF",
                valence_electrons=6,
                checksum=hashlib.sha256(raw).hexdigest(),
                license="GPL-2.0-or-later (PSlibrary 0.1)",
            )
        },
        task="relax",
        vacuum_angstrom=8.0,
        energy_tolerance_ev=1e-7,
        max_scf_iterations=250,
        max_ionic_steps=100,
        force_tolerance_ev_per_angstrom=0.03,
    )
    prepared = prepare_qe_molecular_input(
        molecule, settings, prefix="o2_triplet_qe", outdir="./tmp", pseudo_dir="./pseudo"
    )
    input_path = work / "o2.in"
    output_path = work / "o2.out"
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
    if "End of BFGS Geometry Optimization" not in output_text:
        raise RuntimeError("QE output does not report completed BFGS geometry optimization")

    magnetizations = re.findall(
        r"total magnetization\s*=\s*([-+]?\d+(?:\.\d*)?(?:[Ee][-+]?\d+)?)",
        output_text,
        flags=re.IGNORECASE,
    )
    if not magnetizations:
        raise RuntimeError("QE output does not contain a total magnetization record")
    total_moment = float(magnetizations[-1])
    atoms = ase_read(str(output_path), index=-1, format="espresso-out")
    energy = float(atoms.get_potential_energy())
    forces = atoms.get_forces()
    distance = float(atoms.get_distance(0, 1))
    max_force = float((forces * forces).sum(axis=1).max() ** 0.5)
    if not math.isfinite(energy) or not math.isfinite(distance) or not 1.0 <= distance <= 1.5:
        raise RuntimeError(f"Unexpected QE O2 energy/bond distance: {energy}, {distance}")
    if not math.isfinite(max_force) or max_force > 0.05:
        raise RuntimeError(f"QE O2 final force exceeds tolerance: {max_force}")
    if not math.isfinite(total_moment) or abs(total_moment - 2.0) > 0.15:
        raise RuntimeError(f"Triplet O2 total magnetic moment is not near 2 μB: {total_moment}")

    manifest = {
        "workflow": "qe_o2_triplet_molecular_relax_smoke",
        "backend": "Quantum ESPRESSO",
        "backend_version": "7.6",
        "task": "relax",
        "method": "PBE / plane waves / PAW",
        "scf_converged": True,
        "geometry_converged": True,
        "total_energy_ev": energy,
        "bond_distance_angstrom": distance,
        "max_force_ev_per_angstrom": max_force,
        "total_magnetization_bohr_magnetons": total_moment,
        "charge": 0,
        "spin_multiplicity": 3,
        "settings": {
            "ecutwfc_ry": 60,
            "ecutrho_ry": 240,
            "vacuum_angstrom": 8.0,
            "energy_tolerance_ev": 1e-7,
            "force_tolerance_ev_per_angstrom": 0.03,
        },
        "pseudopotential": {
            "file": pseudo.name,
            "size_bytes": len(raw),
            "sha256": hashlib.sha256(raw).hexdigest(),
            "source": settings.pseudopotentials["O"].source,
            "license": settings.pseudopotentials["O"].license,
            "family": settings.pseudopotentials["O"].family,
        },
        "warnings": list(prepared.warnings),
    }
    (work / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"QE O2 triplet total energy: {energy:.10f} eV")
    print(f"QE relaxed O-O distance: {distance:.6f} Å")
    print(f"QE total magnetic moment: {total_moment:.4f} μB")
    print(f"QE maximum force: {max_force:.6f} eV/Å")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
