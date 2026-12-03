"""QE H2 fixed-geometry plane-wave cutoff/vacuum sensitivity study."""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import subprocess
from pathlib import Path

from ase.io import read as ase_read

from molecular_lab.calculations.dft_settings import (
    EnergyCutoff, EnergyUnit, PseudopotentialReference,
)
from molecular_lab.calculations.quantum_espresso import (
    MolecularQESettings, prepare_qe_molecular_input,
)
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--pseudo", required=True)
    parser.add_argument("--workdir", default="calculations/qe-h2-cutoff-vacuum")
    args = parser.parse_args()
    pseudo = Path(args.pseudo).resolve()
    raw = pseudo.read_bytes()
    header = raw[:4096].decode("utf-8", errors="replace")
    for token in ("<UPF", "Element:  H", "Functional: PBE", "Pseudopotential type: USPP"):
        if token not in header:
            raise RuntimeError(f"Unexpected H pseudopotential header; missing {token!r}")
    checksum = hashlib.sha256(raw).hexdigest()
    expected = "27f8a7e87851d59a2698237d6ab4578d62950640f4f175781b015a0ce731f962"
    if checksum != expected:
        raise RuntimeError(f"H UPF checksum mismatch: {checksum}")
    work = Path(args.workdir).resolve()
    pseudo_dir = work / "pseudo"
    pseudo_dir.mkdir(parents=True, exist_ok=True)
    (pseudo_dir / pseudo.name).write_bytes(raw)

    molecule = MolecularStructure(
        structure_id="h2-qe-fixed-geometry",
        atoms=(
            MolecularAtom("H1", "H", (0.0, 0.0, 0.0)),
            MolecularAtom("H2", "H", (0.0, 0.0, 0.74)),
        ),
        bonds=(MolecularBond("H1", "H2", 1.0),),
        net_charge=0,
        spin_multiplicity=1,
        source="Fixed-geometry H2 QE cutoff/vacuum convergence diagnostic",
    )
    pseudo_reference = PseudopotentialReference(
        element="H",
        file_name=pseudo.name,
        family="SSSP 1.3.0 PBE / PSlibrary 1.0.0 USPP",
        source="https://sources.debian.org/src/quantum-espresso-data-sssp/1.3.0-3/H.pbe-rrkjus_psl.1.0.0.UPF",
        valence_electrons=1,
        checksum=checksum,
        license="GPL-2.0-or-later (PSlibrary 1.0.0)",
    )
    configurations = (
        (60.0, 221.0, 8.0),
        (80.0, 320.0, 8.0),
        (100.0, 400.0, 8.0),
        (80.0, 320.0, 10.0),
        (80.0, 320.0, 12.0),
    )
    rows = []
    for index, (ecutwfc, ecutrho, vacuum) in enumerate(configurations, start=1):
        label = f"wfc-{ecutwfc:g}-rho-{ecutrho:g}-vac-{vacuum:g}A"
        directory = work / label
        directory.mkdir(parents=True, exist_ok=True)
        (directory / "pseudo").mkdir(exist_ok=True)
        (directory / "pseudo" / pseudo.name).write_bytes(raw)
        settings = MolecularQESettings(
            exchange_correlation="PBE",
            energy_cutoff=EnergyCutoff(ecutwfc, EnergyUnit.RYDBERG),
            charge_density_cutoff=EnergyCutoff(ecutrho, EnergyUnit.RYDBERG),
            pseudopotentials={"H": pseudo_reference},
            task="scf",
            vacuum_angstrom=vacuum,
            max_scf_iterations=200,
            energy_tolerance_ev=1e-7,
        )
        prepared = prepare_qe_molecular_input(
            molecule, settings, prefix=f"h2_conv_{index}",
            outdir="./tmp", pseudo_dir="./pseudo",
        )
        input_path = directory / "h2.in"
        output_path = directory / "h2.out"
        input_path.write_text(prepared.input_text, encoding="utf-8")
        with output_path.open("w", encoding="utf-8") as output:
            completed = subprocess.run(
                ["pw.x", "-in", str(input_path)],
                cwd=directory, stdout=output, stderr=subprocess.STDOUT,
                check=False, text=True, timeout=600,
            )
        text = output_path.read_text(encoding="utf-8", errors="replace")
        if completed.returncode != 0 or "JOB DONE." not in text:
            raise RuntimeError(f"QE failed for {label}; inspect {output_path}")
        if "convergence has been achieved" not in text:
            raise RuntimeError(f"QE SCF did not converge for {label}")
        atoms = ase_read(str(output_path), index=-1, format="espresso-out")
        energy = float(atoms.get_potential_energy())
        if not math.isfinite(energy):
            raise RuntimeError(f"QE returned non-finite energy for {label}")
        rows.append({
            "ecutwfc_ry": ecutwfc,
            "ecutrho_ry": ecutrho,
            "vacuum_angstrom": vacuum,
            "bond_distance_angstrom": 0.74,
            "total_energy_ev": energy,
            "scf_converged": True,
            "log_file": str(output_path),
        })
        print(f"{label}: E={energy:.10f} eV")

    summary = {
        "workflow": "qe_h2_cutoff_vacuum_convergence",
        "backend": "Quantum ESPRESSO 7.6",
        "method": "PBE/plane-wave/USPP",
        "fixed_geometry": {
            "formula": "H2",
            "bond_distance_angstrom": 0.74,
            "charge": 0,
            "spin_multiplicity": 1,
        },
        "pseudopotential": {
            "file": pseudo.name,
            "sha256": checksum,
            "family": pseudo_reference.family,
            "license": pseudo_reference.license,
        },
        "configurations": rows,
        "notes": [
            "Fixed-geometry single-point SCF calculations; no ionic relaxation.",
            "Wavefunction/charge-density cutoff and vacuum sensitivity are varied separately.",
            "This is a bounded H2 diagnostic, not a universal cutoff recommendation.",
            "QE USPP and GPAW PAW total-energy references must not be compared as absolute energies.",
        ],
    }
    output = work / "convergence_summary.json"
    output.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"Summary: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
