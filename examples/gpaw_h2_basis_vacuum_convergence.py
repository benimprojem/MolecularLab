"""GPAW H2 fixed-geometry LCAO basis/vacuum sensitivity study.

This is a small numerical convergence diagnostic, not an equilibrium geometry
or experimental benchmark. It reports energy differences rather than treating
absolute energies from different basis sets as directly comparable.
"""
from __future__ import annotations

import json
import math
from pathlib import Path

from ase import Atoms
from gpaw import GPAW


def main() -> int:
    work = Path("calculations/gpaw-h2-basis-vacuum").resolve()
    work.mkdir(parents=True, exist_ok=True)
    rows = []
    for basis_label, basis in (("paw-default", None), ("dzp", "dzp")):
        for vacuum in (5.0, 8.0, 11.0):
            label = f"{basis_label}-vacuum-{vacuum:g}A"
            atoms = Atoms(
                "H2",
                positions=((0.0, 0.0, 0.0), (0.0, 0.0, 0.74)),
            )
            atoms.center(vacuum=vacuum)
            atoms.set_pbc(False)
            log = work / f"{label}.log"
            calculator = GPAW(
                mode="lcao",
                basis=basis,
                xc="PBE",
                symmetry="off",
                maxiter=200,
                convergence={"energy": 1e-7},
                txt=str(log),
            )
            atoms.calc = calculator
            energy = float(atoms.get_potential_energy())
            forces = atoms.get_forces()
            max_force = max(
                (math.sqrt(sum(float(value) ** 2 for value in row)) for row in forces),
                default=0.0,
            )
            if not math.isfinite(energy) or not math.isfinite(max_force):
                raise RuntimeError(f"Non-finite GPAW result for {label}")
            rows.append({
                "basis": basis_label,
                "vacuum_angstrom": vacuum,
                "bond_distance_angstrom": 0.74,
                "total_energy_ev": energy,
                "max_force_ev_per_angstrom": max_force,
                "scf_iterations": int(calculator.get_number_of_iterations()),
                "log_file": str(log),
            })
            print(
                f"{label}: E={energy:.10f} eV; "
                f"|F|max={max_force:.7f} eV/Å"
            )

    summary = {
        "workflow": "gpaw_h2_basis_vacuum_convergence",
        "backend": "GPAW",
        "method": "PBE/LCAO",
        "fixed_geometry": {
            "formula": "H2",
            "bond_distance_angstrom": 0.74,
            "charge": 0,
            "spin_multiplicity": 1,
        },
        "basis_sets": ["PAW pseudo-partial-wave default (basis=None)", "DZP"],
        "vacuum_values_angstrom": [5.0, 8.0, 11.0],
        "results": rows,
        "notes": [
            "Fixed-geometry single-point calculations; no ionic relaxation.",
            "Basis-set and vacuum effects are reported separately. basis=None uses the always-available PAW pseudo partial waves; DZP uses the installed H.dzp.basis file.",
            "Absolute GPAW and QE energies are not compared across different PAW/USPP references.",
            "This is a bounded H2 diagnostic, not a universal basis recommendation.",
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
