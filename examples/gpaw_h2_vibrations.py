"""Real GPAW PBE/LCAO harmonic H2 vibrational-frequency smoke test."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
from ase import Atoms
from gpaw import GPAW
from ase.units import Debye

from molecular_lab.calculations.vibrations import calculate_vibrational_spectrum


def main() -> int:
    work = Path("calculations/gpaw-h2-vibrations").resolve()
    work.mkdir(parents=True, exist_ok=True)
    atoms = Atoms("H2", positions=[[5.0, 5.0, 5.0], [5.0, 5.0, 5.77764271]])
    atoms.set_cell((10.0, 10.0, 10.0))
    atoms.set_pbc(False)
    atoms.calc = GPAW(
        mode="lcao", basis="dzp", xc="PBE", symmetry="off",
        maxiter=150, convergence={"energy": 1e-6},
        txt=str(work / "gpaw-h2-vibrations.log"),
    )
    # Ensure the reference geometry's electronic state is converged first.
    energy = float(atoms.get_potential_energy())
    calculator = atoms.calc

    def forces(positions: np.ndarray) -> np.ndarray:
        atoms.set_positions(positions)
        return np.asarray(atoms.get_forces(), dtype=float)

    def dipole(positions: np.ndarray) -> np.ndarray:
        atoms.set_positions(positions)
        return np.asarray(atoms.get_dipole_moment(), dtype=float) / Debye

    spectrum = calculate_vibrational_spectrum(
        atoms.positions.copy(), atoms.get_masses(), forces,
        displacement_angstrom=0.01, dipole_evaluator=dipole,
        project_external_modes=True,
    )
    positive = [mode.frequency_cm1 for mode in spectrum.modes if mode.frequency_cm1 > 500.0]
    if len(positive) != 1:
        raise RuntimeError(f"Expected one H2 stretching mode, got {positive!r}")
    frequency = positive[0]
    if not 3500.0 <= frequency <= 5000.0:
        raise RuntimeError(f"H2 stretching frequency outside broad smoke bounds: {frequency:.2f} cm^-1")
    manifest = {
        "workflow": "gpaw_h2_harmonic_vibrations_smoke",
        "backend": "GPAW",
        "backend_version": __import__("importlib.metadata", fromlist=["version"]).version("gpaw"),
        "method": "PBE/LCAO (dzp), central finite-difference Hessian",
        "scf_converged": True,
        "reference_energy_ev": energy,
        "displacement_angstrom": spectrum.displacement_angstrom,
        "external_modes_projected": True,
        "frequency_unit": spectrum.frequency_unit,
        "modes": [
            {
                "frequency_cm1": mode.frequency_cm1,
                "character": mode.character,
                "ir_activity": mode.intensity,
                "mass_weighted_eigenvector": list(mode.mass_weighted_eigenvector),
            }
            for mode in spectrum.modes
        ],
        "stretching_frequency_cm1": frequency,
        "notes": [
            "Harmonic frequencies at a fixed supplied geometry; no anharmonic correction.",
            "H2 is a smoke reference, not a basis/vacuum/displacement convergence study.",
            "IR activity is finite-difference dipole-derivative activity in Debye^2/(amu*angstrom^2), not absolute km/mol.",
        ],
    }
    (work / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"H2 harmonic stretching frequency: {frequency:.2f} cm^-1")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
