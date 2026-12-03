"""Real GPAW linear-response TDDFT Na2 optical absorption smoke reference."""
from __future__ import annotations

import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
from ase import Atoms
from gpaw import GPAW
from gpaw.lrtddft import LrTDDFT, photoabsorption_spectrum


def main() -> int:
    work = Path("calculations/gpaw-na2-optical").resolve()
    work.mkdir(parents=True, exist_ok=True)
    atoms = Atoms("Na2", positions=((0.0, 0.0, 0.0), (3.12, 0.0, 0.0)))
    atoms.center(vacuum=4.0)
    atoms.set_pbc(False)
    calculator = GPAW(
        mode="fd", h=0.25, xc="PBE", setups={"Na": "1"},
        nbands=12, symmetry="off", legacy_gpaw=True,
        txt=str(work / "gpaw-na2-ground-state.log"),
    )
    atoms.calc = calculator
    ground_state_energy = float(atoms.get_potential_energy())
    ground_state_file = work / "na2-ground-state.gpw"
    calculator.write(str(ground_state_file), mode="all")

    response = LrTDDFT(
        calculator, xc="LDA", restrict={"istart": 0, "jend": 8}
    )
    response.diagonalize()
    response_file = work / "na2-lr-tddft.gz"
    response.write(str(response_file))
    spectrum_file = work / "na2-absorption-spectrum.dat"
    photoabsorption_spectrum(
        response, str(spectrum_file), width=0.15,
        e_min=0.0, e_max=8.0, delta_e=0.05,
    )
    data = np.loadtxt(spectrum_file, comments="#")
    if data.ndim != 2 or data.shape[0] < 10 or data.shape[1] < 2:
        raise RuntimeError("GPAW did not produce a valid optical spectrum grid")
    if not np.isfinite(data).all() or float(np.max(np.abs(data[:, 1]))) <= 0.0:
        raise RuntimeError("GPAW optical spectrum is empty or non-finite")
    manifest = {
        "workflow": "gpaw_na2_linear_response_tddft_smoke",
        "backend": "GPAW",
        "backend_version": version("gpaw"),
        "method": "PBE ground state + LDA linear-response TDDFT (Casida)",
        "ground_state_energy_ev": ground_state_energy,
        "molecule": "Na2",
        "bond_distance_angstrom": float(atoms.get_distance(0, 1)),
        "vacuum_angstrom": 4.0,
        "grid_spacing_angstrom": 0.25,
        "unoccupied_state_restriction": {"istart": 0, "jend": 8},
        "spectrum": {
            "file": str(spectrum_file),
            "energy_min_ev": float(data[:, 0].min()),
            "energy_max_ev": float(data[:, 0].max()),
            "grid_points": int(data.shape[0]),
            "columns": int(data.shape[1]),
            "maximum_signal": float(np.max(np.abs(data[:, 1]))),
        },
        "notes": [
            "Optical response is calculated from linear-response TDDFT, not inferred from the ground-state Kohn-Sham gap.",
            "This is a small smoke reference; basis/grid, vacuum, unoccupied-state and spectral broadening convergence remain required.",
            "The legacy GPAW response interface is used because this LrTDDFT implementation is exposed through that interface.",
        ],
    }
    (work / "run_manifest.json").write_text(
        json.dumps(manifest, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )
    print(f"Na2 LR-TDDFT spectrum: {data.shape[0]} points")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
