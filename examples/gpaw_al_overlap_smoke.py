"""Small real-GPAW smoke test for PAW-corrected neighboring-k overlaps."""
from __future__ import annotations

import json
from importlib.metadata import version
from pathlib import Path

import numpy as np
from ase import Atoms
from gpaw import FermiDirac, PW
from gpaw.old.calculator import GPAW

from molecular_lab.calculations.gpaw_overlap import calculate_gpaw_neighbor_overlap_magnitudes


def main() -> int:
    grid = 4
    lattice = 4.05
    cell = ((0, lattice / 2, lattice / 2), (lattice / 2, 0, lattice / 2),
            (lattice / 2, lattice / 2, 0))
    atoms = Atoms("Al", scaled_positions=((0, 0, 0),), cell=cell, pbc=True)
    work = Path("calculations/gpaw-al-overlap-smoke")
    work.mkdir(parents=True, exist_ok=True)
    calc = GPAW(
        mode=PW(350), xc="PBE", kpts={"size": (grid, grid, grid), "gamma": True},
        occupations=FermiDirac(width=0.05), convergence={"bands": "occupied"},
        symmetry="off", nbands=6, txt=str(work / "gpaw.log"),
    )
    atoms.calc = calc
    atoms.get_potential_energy()
    calc.diagonalize_full_hamiltonian(nbands=6)

    kpoints = np.asarray(calc.get_ibz_k_points(), dtype=float)
    if kpoints.shape != (grid**3, 3):
        raise RuntimeError(f"Expected {grid**3} full-zone points, got {kpoints.shape}")
    source = int(np.argmin(np.linalg.norm((kpoints + 0.5) % 1.0 - 0.5, axis=1)))
    source_mod = kpoints[source] % 1.0
    desired = np.asarray((1.0 / grid, 0.0, 0.0))
    target_mod = (source_mod + desired) % 1.0
    distance = np.linalg.norm((kpoints % 1.0 - target_mod + 0.5) % 1.0 - 0.5, axis=1)
    target = int(np.argmin(distance))
    raw_delta = kpoints[target] - kpoints[source]
    reciprocal_shift = np.rint(raw_delta - desired).astype(int)
    g_c = raw_delta - reciprocal_shift
    if not np.allclose(g_c, desired, rtol=0.0, atol=1e-8):
        raise RuntimeError(f"Could not construct forward mesh link: {g_c}")

    overlaps = calculate_gpaw_neighbor_overlap_magnitudes(
        calc, source_kpoint=source, target_kpoint=target,
        reciprocal_shift=tuple(int(x) for x in reciprocal_shift), band_count=6,
    )
    matrix = np.asarray(overlaps, dtype=float)
    if matrix.shape != (6, 6) or not np.isfinite(matrix).all():
        raise RuntimeError(f"Invalid PAW overlap matrix shape/values: {matrix.shape}")
    if float(matrix.max()) <= 0.0:
        raise RuntimeError("PAW overlap matrix is unexpectedly empty")
    result = {
        "backend": "GPAW", "backend_version": version("gpaw"),
        "grid_shape": [grid, grid, grid], "source_kpoint": source,
        "target_kpoint": target, "source_coordinate": kpoints[source].tolist(),
        "target_coordinate": kpoints[target].tolist(),
        "reciprocal_shift": reciprocal_shift.tolist(), "G_c": g_c.tolist(),
        "overlap_magnitudes": matrix.tolist(),
        "method": "GPAW get_wannier_integrals with PAW augmentation correction",
        "notes": ["Single serial adjacent-k-point smoke test; not full-mesh band tracking.",
                  "GPAW documents the augmentation phase correction as approximate."],
    }
    (work / "overlap_smoke.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
