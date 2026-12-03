"""Real GPAW full-zone Al mesh and marching-tetrahedra Fermi-surface smoke."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
from ase import Atoms
from gpaw import FermiDirac, GPAW, PW

from molecular_lab.materials.electronic_structure import BandChannelData
from molecular_lab.materials.kpoint_mesh import BandStructureMesh
from molecular_lab.materials.fermi_surface import extract_fermi_surface


def main() -> int:
    work = Path("calculations/gpaw-al-fermi-surface").resolve()
    work.mkdir(parents=True, exist_ok=True)
    lattice = 4.05
    cell = (
        (0.0, lattice / 2.0, lattice / 2.0),
        (lattice / 2.0, 0.0, lattice / 2.0),
        (lattice / 2.0, lattice / 2.0, 0.0),
    )
    atoms = Atoms("Al", scaled_positions=((0.0, 0.0, 0.0),), cell=cell, pbc=True)
    grid = (12, 12, 12)
    calculator = GPAW(
        mode=PW(350),
        xc="PBE",
        kpts={"size": grid, "gamma": True},
        occupations=FermiDirac(width=0.05),
        symmetry="off",
        nbands=6,
        txt=str(work / "gpaw-al-fermi-surface.log"),
    )
    atoms.calc = calculator
    total_energy = float(atoms.get_potential_energy())
    iterations = int(calculator.get_number_of_iterations())
    if iterations < 1:
        raise RuntimeError("GPAW did not report completed SCF iterations")

    points = np.asarray(calculator.get_bz_k_points(), dtype=float)
    weights = np.asarray(calculator.get_k_point_weights(), dtype=float)
    expected_count = math.prod(grid)
    if points.shape != (expected_count, 3) or weights.shape != (expected_count,):
        raise RuntimeError(f"Expected {expected_count} full-zone k-points, got {points.shape}")
    indexed = {}
    for source_index, point in enumerate(points):
        scaled = np.mod(point, 1.0) * np.asarray(grid)
        nearest = np.rint(scaled).astype(int) % np.asarray(grid)
        if np.max(np.abs(scaled - np.rint(scaled))) > 1e-8:
            raise RuntimeError(f"Non-grid k-point returned by GPAW: {point}")
        key = tuple(int(value) for value in nearest)
        if key in indexed:
            raise RuntimeError(f"Duplicate k-point in full mesh: {key}")
        indexed[key] = source_index
    if len(indexed) != expected_count:
        raise RuntimeError("GPAW did not provide every point in the full-zone mesh")

    band_count = int(calculator.get_number_of_bands())
    bands = [[] for _ in range(band_count)]
    ordered_weights = []
    for i in range(grid[0]):
        for j in range(grid[1]):
            for k in range(grid[2]):
                source = indexed[(i, j, k)]
                values = calculator.get_eigenvalues(kpt=source, spin=0)
                if len(values) != band_count:
                    raise RuntimeError("Inconsistent GPAW band count across k-points")
                for band, value in enumerate(values):
                    bands[band].append(float(value))
                ordered_weights.append(float(weights[source]))

    reciprocal = 2.0 * math.pi * np.linalg.inv(np.asarray(atoms.cell.array)).T
    mesh = BandStructureMesh(
        grid_shape=grid,
        channels=(BandChannelData("total", tuple(tuple(row) for row in bands)),),
        reciprocal_lattice_vectors_inv_angstrom=tuple(
            tuple(float(value) for value in row) for row in reciprocal
        ),
        weights=tuple(ordered_weights),
        notes=("GPAW symmetry-off full Brillouin-zone mesh for primitive fcc Al.",),
        method="PBE plane-wave with Fermi-Dirac smearing",
        backend="GPAW",
        backend_version=__import__("importlib.metadata", fromlist=["version"]).version("gpaw"),
    )
    fermi = float(calculator.get_fermi_level())
    crossing = []
    surfaces = []
    for band_index, energies in enumerate(bands, start=1):
        if min(energies) <= fermi <= max(energies):
            surface = extract_fermi_surface(
                mesh, spin_channel="total", band_index=band_index,
                fermi_level_ev=fermi,
            )
            crossing.append({
                "band_index": band_index,
                "minimum_energy_ev": min(energies),
                "maximum_energy_ev": max(energies),
                "triangle_count": surface.triangle_count,
            })
            if surface.triangle_count:
                surfaces.append({
                    "band_index": band_index,
                    "triangles_fractional": [
                        [list(vertex) for vertex in triangle]
                        for triangle in surface.triangles
                    ],
                })
    if not crossing or not surfaces:
        raise RuntimeError(
            f"No non-empty Fermi surface found at EF={fermi:.8f} eV; "
            f"crossing-band candidates={crossing}"
        )

    payload = {
        "format": "molecular-lab-fermi-surface-reference/v1",
        "workflow": "gpaw_al_full_zone_fermi_surface_smoke",
        "backend": "GPAW",
        "backend_version": mesh.backend_version,
        "method": mesh.method,
        "converged": True,
        "scf_iterations": iterations,
        "total_energy_ev": total_energy,
        "fermi_level_ev": fermi,
        "energy_unit": "eV",
        "reciprocal_coordinate_system": "fractional",
        "reciprocal_lattice_vectors_inv_angstrom": [
            list(row) for row in mesh.reciprocal_lattice_vectors_inv_angstrom
        ],
        "grid_shape": list(grid),
        "kpoint_count": len(points),
        "shift": [0.0, 0.0, 0.0],
        "periodic_axes": [True, True, True],
        "crossing_bands": crossing,
        "fermi_surfaces": surfaces,
        "notes": [
            "Real PBE/GPAW full-zone metallic Al smoke reference.",
            "12x12x12 mesh is a visualization smoke grid, not a Fermi-surface convergence study.",
            "Marching tetrahedra uses piecewise-linear band energies; crossings/degeneracies are not tracked.",
            "No transport or experimental validation is implied.",
        ],
    }
    target = work / "fermi_surface.json"
    target.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"Al GPAW SCF iterations: {iterations}")
    print(f"Al Fermi level: {fermi:.8f} eV")
    print(f"Crossing bands: {crossing}")
    print(f"Fermi surface artifact: {target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
