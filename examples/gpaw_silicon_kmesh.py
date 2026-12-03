"""Run a real GPAW full-zone silicon mesh/interpolation smoke test."""
from __future__ import annotations

import json
import math
from pathlib import Path

import numpy as np
import gpaw
from gpaw import GPAW, PW

from molecular_lab.materials.electronic_structure import BandChannelData
from molecular_lab.materials.kpoint_mesh import BandStructureMesh, interpolate_band_energy
from molecular_lab.materials.silicon import build_silicon
from molecular_lab.calculations.ase_bridge import to_ase_atoms


def main() -> int:
    work = Path("calculations/gpaw-silicon-kmesh").resolve()
    work.mkdir(parents=True, exist_ok=True)
    atoms = to_ase_atoms(build_silicon())
    grid = (4, 4, 4)
    calculator = GPAW(
        mode=PW(350),
        xc="PBE",
        kpts={"size": grid, "gamma": True},
        symmetry="off",
        nbands=8,
        txt=str(work / "gpaw-kmesh.log"),
    )
    atoms.calc = calculator
    total_energy = atoms.get_potential_energy()
    # GPAW 26.11's ASECalculator exposes the SCF iteration count through
    # get_number_of_iterations(). A successful energy request returns only
    # after convergence; otherwise GPAW raises KohnShamConvergenceError.
    scf_iterations = int(calculator.get_number_of_iterations())
    if scf_iterations < 1:
        raise RuntimeError("GPAW did not report any completed SCF iterations")

    points = np.asarray(calculator.get_bz_k_points(), dtype=float)
    weights = np.asarray(calculator.get_k_point_weights(), dtype=float)
    if points.shape != (math.prod(grid), 3) or weights.shape != (math.prod(grid),):
        raise RuntimeError(
            f"Expected a full {grid} mesh, got k-points={points.shape}, weights={weights.shape}"
        )

    indexed = {}
    for source_index, point in enumerate(points):
        wrapped = np.mod(point, 1.0)
        scaled = wrapped * np.asarray(grid)
        nearest = np.rint(scaled).astype(int) % np.asarray(grid)
        if np.max(np.abs(scaled - np.rint(scaled))) > 1e-8:
            raise RuntimeError(f"GPAW returned a non-grid k-point: {point}")
        key = tuple(int(value) for value in nearest)
        if key in indexed:
            raise RuntimeError(f"GPAW returned a duplicate mesh point: {key}")
        indexed[key] = source_index
    if len(indexed) != math.prod(grid):
        raise RuntimeError("GPAW did not provide every point of the requested full mesh")

    spin_count = calculator.get_number_of_spins()
    channels = []
    for spin in range(spin_count):
        bands = [[] for _ in range(calculator.get_number_of_bands())]
        for i in range(grid[0]):
            for j in range(grid[1]):
                for k in range(grid[2]):
                    source_index = indexed[(i, j, k)]
                    eigenvalues = calculator.get_eigenvalues(kpt=source_index, spin=spin)
                    if len(eigenvalues) != len(bands):
                        raise RuntimeError("GPAW returned inconsistent band counts across k-points")
                    for band_index, value in enumerate(eigenvalues):
                        bands[band_index].append(float(value))
        channels.append({
            "spin_channel": "total" if spin_count == 1 else ("spin-up" if spin == 0 else "spin-down"),
            "energies_ev": tuple(tuple(row) for row in bands),
        })

    reciprocal = 2.0 * math.pi * np.linalg.inv(np.asarray(atoms.cell.array)).T
    mesh = BandStructureMesh(
        grid_shape=grid,
        channels=tuple(
            BandChannelData(item["spin_channel"], item["energies_ev"])
            for item in channels
        ),
        reciprocal_lattice_vectors_inv_angstrom=tuple(
            tuple(float(value) for value in row) for row in reciprocal
        ),
        weights=tuple(float(weights[indexed[(i, j, k)]])
                      for i in range(grid[0]) for j in range(grid[1]) for k in range(grid[2])),
        notes=("GPAW symmetry-off full Brillouin-zone mesh.",),
        method="PBE plane-wave",
        backend="GPAW",
        backend_version=gpaw.__version__,
    )

    channel_name = channels[0]["spin_channel"]
    interpolation_samples = []
    for point in ((0.0, 0.0, 0.0), (0.125, 0.125, 0.125), (0.5, 0.5, 0.5)):
        interpolation_samples.append({
            "fractional_kpoint": list(point),
            "band_1_energy_ev": interpolate_band_energy(
                mesh, point, spin_channel=channel_name, band_index=1
            ),
        })

    # A mesh vertex must reproduce the solver's raw eigenvalue exactly.
    node = (0.25, 0.25, 0.25)
    node_index = indexed[(1, 1, 1)]
    raw_node_energy = float(calculator.get_eigenvalues(kpt=node_index, spin=0)[0])
    interpolated_node_energy = interpolate_band_energy(
        mesh, node, spin_channel=channel_name, band_index=1
    )
    if not math.isclose(raw_node_energy, interpolated_node_energy, rel_tol=0.0, abs_tol=1e-10):
        raise RuntimeError("Trilinear interpolation does not reproduce a GPAW mesh vertex")

    # Periodically equivalent points must evaluate to the same interpolated value.
    boundary_point = (0.0625, 0.125, 0.1875)
    wrapped_point = (1.0625, -0.875, 2.1875)
    boundary_energy = interpolate_band_energy(
        mesh, boundary_point, spin_channel=channel_name, band_index=1
    )
    wrapped_energy = interpolate_band_energy(
        mesh, wrapped_point, spin_channel=channel_name, band_index=1
    )
    if not math.isclose(boundary_energy, wrapped_energy, rel_tol=0.0, abs_tol=1e-10):
        raise RuntimeError("Periodic interpolation failed for equivalent reciprocal coordinates")

    payload = {
        "format": "molecular-lab-band-mesh-reference/v1",
        "workflow": "silicon_gpaw_full_bz_mesh_smoke_test",
        "backend": "GPAW",
        "backend_version": gpaw.__version__,
        "method": "PBE plane-wave",
        "converged": True,
        "scf_iterations": scf_iterations,
        "total_energy_ev": float(total_energy),
        "fermi_level_ev": float(calculator.get_fermi_level()),
        "energy_unit": "eV",
        "reciprocal_coordinate_system": "fractional",
        "reciprocal_basis_unit": "angstrom^-1",
        "grid_shape": list(grid),
        "shift": [0.0, 0.0, 0.0],
        "periodic_axes": [True, True, True],
        "weights": list(mesh.weights),
        "reciprocal_lattice_vectors_inv_angstrom": [
            list(row) for row in mesh.reciprocal_lattice_vectors_inv_angstrom
        ],
        "channels": [
            {
                "spin_channel": item["spin_channel"],
                "energies_ev": [list(row) for row in item["energies_ev"]],
            }
            for item in channels
        ],
        "interpolation_samples": interpolation_samples,
        "grid_vertex_check": {
            "fractional_kpoint": list(node),
            "raw_gpaw_energy_ev": raw_node_energy,
            "interpolated_energy_ev": interpolated_node_energy,
            "absolute_error_ev": abs(raw_node_energy - interpolated_node_energy),
        },
        "periodic_boundary_check": {
            "fractional_kpoint": list(boundary_point),
            "equivalent_wrapped_kpoint": list(wrapped_point),
            "energy_ev": boundary_energy,
            "absolute_error_ev": abs(boundary_energy - wrapped_energy),
        },
        "notes": [
            "Smoke-level full-zone sampling and trilinear interpolation reference.",
            "This is not a k-mesh convergence study or a validated Fermi surface.",
        ],
    }
    target = work / "kmesh_reference.json"
    target.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    print(f"GPAW SCF iterations: {scf_iterations}")
    print(f"GPAW full-zone k-points: {len(points)}")
    print(f"GPAW spin channels: {spin_count}")
    print(f"Mesh reference: {target}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
