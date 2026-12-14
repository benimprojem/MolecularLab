"""Real GPAW fcc-Al Fermi-surface mesh-density study (one grid per invocation)."""
from __future__ import annotations

import argparse
import json
import math
from importlib.metadata import version
from pathlib import Path

import numpy as np
from ase import Atoms
from gpaw import FermiDirac, GPAW, PW

from molecular_lab.materials.electronic_structure import BandChannelData
from molecular_lab.materials.kpoint_mesh import BandStructureMesh
from molecular_lab.materials.fermi_surface import extract_fermi_surface


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--grid", type=int, choices=(20, 24, 28), required=True)
    parser.add_argument("--smearing-ev", type=float, default=0.05)
    args = parser.parse_args()
    n = args.grid
    if not math.isfinite(args.smearing_ev) or args.smearing_ev <= 0:
        parser.error("--smearing-ev must be finite and positive")
    width = float(args.smearing_ev)
    suffix = "" if math.isclose(width, 0.05, abs_tol=1e-12) else f"-smear-{width:g}"
    work = Path(f"calculations/gpaw-al-fermi-mesh-{n}{suffix}").resolve()
    work.mkdir(parents=True, exist_ok=True)

    a = 4.05
    cell = ((0, a / 2, a / 2), (a / 2, 0, a / 2), (a / 2, a / 2, 0))
    atoms = Atoms("Al", scaled_positions=((0, 0, 0),), cell=cell, pbc=True)
    calculator = GPAW(
        mode=PW(350), xc="PBE", kpts={"size": (n, n, n), "gamma": True},
        occupations=FermiDirac(width=width), convergence={"bands": "occupied"},
        symmetry="off", nbands=6,
        txt=str(work / "gpaw.log"),
    )
    atoms.calc = calculator
    energy = float(atoms.get_potential_energy())
    iterations = int(calculator.get_number_of_iterations())
    if iterations < 1:
        raise RuntimeError("GPAW SCF did not complete")

    # Converge the ground-state density first, then obtain empty bands by
    # exact diagonalization of the fixed plane-wave Hamiltonian. GPAW
    # recommends this over iteratively converging every empty band in SCF.
    nbands = int(calculator.get_number_of_bands())
    calculator.diagonalize_full_hamiltonian(nbands=nbands)

    # get_eigenvalues(kpt=...) indexes the irreducible-zone eigenvalue
    # arrays. With symmetry disabled the IBZ is the complete BZ, but use
    # the IBZ coordinate list explicitly so coordinate->index lookup and
    # eigenvalue retrieval are guaranteed to share the same index space.
    kpoints = np.asarray(calculator.get_ibz_k_points(), dtype=float)
    weights = np.asarray(calculator.get_k_point_weights(), dtype=float)
    if kpoints.shape != (n**3, 3) or weights.shape != (n**3,):
        raise RuntimeError(f"Expected {n**3} full-zone IBZ k-points, got {kpoints.shape}")
    if not np.isclose(float(weights.sum()), 1.0, rtol=0.0, atol=1e-10):
        raise RuntimeError("Full-zone k-point weights do not sum to one")
    lookup = {}
    for idx, point in enumerate(kpoints):
        scaled = np.mod(point, 1.0) * n
        rounded = np.rint(scaled).astype(int) % n
        if np.max(np.abs(scaled - np.rint(scaled))) > 1e-8:
            raise RuntimeError(f"Non-grid point: {point}")
        key = tuple(int(x) for x in rounded)
        if key in lookup:
            raise RuntimeError(f"Duplicate mesh point: {key}")
        lookup[key] = idx
    if len(lookup) != n**3:
        raise RuntimeError("Full-zone grid is incomplete")

    bands = [[] for _ in range(nbands)]
    ordered_weights = []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                src = lookup[(i, j, k)]
                eig = calculator.get_eigenvalues(kpt=src, spin=0)
                for b, value in enumerate(eig):
                    bands[b].append(float(value))
                ordered_weights.append(float(weights[src]))

    reciprocal = 2 * math.pi * np.linalg.inv(np.asarray(atoms.cell.array)).T
    mesh = BandStructureMesh(
        grid_shape=(n, n, n),
        channels=(BandChannelData("total", tuple(tuple(row) for row in bands)),),
        reciprocal_lattice_vectors_inv_angstrom=tuple(tuple(float(x) for x in row) for row in reciprocal),
        weights=tuple(ordered_weights),
        notes=("GPAW symmetry-off full-zone fcc Al mesh-density series.",),
        method="PBE plane-wave with Fermi-Dirac smearing", backend="GPAW",
        backend_version=version("gpaw"),
    )
    ef = float(calculator.get_fermi_level())
    crossing = []
    surface_bands = []
    for b, values in enumerate(bands, start=1):
        if min(values) <= ef <= max(values):
            surf = extract_fermi_surface(mesh, spin_channel="total", band_index=b, fermi_level_ev=ef)
            area = 0.0
            for triangle in surf.triangles:
                xyz = [np.asarray(v, dtype=float) @ reciprocal for v in triangle]
                area += 0.5 * float(np.linalg.norm(np.cross(xyz[1]-xyz[0], xyz[2]-xyz[0])))
            surface_bands.append({
                "band_index": b,
                "triangles": [[[float(v) for v in point] for point in triangle] for triangle in surf.triangles],
            })
            crossing.append({
                "band_index": b, "min_ev": min(values), "max_ev": max(values),
                "triangle_count": surf.triangle_count,
                "surface_area_inv_angstrom2": area,
            })
    if not crossing or not any(x["triangle_count"] for x in crossing):
        raise RuntimeError("No non-empty Fermi surface extracted")
    result = {
        "format": "molecular-lab-al-fermi-mesh-study/v1",
        "backend": "GPAW", "backend_version": mesh.backend_version,
        "method": mesh.method, "smearing_width_ev": width, "converged": True,
        "scf_converged": True, "empty_band_method": "fixed_potential_exact_diagonalization",
        "convergence_criteria": {"bands": "occupied"}, "scf_iterations": iterations,
        "total_energy_ev": energy, "fermi_level_ev": ef,
        "grid_shape": [n, n, n], "kpoint_count": len(kpoints),\n        "kpoint_index_source": "get_ibz_k_points",
        "crossing_bands": crossing,
        "cell_lattice_angstrom": a,
        "notes": [f"Fixed primitive fcc Al cell, 350 eV cutoff, and Fermi-Dirac width {width:g} eV.",
                  "Symmetry off; full-zone uniform Gamma-centered mesh; eigenvalue indices mapped from GPAW IBZ coordinates.",
                  "Ground-state SCF converged using occupied-band criteria; empty bands obtained by exact diagonalization of the fixed plane-wave Hamiltonian.",
                  "Triangle area is a discretized mesh-dependent geometric diagnostic, not a validated experimental Fermi-surface area."],
    }
    out = work / "mesh_summary.json"
    out.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    mesh_document = {
        "format": "molecular-lab-fermi-surface-mesh/v1",
        "reciprocal_lattice_vectors_inv_angstrom": [[float(x) for x in row] for row in reciprocal],
        "fermi_level_ev": ef, "grid_shape": [n, n, n], "bands": surface_bands,
        "notes": ["GPAW sampled full-zone eigenvalues; piecewise-linear marching tetrahedra.",
                  "Band indices are not overlap-tracked across k-points; visualization only."],
    }
    (work / "fermi_surface_mesh.json").write_text(
        json.dumps(mesh_document, separators=(",", ":"), allow_nan=False) + "\n", encoding="utf-8"
    )
    print(json.dumps(result, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
