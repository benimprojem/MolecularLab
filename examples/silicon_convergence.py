"""Run real silicon DFT cutoff and k-mesh convergence series.

This is a convergence data-gathering workflow, not a preset claim that the
chosen finite series is sufficient. The report compares adjacent values and
records whether the final adjacent differences fall below 1 meV/atom.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import shutil
from importlib.metadata import PackageNotFoundError, version

from molecular_lab.calculations import (
    ConvergenceSettings,
    DFTCalculationSettings,
    DFTOutput,
    DFTTask,
    EnergyCutoff,
    EnergyUnit,
    KPointMesh,
    KPointScheme,
    PseudopotentialReference,
    execute_dft_calculation,
)
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure


SERIES = {
    "qe": ((44.0, 8), (50.0, 8), (60.0, 8), (60.0, 10), (60.0, 12), (60.0, 16)),
    "gpaw": ((350.0, 8), (450.0, 8), (550.0, 8), (550.0, 10), (550.0, 12), (550.0, 16)),
}
TOLERANCE_MEV_PER_ATOM = 1.0


def build_silicon(a: float = 5.431) -> CrystalStructure:
    half = a / 2.0
    return CrystalStructure(
        structure_id="silicon-diamond-primitive",
        lattice_vectors_angstrom=(
            (0.0, half, half), (half, 0.0, half), (half, half, 0.0),
        ),
        sites=(
            CrystalSite("Si1", "Si", (0.0, 0.0, 0.0)),
            CrystalSite("Si2", "Si", (0.25, 0.25, 0.25)),
        ),
        source="Ideal diamond-cubic silicon primitive cell; fixed lattice for convergence series",
    )


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("qe", "gpaw"), required=True)
    parser.add_argument("--workdir", type=Path, default=None)
    parser.add_argument("--pseudo", type=Path)
    parser.add_argument("--pseudo-family", default="")
    parser.add_argument("--pseudo-source", default="")
    parser.add_argument("--pseudo-license", default="")
    parser.add_argument("--a", type=float, default=5.431)
    parser.add_argument("--energy-tolerance-mev-per-atom", type=float, default=TOLERANCE_MEV_PER_ATOM)
    return parser.parse_args()


def package_version(name: str) -> str:
    try:
        return version(name)
    except PackageNotFoundError:
        return "unknown"


def main() -> int:
    args = parse_args()
    if args.a <= 0 or args.energy_tolerance_mev_per_atom <= 0:
        raise ValueError("lattice parameter and convergence tolerance must be positive")
    if args.backend == "qe" and (
        args.pseudo is None or not args.pseudo_family.strip() or not args.pseudo_source.strip()
    ):
        raise ValueError("QE requires --pseudo, --pseudo-family and --pseudo-source")

    root = (args.workdir or Path(f"calculations/silicon-convergence/{args.backend}")).resolve()
    root.mkdir(parents=True, exist_ok=True)
    structure = build_silicon(args.a)
    atom_count = len(structure.sites)
    pseudo_hash = ""
    pseudo_name = ""
    pseudo_metadata = None

    if args.backend == "qe":
        source = args.pseudo.expanduser().resolve()
        if not source.is_file():
            raise FileNotFoundError(f"Si pseudopotential not found: {source}")
        pseudo_name = source.name
        pseudo_hash = hashlib.sha256(source.read_bytes()).hexdigest()
        pseudo_metadata = {
            "file_name": pseudo_name,
            "family": args.pseudo_family,
            "source": args.pseudo_source,
            "license": args.pseudo_license,
            "sha256": pseudo_hash,
        }

    records = []
    for cutoff, mesh in SERIES[args.backend]:
        case_name = f"ecut-{cutoff:g}-k{mesh}"
        case_dir = root / case_name
        case_dir.mkdir(parents=True, exist_ok=True)
        pseudo_refs = {}
        if args.backend == "qe":
            pseudo_dir = case_dir / "pseudo"
            pseudo_dir.mkdir(exist_ok=True)
            target = pseudo_dir / pseudo_name
            shutil.copy2(source, target)
            pseudo_refs = {
                "Si": PseudopotentialReference(
                    element="Si",
                    file_name=pseudo_name,
                    family=args.pseudo_family,
                    source=args.pseudo_source,
                    checksum=pseudo_hash,
                    license=args.pseudo_license,
                    valence_electrons=4.0,
                )
            }
            energy_cutoff = EnergyCutoff(cutoff, EnergyUnit.RYDBERG)
            charge_cutoff = EnergyCutoff(4.0 * cutoff, EnergyUnit.RYDBERG)
            scheme = KPointScheme.MONKHORST_PACK
        else:
            energy_cutoff = EnergyCutoff(cutoff, EnergyUnit.EV)
            charge_cutoff = None
            scheme = KPointScheme.GAMMA_CENTERED

        settings = DFTCalculationSettings(
            task=DFTTask.SCF,
            exchange_correlation="PBE",
            energy_cutoff=energy_cutoff,
            charge_density_cutoff=charge_cutoff,
            kpoint_mesh=KPointMesh((mesh, mesh, mesh), scheme),
            pseudopotentials=pseudo_refs,
            convergence=ConvergenceSettings(
                energy_tolerance_ev=1e-6,
                max_scf_iterations=180,
            ),
            requested_outputs=(DFTOutput.TOTAL_ENERGY,),
            notes="Silicon cutoff/k-mesh convergence series; fixed ideal lattice.",
        )
        log_path = case_dir / ("qe.log" if args.backend == "qe" else "gpaw.log")
        kwargs = {"log_file": log_path} if args.backend == "gpaw" else {}
        result = execute_dft_calculation(
            args.backend, structure, settings,
            working_directory=case_dir,
            **kwargs,
        )
        record = {
            "case": case_name,
            "cutoff": cutoff,
            "cutoff_unit": "Ry" if args.backend == "qe" else "eV",
            "charge_density_cutoff_ry": 4.0 * cutoff if args.backend == "qe" else None,
            "kpoint_mesh": [mesh, mesh, mesh],
            "status": result.status.value,
            "message": result.message,
            "backend_version": result.backend_version,
            "converged": result.converged,
            "total_energy_ev": result.total_energy_ev,
            "energy_per_atom_ev": (
                result.total_energy_ev / atom_count
                if result.total_energy_ev is not None else None
            ),
            "log_file": str(log_path),
        }
        if args.backend == "qe":
            (case_dir / "qe_stdout.log").write_text(result.stdout, encoding="utf-8")
            (case_dir / "qe_stderr.log").write_text(result.stderr, encoding="utf-8")
        if not result.succeeded or not result.converged or result.total_energy_ev is None:
            record["failed"] = True
            records.append(record)
            (root / "convergence_manifest.json").write_text(
                json.dumps({
                    "workflow": "silicon_dft_convergence",
                    "backend": args.backend,
                    "status": "failed",
                    "pseudopotential": pseudo_metadata,
                    "runs": records,
                }, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
                encoding="utf-8",
            )
            raise RuntimeError(f"{args.backend} convergence case {case_name} failed: {result.message}")
        records.append(record)
        print(
            f"{case_name}: {record['total_energy_ev']:.12f} eV total; "
            f"{record['energy_per_atom_ev']:.12f} eV/atom"
        )

    cutoff_records = [item for item in records if item["kpoint_mesh"][0] == SERIES[args.backend][0][1]]
    mesh_records = [item for item in records if item["cutoff"] == SERIES[args.backend][2][0]]
    cutoff_deltas = [
        {
            "from": left["case"],
            "to": right["case"],
            "delta_mev_per_atom": abs(
                right["energy_per_atom_ev"] - left["energy_per_atom_ev"]
            ) * 1000.0,
        }
        for left, right in zip(cutoff_records, cutoff_records[1:])
    ]
    mesh_deltas = [
        {
            "from": left["case"],
            "to": right["case"],
            "delta_mev_per_atom": abs(
                right["energy_per_atom_ev"] - left["energy_per_atom_ev"]
            ) * 1000.0,
        }
        for left, right in zip(mesh_records, mesh_records[1:])
    ]
    tolerance = args.energy_tolerance_mev_per_atom
    summary = {
        "workflow": "silicon_dft_convergence",
        "status": "completed",
        "backend": args.backend,
        "backend_version": records[-1]["backend_version"],
        "xc": "PBE",
        "structure": {
            "id": structure.structure_id,
            "lattice_parameter_angstrom": args.a,
            "atom_count": atom_count,
            "lattice_vectors_angstrom": structure.lattice_vectors_angstrom,
        },
        "pseudopotential": pseudo_metadata,
        "energy_tolerance_mev_per_atom": tolerance,
        "cutoff_adjacent_deltas": cutoff_deltas,
        "kmesh_adjacent_deltas": mesh_deltas,
        "cutoff_series_within_tolerance": bool(cutoff_deltas) and cutoff_deltas[-1]["delta_mev_per_atom"] <= tolerance,
        "kmesh_series_within_tolerance": bool(mesh_deltas) and mesh_deltas[-1]["delta_mev_per_atom"] <= tolerance,
        "runs": records,
        "interpretation": (
            "The final adjacent differences are reported against the selected tolerance. "
            "A completed series is not automatically a converged scientific result."
        ),
    }
    manifest = root / "convergence_manifest.json"
    manifest.write_text(
        json.dumps(summary, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"Cutoff adjacent deltas (meV/atom): {[round(x['delta_mev_per_atom'], 6) for x in cutoff_deltas]}")
    print(f"K-mesh adjacent deltas (meV/atom): {[round(x['delta_mev_per_atom'], 6) for x in mesh_deltas]}")
    print(f"Cutoff final step within {tolerance:g} meV/atom: {summary['cutoff_series_within_tolerance']}")
    print(f"K-mesh final step within {tolerance:g} meV/atom: {summary['kmesh_series_within_tolerance']}")
    print(f"Manifest: {manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
