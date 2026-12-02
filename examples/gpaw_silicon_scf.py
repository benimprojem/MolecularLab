"""Run a real GPAW PBE plane-wave SCF smoke test for primitive silicon."""
from __future__ import annotations

import json
import math
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

from molecular_lab.calculations.dft_settings import (
    ConvergenceSettings, DFTCalculationSettings, DFTOutput, DFTTask,
    EnergyCutoff, EnergyUnit, KPointMesh, KPointScheme,
)
from molecular_lab.calculations.execution import execute_dft_calculation
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure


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
        source="Ideal diamond-cubic silicon primitive-cell smoke-test model",
    )


def main() -> int:
    work = Path("calculations/gpaw-silicon-scf").resolve()
    work.mkdir(parents=True, exist_ok=True)
    log = work / "gpaw.log"
    structure = build_silicon()
    settings = DFTCalculationSettings(
        task=DFTTask.SCF,
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(350.0, EnergyUnit.EV),
        kpoint_mesh=KPointMesh((4, 4, 4), KPointScheme.GAMMA_CENTERED),
        pseudopotentials={},
        convergence=ConvergenceSettings(
            energy_tolerance_ev=1e-6,
            max_scf_iterations=150,
        ),
        requested_outputs=(DFTOutput.TOTAL_ENERGY,),
        notes="Real GPAW PBE silicon SCF smoke test; convergence study is separate.",
    )
    result = execute_dft_calculation(
        "gpaw", structure, settings, log_file=log,
    )
    try:
        gpaw_version = version("gpaw")
    except PackageNotFoundError:
        gpaw_version = result.backend_version or "unknown"
    try:
        setup_version = version("gpaw-data")
    except PackageNotFoundError:
        setup_version = "bundled/default GPAW setups"
    energy = result.total_energy_ev
    manifest = {
        "workflow": "silicon_gpaw_scf_smoke_test",
        "status": result.status.value,
        "message": result.message,
        "backend_version": result.backend_version,
        "gpaw_package_version": gpaw_version,
        "paw_setup_package_version": setup_version,
        "converged": result.converged,
        "total_energy_ev": energy,
        "energy_per_atom_ev": energy / len(structure.sites) if energy is not None else None,
        "settings": {
            "xc": "PBE",
            "mode": "plane-wave",
            "ecut_ev": 350.0,
            "kpoint_mesh": [4, 4, 4],
            "max_scf_iterations": 150,
            "energy_tolerance_ev": 1e-6,
        },
        "structure": {
            "lattice_vectors_angstrom": structure.lattice_vectors_angstrom,
            "fractional_sites": [
                {"element": site.element, "coordinates": site.fractional_coordinates}
                for site in structure.sites
            ],
        },
        "log_file": str(log),
    }
    manifest_path = work / "run_manifest.json"
    manifest_path.write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    if not result.succeeded or not result.converged:
        raise RuntimeError(
            f"GPAW SCF did not converge ({result.status.value}): {result.message}; see {log}"
        )
    if energy is None or not math.isfinite(energy) or energy >= 0.0:
        raise RuntimeError(f"GPAW returned an invalid total energy: {energy}")
    print(f"GPAW version: {gpaw_version}")
    print(f"PAW setups package: {setup_version}")
    print(f"Total energy: {energy:.12f} eV")
    print(f"Run manifest: {manifest_path}")
    print("Reminder: this run is not a cutoff/k-point convergence study.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
