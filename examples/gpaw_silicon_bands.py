"""Run a real GPAW PBE silicon fixed-density band-path smoke test."""
from __future__ import annotations

import json
import math
from pathlib import Path

from molecular_lab.calculations.dft_settings import (
    BandPath, BandPathPoint, ConvergenceSettings, DFTCalculationSettings,
    DFTOutput, DFTTask, EnergyCutoff, EnergyUnit, KPointMesh, KPointScheme,
)
from molecular_lab.calculations.execution import execute_dft_calculation
from molecular_lab.materials.silicon import build_silicon


def main() -> int:
    work = Path("calculations/gpaw-silicon-bands").resolve()
    work.mkdir(parents=True, exist_ok=True)
    log = work / "gpaw-bands.log"
    structure = build_silicon()
    path = BandPath((
        BandPathPoint((0.0, 0.0, 0.0), "G", 6),
        BandPathPoint((0.5, 0.0, 0.5), "X", 6),
        BandPathPoint((0.5, 0.5, 0.5), "L", 6),
        BandPathPoint((0.0, 0.0, 0.0), "G", 0),
    ))
    settings = DFTCalculationSettings(
        task=DFTTask.BANDS,
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(350.0, EnergyUnit.EV),
        kpoint_mesh=KPointMesh((4, 4, 4), KPointScheme.GAMMA_CENTERED),
        pseudopotentials={},
        convergence=ConvergenceSettings(
            energy_tolerance_ev=1e-6,
            max_scf_iterations=150,
        ),
        requested_outputs=(DFTOutput.BAND_STRUCTURE,),
        band_path=path,
        number_of_bands=8,
        notes="Real GPAW PBE silicon fixed-density band-path smoke test; not a convergence study.",
    )
    result = execute_dft_calculation("gpaw", structure, settings, log_file=log)
    if not result.succeeded or result.band_structure is None:
        raise RuntimeError(
            f"GPAW BANDS failed ({result.status.value}): {result.message}; see {log}"
        )
    bands = result.band_structure
    if (
        len(bands.kpoints) != path.sample_count
        or not bands.channels
        or len(bands.channels[0].energies_ev) != 8
    ):
        raise RuntimeError("GPAW returned an unexpected band-path shape")
    if any(
        not math.isfinite(value)
        for channel in bands.channels
        for band in channel.energies_ev
        for value in band
    ):
        raise RuntimeError("GPAW returned non-finite band energies")

    payload = {
        "format": "molecular-lab-band-structure-reference/v1",
        "workflow": "silicon_gpaw_bandstructure_smoke_test",
        "status": result.status.value,
        "message": result.message,
        "backend_version": result.backend_version,
        "converged": result.converged,
        "total_energy_ev": result.total_energy_ev,
        "fermi_level_ev": bands.fermi_level_ev,
        "method": bands.method,
        "energy_unit": "eV",
        "settings": {
            "xc": "PBE",
            "mode": "plane-wave",
            "ecut_ev": 350.0,
            "scf_kpoint_mesh": [4, 4, 4],
            "number_of_bands": 8,
            "band_path_coordinate_system": path.coordinate_system,
            "band_path": [
                {
                    "coordinates": list(point.coordinates),
                    "label": point.label,
                    "points_to_next": point.points_to_next,
                }
                for point in path.points
            ],
        },
        "kpoints": [list(point.coordinates) for point in bands.kpoints],
        "channels": [
            {
                "spin_channel": channel.spin_channel,
                "energies_ev": [list(values) for values in channel.energies_ev],
            }
            for channel in bands.channels
        ],
        "notes": list(bands.notes),
        "log_file": str(log),
    }
    manifest = work / "bands_reference.json"
    manifest.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"GPAW band points: {len(bands.kpoints)}")
    print(f"GPAW bands per channel: {len(bands.channels[0].energies_ev)}")
    print(f"Band reference: {manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
