"""Run a real GPAW PBE silicon total- and orbital-PDOS smoke test."""
from __future__ import annotations

import json
import math
from pathlib import Path

from molecular_lab.calculations.dft_settings import (
    ConvergenceSettings, DOSSettings, DFTCalculationSettings, DFTOutput, DFTTask,
    EnergyCutoff, EnergyUnit, KPointMesh, KPointScheme,
)
from molecular_lab.calculations.execution import execute_dft_calculation
from molecular_lab.materials.silicon import build_silicon


def main() -> int:
    work = Path("calculations/gpaw-silicon-dos").resolve()
    work.mkdir(parents=True, exist_ok=True)
    log = work / "gpaw-dos.log"
    structure = build_silicon()
    settings = DFTCalculationSettings(
        task=DFTTask.DOS,
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(350.0, EnergyUnit.EV),
        kpoint_mesh=KPointMesh((4, 4, 4), KPointScheme.GAMMA_CENTERED),
        pseudopotentials={},
        convergence=ConvergenceSettings(
            energy_tolerance_ev=1e-6,
            max_scf_iterations=150,
        ),
        dos=DOSSettings(-10.0, 10.0, points=401, broadening_ev=0.15),
        requested_outputs=(DFTOutput.DENSITY_OF_STATES, DFTOutput.PROJECTED_DOS),
        notes="Real GPAW PBE silicon total/atomic-orbital PDOS smoke test; not a convergence study.",
    )
    result = execute_dft_calculation(
        "gpaw", structure, settings, log_file=log,
    )
    if not result.succeeded or result.density_of_states is None:
        raise RuntimeError(
            f"GPAW DOS failed ({result.status.value}): {result.message}; see {log}"
        )
    dos = result.density_of_states
    if len(dos.energies_ev) != 401 or len(dos.channels) != 1:
        raise RuntimeError("GPAW DOS output dimensions do not match the requested grid")
    if any(not math.isfinite(value) or value < 0
           for value in dos.channels[0].density_states_per_ev):
        raise RuntimeError("GPAW returned invalid DOS values")

    pdos = result.projected_density_of_states
    if pdos is None or len(pdos.energies_ev) != 401 or not pdos.records:
        raise RuntimeError("GPAW returned no valid atomic-orbital PDOS reference")
    if any(not math.isfinite(value) or value < 0 for record in pdos.records for component in record.components for value in component.density_states_per_ev):
        raise RuntimeError("GPAW returned invalid projected DOS values")

    payload = {
        "format": "molecular-lab-dos-reference/v1",
        "workflow": "silicon_gpaw_total_dos_smoke_test",
        "status": result.status.value,
        "message": result.message,
        "backend_version": result.backend_version,
        "converged": result.converged,
        "total_energy_ev": result.total_energy_ev,
        "fermi_level_ev": dos.fermi_level_ev,
        "method": dos.method,
        "projection": dos.projection,
        "normalization": dos.normalization,
        "energy_unit": "eV",
        "dos_unit": "states/eV",
        "settings": {
            "xc": "PBE",
            "mode": "plane-wave",
            "ecut_ev": 350.0,
            "kpoint_mesh": [4, 4, 4],
            "energy_window_ev": [-10.0, 10.0],
            "points": 401,
            "gaussian_width_ev": 0.15,
        },
        "energies_ev": list(dos.energies_ev),
        "channels": [
            {
                "spin_channel": channel.spin_channel,
                "density_states_per_ev": list(channel.density_states_per_ev),
            }
            for channel in dos.channels
        ],
        "notes": list(dos.notes),
        "projected_dos": {
            "format": "molecular-lab-projected-dos-reference/v1",
            "method": pdos.method,
            "backend_version": pdos.backend_version,
            "fermi_level_ev": pdos.fermi_level_ev,
            "energies_ev": list(pdos.energies_ev),
            "records": [
                {
                    "atom_index": record.atom_index,
                    "element": record.element,
                    "shell_ordinal": record.wavefunction_index,
                    "angular_momentum": record.angular_momentum,
                    "spin_channel": record.spin_channel,
                    "local_dos_states_per_ev": list(record.local_dos_states_per_ev),
                    "components": [
                        {
                            "component_index": component.component_index,
                            "component_label": component.component_label,
                            "density_states_per_ev": list(component.density_states_per_ev),
                        }
                        for component in record.components
                    ],
                }
                for record in pdos.records
            ],
            "notes": list(pdos.notes),
        },
        "log_file": str(log),
    }
    manifest = work / "dos_reference.json"
    manifest.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"GPAW total DOS points: {len(dos.energies_ev)}")
    print(f"Fermi level: {dos.fermi_level_ev} eV")
    print(f"GPAW atom/orbital PDOS records: {len(pdos.records)}")
    print(f"DOS reference: {manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
