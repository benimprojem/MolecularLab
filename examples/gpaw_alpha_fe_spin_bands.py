"""Real GPAW spin-polarized alpha-Fe band-splitting reference smoke test.

This is a ferromagnetic initialization/reference calculation, not a magnetic
phase comparison or a convergence study.
"""
from __future__ import annotations

import json
import math
from dataclasses import replace
from pathlib import Path

from molecular_lab.calculations.dft_settings import (
    BandPath, BandPathPoint, ConvergenceSettings, DFTCalculationSettings,
    DFTOutput, DFTTask, EnergyCutoff, EnergyUnit, KPointMesh, KPointScheme,
)
from molecular_lab.calculations.execution import execute_dft_calculation
from molecular_lab.structures.crystal import CrystalSite
from molecular_lab.structures.io import read_crystal_structure


def main() -> int:
    root = Path(__file__).resolve().parents[1]
    source = root / "molecular_lab/materials/data/structures/fe_alpha_bcc.json"
    work = Path("calculations/gpaw-alpha-fe-spin-bands").resolve()
    work.mkdir(parents=True, exist_ok=True)
    log = work / "gpaw-fe-spin-bands.log"
    reference = read_crystal_structure(source)
    # Explicit collinear ferromagnetic initial moments (mu_B), aligned on Fe sites.
    structure = replace(
        reference,
        structure_id="alpha-Fe-bcc-ferromagnetic-initialization",
        sites=tuple(
            replace(site, magnetic_moment_mu_b=2.2) for site in reference.sites
        ),
        magnetic_ordering="ferromagnetic initial state; self-consistent moments may change",
        notes=reference.notes + (
            "Initial site moments are 2.2 mu_B per Fe; final moments are solver outputs, not fixed constraints.",
        ),
    )
    path = BandPath((
        BandPathPoint((0.0, 0.0, 0.0), "G", 5),
        BandPathPoint((1.0, 0.0, 0.0), "H", 5),
        BandPathPoint((0.5, 0.5, 0.0), "N", 5),
        BandPathPoint((0.5, 0.5, 0.5), "P", 5),
        BandPathPoint((0.0, 0.0, 0.0), "G", 0),
    ))
    settings = DFTCalculationSettings(
        task=DFTTask.BANDS,
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(450.0, EnergyUnit.EV),
        kpoint_mesh=KPointMesh((4, 4, 4), KPointScheme.GAMMA_CENTERED),
        pseudopotentials={},
        spin_polarized=True,
        convergence=ConvergenceSettings(
            energy_tolerance_ev=1e-6,
            max_scf_iterations=180,
        ),
        requested_outputs=(DFTOutput.BAND_STRUCTURE,),
        band_path=path,
        number_of_bands=16,
        notes="Real GPAW spin-polarized alpha-Fe BANDS smoke test; not a convergence or magnetic-phase study.",
    )
    result = execute_dft_calculation("gpaw", structure, settings, log_file=log)
    if not result.succeeded or result.band_structure is None:
        raise RuntimeError(
            f"GPAW Fe BANDS failed ({result.status.value}): {result.message}; see {log}"
        )
    bands = result.band_structure
    if len(bands.kpoints) != path.sample_count or len(bands.channels) != 2:
        raise RuntimeError("GPAW Fe did not return two spin-resolved band channels")
    if any(
        not math.isfinite(value)
        for channel in bands.channels
        for band in channel.energies_ev
        for value in band
    ):
        raise RuntimeError("GPAW Fe returned non-finite band energies")
    maximum_spin_difference = max(
        abs(up[k][b] - down[k][b])
        for k in range(len(bands.kpoints))
        for b in range(min(
            len(bands.channels[0].energies_ev),
            len(bands.channels[1].energies_ev),
        ))
        for up, down in [(
            bands.channels[0].energies_ev,
            bands.channels[1].energies_ev,
        )]
    )
    if maximum_spin_difference < 1e-4:
        raise RuntimeError(
            "No measurable up/down band splitting found; inspect magnetic initialization and solver log"
        )
    payload = {
        "format": "molecular-lab-magnetic-band-reference/v1",
        "workflow": "alpha_fe_gpaw_spin_bands_smoke_test",
        "status": result.status.value,
        "converged": result.converged,
        "backend_version": result.backend_version,
        "total_energy_ev": result.total_energy_ev,
        "fermi_level_ev": bands.fermi_level_ev,
        "spin_channels": [
            {
                "spin_channel": channel.spin_channel,
                "energies_ev": [list(values) for values in channel.energies_ev],
            }
            for channel in bands.channels
        ],
        "maximum_same_index_spin_difference_ev": maximum_spin_difference,
        "initial_moments_mu_b": [site.magnetic_moment_mu_b for site in structure.sites],
        "structure_source": reference.source,
        "settings": {
            "xc": "PBE",
            "ecut_ev": 450.0,
            "scf_kpoint_mesh": [4, 4, 4],
            "number_of_bands": 16,
            "band_path": [
                {"coordinates": list(point.coordinates), "label": point.label,
                 "points_to_next": point.points_to_next}
                for point in path.points
            ],
        },
        "log_file": str(log),
        "notes": [
            "Initial moments seed a ferromagnetic state; they are not fixed constraints.",
            "This smoke test does not compare magnetic ordering, equilibrium moments, or convergence.",
        ],
    }
    manifest = work / "magnetic_bands_reference.json"
    manifest.write_text(
        json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
    print(f"Fe spin channels: {len(bands.channels)}")
    print(f"Maximum same-index up/down splitting: {maximum_spin_difference:.6f} eV")
    print(f"Magnetic band reference: {manifest}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
