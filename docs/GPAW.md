# GPAW Adapter

## Purpose

The GPAW adapter prepares an ASE `Atoms` object and calculator configuration. The execution layer runs SCF/relaxation and now supports total DOS as a post-SCF task.

Implementation: `molecular_lab/calculations/gpaw.py`.

## Supported initial scope

- SCF, fixed-cell ionic relaxation, fully periodic variable-cell relaxation, and total DOS execution after SCF
- GPAW plane-wave mode, with the shared energy cutoff converted to eV
- Gamma-centered or Monkhorst-Pack k-point mesh selection, with zero explicit fractional shifts
- Exchange-correlation identifier, total charge, spin-polarized flag, maximum SCF iterations, and convergence dictionary
- Fermi-Dirac smearing
- ASE `FrechetCellFilter` target preparation for variable-cell relaxation
- Optional scalar pressure for VC-RELAX, converted from GPa to eV/Å³

## GPAW-specific PAW setups

GPAW uses PAW setups supplied by the local GPAW installation. It does not consume the QE-style external pseudopotential filenames in `DFTCalculationSettings.pseudopotentials`. The adapter deliberately does not pretend those files are GPAW setup identifiers. Setup selection/availability is left to GPAW's installed setup library and is not verified here.

## Explicitly unsupported

- BANDS and projected DOS post-processing
- Spin-orbit coupling in this initial adapter
- Site-resolved initial magnetic moments
- Non-zero explicit k-point shifts
- Gaussian, Methfessel-Paxton, and cold smearing (Fermi-Dirac only)
- Partial periodicity in the plane-wave mode
- Band-structure and projected-DOS result extraction; DOS is total-only at present

Unsupported requests raise `GPAWInputError`.

## Units and interpretation

- Plane-wave cutoff is passed to GPAW in eV.
- K-point mesh is passed as ASE/GPAW `{'size': (...), 'gamma': bool}`.
- Smearing width remains in eV.
- The shared energy tolerance is passed to GPAW `convergence['energy']`. GPAW documents this criterion per valence electron, so it is not numerically identical to every backend's similarly named threshold.
- Force tolerance is supplied both as GPAW's SCF force convergence criterion and as the separate ASE optimizer `fmax` suggestion. The caller must explicitly configure and run the optimizer.
- Pressure for the ASE cell filter is converted to eV/Å³ (1 GPa ≈ 0.006241509074 eV/Å³).

## Usage

```python
from ase.optimize import BFGS
from molecular_lab.calculations.gpaw import (
    prepare_gpaw_input, create_gpaw_calculator, build_optimization_target,
)

prepared = prepare_gpaw_input(crystal, settings)
calculator = create_gpaw_calculator(prepared, txt="gpaw.log")
prepared.atoms.calc = calculator

if prepared.task.value == "scf":
    energy = prepared.atoms.get_potential_energy()
else:
    target = build_optimization_target(prepared)
    optimizer = BFGS(target, trajectory="relax.traj")
    optimizer.run(fmax=prepared.optimizer_fmax_ev_per_angstrom or 0.05)
```

The example is an execution recipe; the adapter functions themselves do not execute it. Variable-cell relaxation uses ASE's `FrechetCellFilter` and requires GPAW stress support, for which plane-wave mode is selected.

## Scientific boundary

Preparing a calculator is not a calculation result. The user must verify GPAW and ASE versions, PAW setup availability, XC support, cutoff/k-point/SCF convergence, and physical suitability of the model. No experimental property or stability claim follows from this adapter.


## Total DOS workflow

`execute_gpaw` accepts `DFTTask.DOS` with an explicit `DOSSettings`. It runs
the configured SCF calculation, then uses the installed GPAW calculator's
`dos(shift_fermi_level=False)` API to sample the requested absolute energy
window. The output stores the Fermi level separately, the Gaussian width in
eV, and DOS values in states/eV. Spin-polarized calculations produce separate
`spin_up` and `spin_down` channels; non-spin-polarized calculations produce
`total`.

This implementation uses GPAW's local PAW setup database. It does not yet
provide band-path sampling, k-resolved projections, atom/orbital PDOS, or
cross-backend real-reference validation for DOS.


### Real total-DOS reference

The real GPAW 26.11.0 silicon PBE workflow passed with the installed
`gpaw-data` PAW setups: 401 points from -10 to +10 eV, Gaussian width
0.15 eV, and Fermi level 5.661276 eV. The archived JSON contains the absolute
energy grid and DOS values in states/eV.

- CI run: https://github.com/benimprojem/MolecularLab/actions/runs/47046763244
- Artifact: `gpaw-silicon-real-run` (includes `calculations/gpaw-silicon-dos/dos_reference.json`)


## GPAW fixed-density band path

For `DFTTask.BANDS`, supply both `band_path` and `number_of_bands`.
The path is sampled linearly from the declared fractional reciprocal-space
vertices, with each segment's `points_to_next` defining its subdivisions.
After the ground-state SCF, GPAW's `fixed_density(kpts=..., symmetry="off")`
workflow evaluates the path. Energies are normalized to the common
`BandStructureData` model with a separate Fermi level and spin-up/down
channels when applicable.

The implementation has synthetic tests for the data shape and spin channel
mapping. A real silicon PBE band-path run is being added to the GPAW reference
workflow; it must pass before this feature is marked scientifically validated.
