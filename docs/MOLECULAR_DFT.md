# Molecular DFT and spectra

This document describes the current finite-molecule calculation path. Molecular
calculations are separate from periodic crystal workflows: structures carry an
explicit net charge and spin multiplicity, use a finite vacuum cell, and do not
infer a periodic k-point mesh.

## GPAW ground-state and relaxation

The initial adapter is in `molecular_lab/calculations/molecular_dft.py`.
It supports PBE/LCAO molecular energy and force evaluation and ASE BFGS
relaxation. SCF convergence and geometry convergence are reported separately.
The initial spin moment is only a starting guess; it is not a prediction of
local magnetic moments.

Real neutral-singlet H2 smoke reference (GPAW 26.11.0, PBE/LCAO-DZP,
5 Å vacuum):
- SCF converged in 7 iterations.
- BFGS converged in 4 steps.
- Total energy: -6.4767789234 eV.
- H-H distance: 0.77764271 Å.
- Maximum force: 0.00512841 eV/Å.
- Run: [47167643668](https://github.com/benimprojem/MolecularLab/actions/runs/47167643668).

These settings are a smoke reference, not a basis/vacuum convergence study.

## Molecular orbital data

The result model retains spin-channel Kohn-Sham eigenvalues and occupations.
When requested, selected GPAW pseudo-wavefunctions are exported as cube files.
The H2 reference exports occupied band 0 and unoccupied band 1 on 48×48×56
grids; the artifact is run [47171337731](https://github.com/benimprojem/MolecularLab/actions/runs/47171337731),
artifact 15757777611.

Cube files contain PAW pseudo-wavefunctions on the GPAW calculation grid. They
are not all-electron wavefunctions, and they do not by themselves provide
atom/orbital projections. Visualization and projection analysis are separate
follow-up work.

## Quantum ESPRESSO isolated molecules

`prepare_qe_molecular_input()` generates SCF/RELAX decks with a centered
cubic vacuum cell, Gamma-only sampling, Martyna-Tuckerman isolated-system
correction, fixed occupations, explicit charge and collinear spin
multiplicity. This input-preparation API does not itself execute QE.

A separate real QE 7.6 H2 PBE/USPP RELAX smoke workflow executes `pw.x` and
parses the final result. It uses the Debian SSSP 1.3.0 / PSlibrary 1.0.0 H
PBE USPP, 60/221 Ry cutoffs and 8 Å vacuum:
- SCF and BFGS converged.
- H-H distance: 0.75035031 Å.
- Total energy: -31.74501961 eV.
- Maximum force: 0.00020980 eV/Å.
- Run: [47171458132](https://github.com/benimprojem/MolecularLab/actions/runs/47171458132),
  artifact 15758936868.
- Pseudopotential SHA-256:
  `27f8a7e87851d59a2698237d6ab4578d62950640f4f175781b015a0ce731f962`.

The QE and GPAW total energies are not directly comparable because their
USPP/PAW energy references differ. The bond lengths are independent smoke
results, not yet a like-for-like convergence comparison. Charged and
open-shell QE molecules and cutoff/vacuum convergence remain open.

### Open-shell QE reference: triplet O2

A real Quantum ESPRESSO 7.6 PBE/PAW neutral triplet O2 relaxation passed on [run 47182688079](https://github.com/benimprojem/MolecularLab/actions/runs/47182688079), artifact 15765018001. The inspected manifest reports SCF and BFGS convergence, total energy -1129.8988285862 eV, O–O distance 1.2216164994 Å, maximum force 0.0023196493 eV/Å and total magnetization 2.00 μB. Settings: 60/240 Ry wavefunction/charge-density cutoffs, 8 Å vacuum and Gamma-only sampling with the isolated-system correction. The O PAW file is from Debian SSSP 1.3.0 PBE / PSlibrary 0.1, 930566 bytes, SHA-256 `7c4b6ed541f83d0afdf5c1d3a8c611340f073f3e2b11e95b7963bb2ee26929aa`; the workflow now verifies the checksum before running QE. This is a neutral open-shell smoke reference, not a charged-molecule, cutoff/vacuum-convergence or experimental validation.

## Vibrational modes and IR activity

`molecular_lab/calculations/vibrations.py` builds a Cartesian force Hessian
from central finite differences, transforms it to mass-weighted coordinates,
and reports real, zero and imaginary harmonic modes. An optional dipole
evaluator adds a central finite-difference dipole derivative for each mode.

The current IR activity is a relative quantity in
Debye²/(amu·Å²), not a calibrated absolute intensity in km/mol. Rigid-body
translations and rotations can be projected out in mass-weighted coordinates;
this is essential for a linear molecule such as H2. The corrected real GPAW
26.11.0 reference (run [47180667346](https://github.com/benimprojem/MolecularLab/actions/runs/47180667346),
artifact 15760534634) returns one H2 stretching mode at 4227.58385 cm⁻¹ and
relative dipole activity 2.44776×10⁻⁶ Debye²/(amu·Å²), near zero as expected
for homonuclear H2. This is a smoke result only; displacement, basis and
vacuum convergence are still required before quantitative interpretation.

## Optical absorption

The initial optical workflow uses GPAW linear-response TDDFT (Casida) for Na2.
It calculates excited-state response and a broadened photoabsorption spectrum;
it does not infer optical absorption from the ground-state Kohn-Sham gap.
The real GPAW 26.11.0 smoke workflow passed (run [47180667346](https://github.com/benimprojem/MolecularLab/actions/runs/47180667346),
artifact 15760534634). It produced a finite spectrum over 0–8 eV with 161
energy points, five data columns and maximum signal 3.4343908. This confirms
that the real TDDFT response pipeline produces spectrum data; ground-state
grid, vacuum, unoccupied states, response settings and broadening still need
convergence studies before the spectrum is treated as a material prediction.

## Scope boundary

The real H2 calculations validate only the neutral singlet smoke path. No
general claim is made for arbitrary molecules, charge states, multiplicities,
basis sets, pseudopotentials or experimental agreement. Open-shell/charged
cross-backend references, calibrated IR spectra, converged optical spectra,
and user-facing orbital/mode visualization remain follow-up work.


## Cross-backend H2 checkpoint (2026-12-03)

The existing real neutral-singlet H2 relaxations provide a first cross-backend diagnostic because both use PBE, start from the same 0.90 Å H-H geometry, and report converged geometries. They are not yet a controlled like-for-like benchmark:

| Quantity | GPAW 26.11 | QE 7.6 |
|---|---:|---:|
| Method | PBE/LCAO-DZP | PBE/plane-wave USPP |
| Vacuum padding | 5 Å | 8 Å |
| Cutoff | DZP basis | 60/221 Ry |
| Relaxed H-H distance | 0.77764271 Å | 0.75035031 Å |
| Maximum force | 0.00512841 eV/Å | 0.00020980 eV/Å |
| Total energy | -6.47677892 eV | -31.74501961 eV |

The relaxed bond lengths differ by 0.02729240 Å (about 3.64% relative to the QE value). This is a useful discrepancy to investigate, not evidence that either backend is wrong: the LCAO basis, vacuum, pseudopotential/setup and force thresholds differ. The absolute total energies must not be subtracted or ranked because GPAW PAW and QE USPP reference energies are different.

**Next controlled study:** independently converge GPAW basis/vacuum and QE wavefunction/charge-density cutoffs/vacuum; use the same fixed geometries for single-point energy/force curves; compare each backend's relative energy curve (subtract its own minimum), equilibrium bond length and force at common geometries. Only then classify the residual cross-backend difference. Do not call the present smoke pair a converged benchmark.


### QE H2 fixed-geometry cutoff/vacuum sensitivity (2026-12-03)

The real QE 7.6 series passed in [run 47197474975](https://github.com/benimprojem/MolecularLab/actions/runs/47197474975), artifact 15770974568. All five SCF calculations converged for neutral-singlet H2 at a fixed 0.74 Å bond length using the checksum-pinned SSSP 1.3.0 PBE H USPP.

| ecutwfc / ecutrho | Vacuum | Total energy |
|---:|---:|---:|
| 60 / 221 Ry | 8 Å | -31.743128414086 eV |
| 80 / 320 Ry | 8 Å | -31.743427603252 eV |
| 100 / 400 Ry | 8 Å | -31.743744343760 eV |
| 80 / 320 Ry | 10 Å | -31.743425018170 eV |
| 80 / 320 Ry | 12 Å | -31.743427603252 eV |

At 8 Å vacuum, adjacent cutoff changes are 0.299 and 0.317 meV. At 80/320 Ry, changing vacuum from 8→10 Å changes energy by 0.00259 meV; 10→12 Å changes it by another 0.00259 meV. Vacuum sensitivity is therefore negligible at this fixed geometry and setup, while the tested cutoff steps are both below 1 meV. This does not establish convergence of relaxed bond length, force, vibrational frequency or other molecules; it is a fixed-geometry H2 single-point diagnostic.
