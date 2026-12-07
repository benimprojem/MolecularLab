<!-- Project: Molecular Lab | Version: 0.1 | Rev.: 17 | Status: QE BANDS, total DOS and atom/orbital PDOS execution --> 

# System Architecture

## Purpose
Define the boundaries and responsibilities of MolecularLab modules. This document distinguishes implemented software contracts from scientific calculations that still require external backends.

## High-level layers

1. **Presentation layer:** desktop UI, input validation feedback, result visualization.
2. **Application layer:** discovery-session orchestration, job scheduling, configuration.
3. **Domain layer:** chemical entities, structures, candidate records, material properties.
4. **Calculation layer:** backend adapters, execution settings, convergence and result normalization.
5. **Persistence layer:** local database, calculation metadata, cached structures, provenance.

## Planned package layout

- `molecular_lab/core/`: shared domain models, configuration, orchestration, and task lifecycle.
- `molecular_lab/chemistry/`: element definitions, formula parsing, charge, spin, and chemical constraints.
- `molecular_lab/structures/`: molecular graphs, conformers, 3D coordinates, and crystal structures.
- `molecular_lab/calculations/`: calculation interfaces and backend adapters.
- `molecular_lab/materials/`: phases, defects, optical, electrical, mechanical, and thermal properties.
- `molecular_lab/engines/`: forward/inverse discovery workflows and solver orchestration.
- `molecular_lab/database/`: local persistence, reference-molecule catalogue, external database adapters, and provenance.
- `ui/`: desktop application.
- `tests/`: unit, integration, and scientific validation tests.

## Domain and calculation contracts

The shared domain contract is specified in [DATA_MODEL.md](DATA_MODEL.md). Domain records remain independent of scientific backends. Adapters convert between Molecular Lab structures/settings and solver-specific inputs while preserving atom identity, units, conditions, and provenance.

The common solver orchestration contract is implemented in `molecular_lab/engines/calculation_protocol.py`. Backend-neutral periodic DFT inputs are modeled in `molecular_lab/calculations/dft_settings.py`. The optional `ase_bridge.py` converts supported ordered crystal records to ASE Atoms without making ASE a core dependency.

- `CalculationRequest` carries a request ID, physics domain, named method, scalar parameters, operating conditions, requested outputs, and optional structure reference.
- `SolverCapability` declares a solver's supported domains, methods, and optional dependencies.
- `SolverAvailability` distinguishes a declared adapter from an installed/usable backend.
- `CalculationResult` normalizes success/failure/unsupported/unavailable states and carries scalar outputs, frequency-dependent response datasets, spin-resolved band structures, and total/projected DOS records.
- `DFTCalculationSettings` records the task, exchange-correlation identifier, plane-wave cutoff with units, k-point mesh, spin/SOC flags, optional smearing, convergence criteria, pseudopotential references, conditions, and requested outputs.
- The optional ASE bridge preserves cell vectors, fractional positions, PBC flags, and site metadata. Partial occupancy and defect annotations are rejected until explicit ordered structures are materialized.
- The Quantum ESPRESSO adapter generates `pw.x`, `bands.x`, `dos.x`, and `projwfc.x` input decks. The common execution layer runs sequential QE BANDS, total-DOS and atom/orbital PDOS workflows. Collinear spin-polarized BANDS is supported in QE and GPAW; GPAW accepts explicit per-site initial magnetic moments. SOC/non-collinear spinors, fully relativistic projections and unsupported k-point conventions remain rejected.
- The GPAW adapter prepares ASE Atoms and GPAW calculator parameters for SCF/RELAX/VC-RELAX, and can instantiate a calculator or ASE optimization target. GPAW uses local PAW setups; QE-style pseudopotential file references are deliberately not consumed.
- The common explicit execution entry point is `execute_dft_calculation` in `molecular_lab/calculations/execution.py`. It dispatches to QE or GPAW for SCF and fixed-cell ionic RELAX. QE runs `pw.x` as a subprocess with a timeout and preflight checks for its executable and referenced UPF files. GPAW is invoked lazily through ASE's calculator API and uses ASE BFGS for ionic relaxation.
- Successful SCF results contain total energy in eV. Successful RELAX results additionally contain a new optimized `CrystalStructure` and per-site forces in eV/angstrom. The input structure remains unchanged. QE RELAX is accepted only when the geometry convergence marker, normal job completion, final energy, final coordinates, and all final atomic forces are present. GPAW RELAX is accepted only when ASE's optimizer reaches the explicit force threshold.
- RELAX requires 3D periodicity and an explicit force tolerance. SCF/RELAX/VC_RELAX and stress normalization are implemented on the current supported QE/GPAW subsets. GPAW BANDS/DOS and QE collinear spin-polarized BANDS are implemented. Fully relativistic j-resolved/spinor projections, automatic MPI launch, resource scheduling, running-process cancellation, and checkpoint/restart remain unsupported.
- The older `execute_quantum_espresso_scf` and `execute_gpaw_scf` functions remain as SCF-only compatibility wrappers. No job is launched during module import or input preparation.

## Periodic structure contract

Backend-independent crystal, site, and defect records are implemented in `molecular_lab/structures/crystal.py`. They preserve row-vector lattice geometry in angstrom, fractional atomic coordinates, per-site occupancy, per-axis periodic boundary conditions, optional magnetic/oxidation metadata, and explicit vacancy/substitution/interstitial/antisite annotations. These are structural records only: defect annotations do not build supercells or calculate formation energies. See [CRYSTAL_STRUCTURES.md](CRYSTAL_STRUCTURES.md).

## Electronic-structure result contract

The initial electronic-structure records live in `molecular_lab/materials/electronic_structure.py`. They retain k-point coordinates/weights, spin-resolved band energies, optional occupation arrays, Fermi level, direct and indirect band-edge estimates, and total/projected DOS grids. The band-gap helper reports metallic or undetermined states explicitly when occupations, Fermi-level information, or sampled edges do not support a gap estimate. It does not run DFT, interpolate bands, or establish experimental conductivity. See [ELECTRONIC_STRUCTURE.md](ELECTRONIC_STRUCTURE.md).

## Adapter boundary and execution rules

Each optional adapter imports its scientific dependencies lazily. The common solver protocol uses the Python standard library and does not require optional scientific software.

A backend exception is converted to an explicit failed calculation result at the adapter boundary. A result with a mismatched request ID or solver identity is rejected. Scientific outputs must include units, conditions, method/backend provenance, evidence category, limitations, and convergence information where relevant.

The DFT execution API is synchronous and deliberately limited. A persistent job queue, cancellation, progress reporting, resource scheduling, retry policy, MPI orchestration, checkpoint/restart, and distributed execution remain application-layer work and must not be simulated by this registry.

## Design requirements

- Keep calculation backends behind explicit interfaces.
- Store units and calculation conditions with every numerical property.
- Keep candidate generation separate from candidate validation and ranking.
- Make long-running calculations cancellable and report their status.
- Preserve provenance from input through final result.
- Check generated molecular candidates against local and optional external reference databases before presenting them as unregistered candidates.
- Do not silently substitute one computational method for another.
- Keep composition, structural identity, and calculation result as distinct records.
- Version persisted data schemas independently from application release versions.

## Open decisions

The desktop UI framework is selected: PySide6 / Qt, packaged independently under ui/. The optional Fastmolwidget renderer is used for read-only molecular/crystal 3D viewing. Persistence technology, production job scheduler, internal unit convention, and scientific validation policy remain open decisions.

## Implementation status

Implemented: backend-neutral DFT settings; optional ASE structure conversion; common QE/GPAW SCF, RELAX and VC_RELAX dispatch; QE BANDS, total DOS, atom/orbital PDOS and collinear spin BANDS/fat bands; GPAW BANDS, total DOS, atom/orbital PDOS and collinear spin channels; QE/GPAW molecular smoke references; full-zone mesh records, periodic trilinear interpolation, local effective-mass tensor and marching-tetrahedra Fermi-surface extraction; a Qt interactive Fermi-surface mesh viewer; bounded forward discovery; crystal/material records; and the current persistent desktop job/result workflow.

Not implemented or not production-validated: automatic pseudopotential/PAW setup acquisition and scientific suitability validation; solver-produced wavefunction-overlap acquisition and robust band tracking; SOC/non-collinear spinor and j-resolved projections; converged Fermi-surface topology (the real Al 8³–24³ series remains mesh-sensitive); GPU shader/buffer 3-D rendering; general crystal structure generation and stability assessment; GPAW running-job interruption, configurable resource budgets, checkpoint/restart and MPI/distributed execution; general response solvers; and experimental validation. QE process-tree cancellation and a conservative one-job cap are implemented; do not describe all cancellation as absent.


## Historical implementation checkpoints (Rev. 14–17)

The following dated revision notes are a changelog, not the current capability matrix. Where an older note says GPAW BANDS/DOS or QE collinear spin BANDS is unimplemented, that statement has been superseded by the current implementation-status section above.

## DFT execution and variable-cell relaxation (Rev. 14)

The common execution layer dispatches SCF, fixed-cell ionic RELAX and variable-cell VC_RELAX requests to Quantum ESPRESSO or GPAW. Structural optimization returns a new crystal structure rather than mutating the source model. Stress results use a shared GPa, tension-positive convention. VC_RELAX requires explicit force and stress tolerances; QE maps the stress threshold to its native pressure convergence input, while GPAW uses ASE FrechetCellFilter and performs an independent final stress-residual check. See [DFT Execution](DFT_EXECUTION.md) for supported behavior and limitations.


## Electronic band and DOS workflow preparation (Rev. 15)

The backend-neutral settings include structured reciprocal-space `BandPath` vertices and explicit DOS energy-window/sampling settings. QE BANDS, total DOS and atom/orbital PDOS are now executed through sequential workflows and normalized into shared result records. GPAW BANDS/DOS remains unimplemented. See [Quantum ESPRESSO](QUANTUM_ESPRESSO.md) and [Electronic Structure](ELECTRONIC_STRUCTURE.md).


## QE electronic post-processing execution (Rev. 16)

The common execution result now optionally carries BandStructureData, DensityOfStatesData and ProjectedDensityOfStatesData. The QE execution dispatcher supports sequential BANDS (pw.x SCF, pw.x bands path, bands.x, parse .gnu), total DOS (pw.x SCF, pw.x NSCF, dos.x, parse DOS table), and atom/orbital PDOS (pw.x SCF, pw.x NSCF, projwfc.x, parse atomic PDOS files). Each stage is gated on successful process completion; absent or malformed result files fail the workflow. QE band-path distance is explicitly marked as such rather than mislabeled as a 3D fractional k-vector. GPAW BANDS/DOS and spin-polarized BANDS are not yet supported. Tests mock external processes; no actual QE scientific calculation is implied.


## QE projected density of states (Rev. 17)

The common DFT result can now carry `ProjectedDensityOfStatesData` alongside total DOS. QE PDOS execution reuses the SCF and NSCF prerequisite stages and invokes `projwfc.x` when `DFTOutput.PROJECTED_DOS` is requested. The parser preserves atom index, element symbol, pseudopotential wavefunction index, angular momentum, spin channel, local orbital DOS, and each angular component.

The current parser supports collinear scalar-relativistic s/p/d/f output files. It retains QE's component ordering and maps the documented p and d components to p_z/p_x/p_y and d_z2/d_zx/d_zy/d_x2-y2/d_xy labels. It does not reinterpret projections as unique observables: they depend on the atomic wavefunctions in the selected pseudopotentials. Fully relativistic j-resolved, k-resolved and non-collinear PDOS formats are not parsed. Workflow tests mock QE executables; no physical calculation is claimed.


## Desktop UI boundary (UI-01)

The optional desktop application lives in ui/src/molecular_lab_ui/ and depends on PySide6. It is a presentation package, not a scientific-core dependency. It provides project-folder browsing, project metadata, a read-only molecular/crystal viewer and a presentation-only job table.

The UI must not perform chemistry/DFT calculations or launch solver processes from widget code. It should call explicit application-layer services; long-running work must run outside the Qt event loop. A future 3D viewer consumes existing structure records and must preserve atom/site ordering and units. UI-01 does not implement 3D rendering, editing, calculation setup, queue persistence or cancellation.


## UI-02 structure-data connection

The crystal and finite-molecule domain models have standard-library JSON
serialization in `molecular_lab/structures/io.py`, using the versioned
`molecular-lab-crystal/v1` and `molecular-lab-molecule/v1` formats. The UI
project contract uses `.molecular-lab/project.json`
(`molecular-lab-project/v1`) to list relative structure files. Paths are
resolved within the project root; traversal and missing files are rejected.
The viewer preserves atom/site ordering and displays a read-only table plus
optional 3D rendering. It does not edit structures or infer chemical bonds.


## Optional 3D structure renderer

The desktop UI optionally embeds Fastmolwidget (MIT; CI currently resolves
1.6.1) for 3D molecule and crystal display. It is loaded lazily and receives
atom records through a UI-only adapter. Crystal fractional coordinates are
converted to Cartesian angstrom coordinates and row lattice vectors to
conventional cell parameters; molecular Cartesian coordinates pass through
unchanged. Atom/site order and domain records are preserved. The optional
renderer requires Python 3.12+; core and table-only UI remain usable without it.
