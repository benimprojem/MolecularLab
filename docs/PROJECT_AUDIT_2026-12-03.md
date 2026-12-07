# Molecular Lab — Project-wide Audit (2026-12-07)

## 1. Executive summary

The repository has a substantial working prototype across chemistry, crystal/material records, periodic DFT execution, electronic-structure post-processing, molecular smoke calculations, and a PySide6 desktop workspace. It is **not yet a production-grade discovery or simulation platform**. The strongest evidence is concentrated in a narrow set of real references (silicon, alpha-Fe, H2, O2, and Na2); most other chemistry/material combinations are covered by contracts and synthetic tests rather than real solver validation.

Repository inventory at audit time:
- 230 tracked files in the recursive Git tree (current `main` tree; 2026-12-07).
- 65 Python test modules plus the test README (66 files under `tests/`).
- 16 Python example scripts plus UI example/demo assets.
- 9 GitHub Actions workflow files.
- 32 Markdown documentation files under `docs/` plus the separate UI roadmap.
- Core package has no mandatory runtime dependencies; RDKit, ASE, QE, GPAW, PAW setups and PySide6 are optional workflow dependencies.

Latest verification observed during the audit:
- Python + RDKit: **586 passed, 7 skipped** — run [47780672651](https://github.com/benimprojem/MolecularLab/actions/runs/47780672651).
- Python without RDKit: **572 passed, 13 skipped** — same run.
- Qt/OpenGL smoke: the 2026-12-07 run [47780651136](https://github.com/benimprojem/MolecularLab/actions/runs/47780651136) is in progress at this audit update; previous completed smoke [47777925190](https://github.com/benimprojem/MolecularLab/actions/runs/47777925190) passed.
- The checksum-pinned QE workflow rerun passed: [47184981797](https://github.com/benimprojem/MolecularLab/actions/runs/47184981797).\n- P0 CI/package validation passed on [47189674185](https://github.com/benimprojem/MolecularLab/actions/runs/47189674185): core wheel build/install and bundled-data checks, optional UI wheel build, and both RDKit test variants.
- Real QE triplet O2 result is independently inspected and passed: [run 47182688079](https://github.com/benimprojem/MolecularLab/actions/runs/47182688079), artifact 15765018001.

## 2. Capability inventory

| Area | Implemented state | Evidence / boundary |
|---|---|---|
| Element identity and formula parsing | Implemented foundation | 118 elements; formula parser and tests |
| Element research facets | Implemented baseline | Five independent evidence facets for all 118; unknown is not negative |
| Composition search | Bounded prototype | Deterministic/lazy enumeration and advisory chemistry diagnostics |
| Molecular graph generation | Restricted prototype | Neutral H/C/N/O/F/Cl; bounded acyclic, unicyclic and registered fused-benzenoid templates; not general chemistry |
| Molecular reference lookup | Small offline seed | Five PubChem-derived molecules; formula match is not exact identity |
| Molecular 3-D conformers | Optional feature | RDKit ETKDGv3 and classical force fields; not quantum geometry optimization |
| Crystal/material records | Implemented foundation | Cells, sites, provenance, defects; diagonal supercells and explicit point-defect materialization |
| Materials library | Initial offline baseline | 14 material records, 21-file manifest, source/license/checksum validation, project overlays |
| Forward discovery | Integrated bounded pipeline | Composition → diagnostics → molecule reference lookup → restricted graph proposals; no geometry/energy/stability |
| Inverse discovery | Not implemented | Requirements and candidate dimensions documented only |
| QE periodic DFT | Working prototype | SCF, RELAX/VC_RELAX, BANDS, total DOS, atom/orbital PDOS, collinear fat bands |
| GPAW periodic DFT | Working prototype | SCF, RELAX/VC_RELAX, BANDS, total DOS and atom/orbital PDOS; real silicon references |
| Spin-polarized electronic structure | Partial implementation | QE collinear spin BANDS/fat bands; GPAW alpha-Fe spin BANDS; SOC/spinors not supported |
| Mesh/effective-mass/Fermi analysis | Analysis baseline | 3-D mesh contract, periodic interpolation, local effective-mass tensor and marching-tetrahedra Fermi surface; mostly synthetic/bounded validation |
| Band continuity | Experimental | Advisory character tracking; real QE overlap route failed on smoke case and remains disabled |
| Molecular quantum chemistry | Initial real references | GPAW neutral H2; QE neutral H2 and triplet O2 |
| Molecular orbitals | Data export only | GPAW pseudo-wavefunction cubes; no orbital projections or UI visualization |
| Vibrations / IR | Initial baseline | Harmonic finite-difference modes; H2 real smoke; activity is relative, not calibrated km/mol |
| Optical response | Initial baseline | GPAW Casida TDDFT Na2 real smoke spectrum; no convergence study |
| Magnetic/electrical/optical response | Data contracts only beyond examples | Response schemas exist; general backend-connected property engines are not implemented |
| Defects | Structural baseline | Vacancy/substitution/antisite/interstitial materialization; no formation energies or defect relaxation workflow |
| Metamaterials | Domain/design model | No coupled electromagnetic/multiphysics solver |
| Job management | Partial execution controls | Persistent queue, job records, thread-pool worker, artifact persistence, queued cancellation, running QE process-tree cancellation; GPAW mid-run stop and recovery remain open |
| Production execution | Not implemented | No running-process cancellation, resource scheduler, restart/checkpoint, MPI orchestration or distributed execution |
| Desktop UI | Useful prototype | Project/structure, setup, jobs, results and material discovery surfaces; some workflows remain read-only or partial |
| Large systems | Roadmap only | Fragment/macromolecule/polymer/biomolecule workflows are not implemented |
| Experimental validation | Not performed | No measured-property validation claims |

## 3. Real-solver evidence and its limits

### Fermi-surface mesh update (2026-12-07)

The corrected GPAW fcc-Al 20³/24³ workflow [47777569048](https://github.com/benimprojem/MolecularLab/actions/runs/47777569048) completed successfully and both artifacts were inspected. 20³→24³ changes total energy by 1.008 meV/cell, EF by −40.526 meV, band-2 surface area by +1.2%, and band-3 area by +7.6%. The band-3 sheet remains mesh-sensitive; this is not a converged Fermi surface. Real triangle JSON was produced, but UI tests use synthetic mesh data; real-artifact visual inspection remains open. See `docs/ELECTRONIC_STRUCTURE.md`.

### Periodic references
- QE 7.6 silicon SCF → BANDS → `bands.x` → `projwfc.x` → fat-band path is real-solver validated. A separate collinear spin-resolved QE silicon path is also validated.
- GPAW 26.11.0 silicon SCF, BANDS, total DOS, atom/orbital PDOS and 4×4×4 full-zone mesh references are validated.
- GPAW alpha-Fe bcc seeded ferromagnetic BANDS passed; this is a seeded smoke calculation, not proof of the magnetic ground state.
- QE/GPAW silicon cutoff and k-mesh series reach the recorded adjacent-step energy threshold for the tested fixed 5.431 Å cell. This does not establish equilibrium lattice parameter or universal convergence presets.

### Molecular and response references
- GPAW H2 neutral-singlet PBE/LCAO-DZP relaxation and pseudo-wavefunction cube export passed.
- QE 7.6 H2 neutral-singlet PBE/USPP relaxation passed.
- QE 7.6 O2 neutral-triplet PBE/PAW relaxation passed: O–O 1.22161650 Å, moment 2.00 μB, maximum force 0.00231965 eV/Å.
- GPAW H2 harmonic vibration returns one projected stretch mode; its IR activity is relative only.
- GPAW Na2 Casida TDDFT produces a finite real spectrum; excitation/grid/vacuum/unoccupied-state/broadening convergence is outstanding.

These are reproducible smoke references, not broad validation across materials, charge states, pseudopotentials, basis sets or experimental observations. QE and GPAW absolute total energies must not be compared directly across unlike PAW/USPP reference energies.

## 4. High-priority documentation and consistency defects

1. `docs/PROJECT_STATUS.md` contains an accurate current hand-off at the top, but its historical §2 “Overall status” matrix and accumulated checkpoints still include stale/contradictory statements. Refresh a single authoritative matrix and label old records historical.
2. `README.md` capability summary is substantially refreshed, but its audit link still points to the 2026-12-03 filename/date; update it to the current audit file.
3. `docs/ARCHITECTURE.md` implementation-status paragraphs still list several now-implemented capabilities as unsupported.
4. `ui/ROADMAP.md` has stale 2026-12-03 verification counts and old UI-04/UI-05/UI-06 checklists. It still marks candidate preview/recipe hand-off incomplete although Material Discovery now safely imports a selected structure into Calculation Setup; update that status and distinguish remaining external-source adapters.
5. `docs/DISCOVERY_ENGINE.md` ends with “Execution verification remains pending” despite its detailed implemented forward-discovery description and test suite.
6. `docs/PROJECT_STATUS.md` contains accumulated historical hand-offs, duplicated checkpoints and a few literal escaped newline sequences. Preserve historical evidence, but establish one current status matrix and link historical sections rather than treating every old statement as current.
7. GitHub Actions Node.js runtime warnings and action-version compatibility should be rechecked against the current workflow runs; previous runtime upgrades are recorded as complete, so do not assume this issue remains without fresh warning evidence.

These inconsistencies are the first cleanup task because they make it difficult to know what is actually supported and risk repeating completed work.

## 5. Priority roadmap

**Update 2026-12-07:** Material Discovery candidate-to-structure/recipe inspection and safe Calculation Setup hand-off are implemented; QE process-tree cancellation is implemented; real Al mesh JSON exports are verified. GPAW interruption/recovery, resource budgets, actual mesh convergence, real-mesh UI visual inspection, band overlap acquisition, response solver integration, and broader cross-material validation remain open.

### P0 — Make the current state trustworthy
- Reconcile the status matrix in `PROJECT_STATUS.md` with the actual APIs, tests and real solver references.
- Refresh README capability/status text and link this audit.
- Reconcile `ARCHITECTURE.md`, `DISCOVERY_ENGINE.md` and `ui/ROADMAP.md` with the implemented state; remove contradictory “pending/not implemented” statements.
- Preserve historical run records but clearly label them historical.
- Confirm the checksum-pinned QE rerun [47184981797](https://github.com/benimprojem/MolecularLab/actions/runs/47184981797).
- Update deprecated GitHub Actions versions and add a clean package-build/install smoke test for core and optional UI packages.

### P1 — Complete user-facing end-to-end workflows
- Finish Material Discovery UI: candidate-to-structure preview, recipe inspection and safe calculation hand-off. Bundled catalog/default loading and filters are already implemented; do not redo them.
- [partial] QE running-process cancellation and process-tree cleanup are implemented; one-job cap is active. GPAW mid-run interruption, configurable CPU/memory budgets, crash recovery and restart semantics remain open.
- Add cross-backend molecular comparisons using matched molecule, functional, pseudopotential/basis quality and converged geometry; include charged references after neutral/open-shell baseline.
- Add molecule-specific cutoff, vacuum, basis and finite-difference displacement convergence studies.
- Add orbital, vibrational-mode and optical-spectrum visualization in Results.
- [partial] Real PBE/GPAW fcc-Al full-zone mesh and non-empty marching-tetrahedra surfaces passed; 8³→24³ mesh series shows oscillation and is not converged. The 20³/24³ JSON artifacts were generated/inspected; overlap band tracking and real-artifact UI visual inspection remain open. The current UI is a Qt interactive mesh viewer, not GPU-shader rendering.

### P2 — Scientific capability expansion
- Solver-produced wavefunction-overlap acquisition and robust band tracking across crossings/degeneracies.
- Fully relativistic/non-collinear spinor projections and j-resolved data/visualization.
- Calibrated IR intensities and broadened IR spectra; converged optical spectra.
- Connect response schemas to real optical, magnetic and electrical/transport solvers with explicit units, conditions and validation.
- Defect relaxation, defect formation energies, arbitrary supercell matrices, defect enumeration and symmetry re-determination.
- Expand cross-material/cross-backend benchmark matrix beyond silicon and seeded alpha-Fe.

### P3 — Broader discovery and scale
- General molecular graph chemistry: charge, radicals, heteroaromatics, coordination and broader element coverage.
- Integrate generated molecular graphs with conformers, geometry optimization, energy ranking and stability evidence.
- Crystal prototype generation and structure prediction beyond the small bundled catalogue.
- Inverse discovery from target properties and constrained multi-objective candidate ranking.
- Hierarchical fragment workflows for macromolecules, polymers, biomolecules and supramolecular assemblies.
- Metamaterial geometry optimization and coupled electromagnetic/multiphysics calculations.

## 6. Recommended execution order

1. [partial] P0 CI/package hygiene is verified, but cross-document status consistency still needs cleanup; update README, architecture and UI roadmap and maintain one current status matrix.
2. [partial] P1 UI/job reliability: Material Discovery hand-off, QE process-tree cancellation and one-job cap are in; GPAW interruption, configurable budgets and recovery remain.
3. P1 scientific convergence and cross-backend molecular validation.
4. [partial] P1 metallic Fermi-surface real reference and triangle JSON export passed; 20³/24³ comparison did not converge. Continue integration/smearing/mesh studies and inspect the real mesh in the viewer.
5. P2 solver integrations (overlap/spinor/response/defects) one independently validated capability at a time.
6. P3 general discovery and large-system architecture only after the underlying molecular/crystal workflows are dependable.

## 7. Explicit non-goals for the current baseline

Do not reopen or rebuild already completed MATLIB-00..08 baseline, QE/GPAW silicon smoke paths, collinear QE fat-band pipeline, GPAW silicon DOS/BANDS/PDOS, basic Qt project/structure/results workspace, H2/O2 smoke references, or the H2/Na2 vibration/optical smoke examples. Improve them only when a specific defect, convergence requirement or user-facing integration is identified.

Do not label deferred capabilities as complete. In particular, “Fermi-surface extraction API exists” is not the same as “validated material Fermi surface”; “response dataset exists” is not the same as “response solver exists”; and “molecular geometry/conformer generation exists” is not the same as general quantum-chemical structure optimization.
