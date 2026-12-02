# Molecular Lab Desktop UI Roadmap

**Framework:** PySide6 / Qt 6  
**Package:** optional, separately installed under ui/  
**Architecture rule:** widgets are presentation only; chemistry, structures, calculation orchestration and persistence remain in their own layers.

## Milestones

### UI-01 — Project workspace shell: DONE

- [x] Separate installable package and launch entry point
- [x] Open/close project folder and browse its files
- [x] Structure-view placeholder
- [x] Jobs panel placeholder
- [x] Static source compilation test without requiring Qt in the core test environment
- [x] CI: run 46845008494 — 423 passed, 1 skipped with RDKit; 418 passed, 6 skipped without RDKit

The shell is not a production project manager. The viewer does not render structures and the Jobs panel does not submit calculations.

### UI-02 — Structure workspace: NEXT

- [ ] Define project metadata and project-open contract
- [ ] Add a structure-selection/list panel
- [ ] Adapt existing molecule and crystal records without copying or reordering atom/site identity
- [ ] Integrate a 3D renderer after evaluating compatibility and licensing
- [ ] Add selection, camera controls and read-only inspection first
- [ ] Keep structure editing as a separate, validated operation

### UI-03 — Calculation setup

- [ ] Forms for supported SCF, RELAX, VC_RELAX, BANDS, DOS and PDOS settings
- [ ] Reuse shared settings validation; do not duplicate scientific rules in widgets
- [ ] Show backend availability and required external executables
- [ ] Preview input files and working-directory choices before submission

### UI-04 — Job manager

- [ ] Define persistent job records and explicit lifecycle states
- [ ] Execute work outside the Qt event loop
- [ ] Display progress, logs, working directory and provenance
- [ ] Add cancellation only when the execution layer supports safe cancellation
- [ ] Add resource scheduling/restart separately; do not simulate unsupported behavior

### UI-05 — Results workspace

- [ ] Display band structure, DOS, PDOS and fat-band results
- [ ] Reuse the existing fat-band plot-data and SVG renderer
- [ ] Add synchronized selection and material/result comparison
- [ ] Preserve units, method, backend, conditions and evidence limitations

### UI-06 — Material discovery

- [ ] Formula and element filters
- [ ] Property/target constraints
- [ ] Candidate list and details
- [ ] Clearly distinguish generated, calculated, literature and experimentally validated evidence

## Implementation guardrails

- The core package must remain importable without PySide6.
- UI code must not directly launch QE/GPAW subprocesses.
- Long-running work must not block the GUI event loop.
- No numerical result may be presented without units and provenance.
- A placeholder or mocked result must never be shown as a completed scientific calculation.
