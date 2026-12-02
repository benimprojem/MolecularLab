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

The project manifest and ordered crystal-site table are implemented. The optional 3D widget is wired behind a lazy dependency; visual testing is still pending. The Jobs panel does not submit calculations.

### UI-02 — Structure workspace: ACTIVE

- [x] Define versioned project metadata and project-open contract (`.molecular-lab/project.json`)
- [x] Add a structure-selection/list panel
- [x] Add a project action to validate, copy and register crystal or molecular JSON files
- [x] Add a versioned JSON crystal structure serializer/reader in the core, preserving site order and fractional coordinates
- [x] Connect project structure selection to a read-only site table
- [ ] Adapt molecular geometry records (no backend-neutral molecular geometry class exists yet)
- [x] Select Fastmolwidget 1.5.1 (MIT) as the optional crystal/molecule renderer; its 3D OpenGL widget can accept ordered Cartesian atom records directly
- [x] Add a lazy UI adapter converting fractional crystal sites to Cartesian Å and cell vectors to (a,b,c,α,β,γ)
- [ ] Pass the Linux CI smoke test that creates a Qt/OpenGL context and captures a rendered frame (Windows/macOS manual smoke remains recommended)
- [ ] Add 3D atom rendering, selection and camera controls after renderer selection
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
