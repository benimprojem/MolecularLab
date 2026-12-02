# Molecular Lab Desktop UI Roadmap

**Framework:** PySide6 / Qt 6  
**Package:** optional, separately installed under `ui/`  
**Architecture:** presentation widgets call application/domain APIs; no chemistry or solver process logic belongs in widget code.

## UI-01 — Project workspace shell: DONE

- [x] Optional UI package and launch entry point
- [x] Project folder browsing and Jobs dock placeholder
- [x] Core remains importable without PySide6
- [x] Static UI source checks in core CI

## UI-02 — Read-only molecular and crystal structure workspace: DONE

- [x] Versioned project metadata: `.molecular-lab/project.json`
- [x] Project action to validate, copy and register supported structure JSON
- [x] Crystal domain record JSON: `molecular-lab-crystal/v1`
- [x] Finite molecule atom/bond/structure records and JSON: `molecular-lab-molecule/v1`
- [x] Ordered atom/site table with units and identity preserved
- [x] Optional Fastmolwidget 3D renderer; crystal cell and fractional-to-Cartesian adapter
- [x] Atom click selects the corresponding table row
- [x] Linux CI Qt/OpenGL smoke test loads crystal and molecule records and captures a frame

CI:
- Core tests, run 46899962572: 438 passed, 2 skipped with RDKit; 433 passed, 7 skipped without RDKit
- Qt/OpenGL smoke, run 46899962694: passed under Xvfb + Mesa software OpenGL

**Scope:** read-only viewing only. Structure editing, cell editing, bond inference and geometry optimization are not part of UI-02. Windows/macOS manual visual smoke is recommended.

## UI-03 — Calculation setup: DONE (settings + basic preflight)

- [x] Add a Calculation Setup dock with backend/task selection and fields bound to the existing DFT settings model
- [x] Build SCF/RELAX/VC_RELAX/BANDS/DOS settings objects; QE exposes PDOS as an optional DOS output
- [x] Show installed executable/package status separately from declared backend capability
- [x] Validate k-mesh and QE pseudopotential element coverage using the domain settings API
- [x] Add QE input-deck and GPAW parameter previews using existing preparation adapters; no solver is launched
- [x] Basic preflight checks working directory/parent writability, required QE executables, and referenced pseudopotential file presence (does not inspect UPF contents or PAW setup data)
- [x] Bind controls to existing `DFTCalculationSettings`, `BandPath` and `DOSSettings` domain records
- [x] Reuse structure-aware and backend-specific validation from the domain/input adapters; do not duplicate it in Qt forms
- [x] Show declared solver capability separately from actual backend/package availability
- [x] Preview generated backend input decks/parameters through existing adapters
- [x] Add read-only working-directory and required-file presence preview before submission (does not create directories or certify file contents)
- [x] Keep setup submission as queue-only; launch only through explicit Jobs-panel action

## UI-04 — Job manager: ACTIVE

- [x] Define persistent job records and explicit lifecycle states (CREATED → QUEUED → PREPARING → RUNNING → terminal)
- [x] Persist job metadata to `.molecular-lab/jobs.json` with atomic replacement
- [x] Load persisted records into the Jobs panel and add a refresh action
- [x] Create a job from a validated settings snapshot and queue it (UI-04B; queue record only)
- [x] Execute one selected job in a Qt thread-pool worker, outside the event loop
- [x] Persist execution log and summary; show stage and log path in job record
- [x] Add safe cancellation for queued jobs before any solver process starts; running-job cancellation remains disabled until each backend exposes safe process/cooperative cancellation
- [ ] Add resource scheduling/restart separately; do not simulate unsupported behavior

**UI-04C (2026-12-02):** Added an explicit Run Selected Job action and a Qt thread-pool worker for SCF/RELAX/VC_RELAX. Queueing does not execute; the worker calls the existing `execute_dft_calculation` API. Mocked tests do not invoke QE/GPAW. BANDS/DOS and cancellation remain unsupported. CI passed for commit `af91fc7` (core and desktop smoke).

**UI-04D (2026-12-02):** The execution summary now stores results with units and settings/input provenance. If a backend returns an optimized crystal, it is saved as `optimized_structure.json` and listed in the job outputs. Mocked tests cover these artifacts; Python tests and desktop UI smoke passed on commit `80bb4bd8`.

## UI-05 — Results workspace: ACTIVE

**UI-05A (2026-12-02):** Added a read-only Results dock, linked to the selected job through **Show Results**. It loads the versioned `execution-summary.json`, displays energy/force/stress units, backend/version, convergence, settings and input provenance, optimized-structure reference, and evidence limitations. Unknown summary formats and missing artifacts are reported instead of guessed. Tests use a synthetic summary only.

- [x] Read persisted execution summaries and preserve units/provenance
- [x] Link job selection to the Results dock
- [x] Add versioned JSON persistence/readback for band structure, DOS, PDOS and fat-band domain records (UI-05B data layer)
- [x] Add dependency-free SVG rendering for band structure, total DOS and atom/wavefunction PDOS
- [x] Connect persisted band/DOS/PDOS artifacts to the Results UI Plot tab
- [x] Integrate existing fat-band plot-data + SVG renderer using explicitly persisted BandPath + lattice context
- [x] Synchronize selected job with the Results panel; add multi-job persisted-result comparison with energy deltas only when recorded backend/task/structure/method/settings match

## UI-06 — Material discovery: ACTIVE (UI-06A local catalog MVP implemented)

- [x] Formula and element filters
- [x] Numeric property range constraint with exact-unit matching (first UI increment supports one active property constraint)
- [x] Candidate list and provenance/details view
- [x] Clearly distinguish generated, calculated, literature and experimentally validated evidence
- [ ] UI-06B: add maintained external material-source adapters/search, with source licensing, caching and API-key policy decided before integration

## Guardrails

- Core modules do not import PySide6.
- Widgets do not launch QE/GPAW directly.
- Long-running work never blocks the Qt event loop.
- Numerical results require units, method, provenance and convergence status.
- Placeholder/mock output must never be represented as a completed scientific calculation.

**UI-05B (2026-12-02): DONE.** Added `molecular_lab.calculations.result_artifacts` with the versioned `molecular-lab-electronic-structure/v1` JSON format. Supports band structures, DOS, PDOS and fat-band datasets using an explicit type whitelist, domain-record reconstruction/validation, strict JSON (no NaN/Infinity), provenance metadata, and atomic file replacement. Round-trip tests use synthetic data. Python tests and Qt/OpenGL smoke passed on commit `557a6052` (runs [46935518521](https://github.com/benimprojem/MolecularLab/actions/runs/46935518521), [46935518558](https://github.com/benimprojem/MolecularLab/actions/runs/46935518558)). No solver output was generated.

**UI-05C (2026-12-02):** Added `molecular_lab.calculations.electronic_structure_svg` with SVG renderers for band structures, DOS and atom/wavefunction-resolved PDOS. The Results panel now discovers supported versioned artifacts in job output files and renders them in its Plot tab. It keeps energy/DOS units explicit, displays the Fermi reference when supplied, and does not normalize or alter source data. Synthetic SVG and panel integration tests are included. Fat-band plotting remains open because it requires explicit path + lattice context.


**UI-05D (2026-12-02):** The persisted-job worker now accepts QE BANDS and DOS tasks (GPAW BANDS/DOS remain explicitly unsupported), writes returned band/DOS/PDOS/fat-band domain records as versioned electronic-structure artifacts, and records artifact references in the execution summary. Fat-band artifacts carry the exact BandPath and input lattice provenance; the Results Plot tab uses that context to render fat bands and refuses to infer missing context. Worker capability regression coverage was updated. Real solver validation subsequently passed for QE 7.6 (SCF → BANDS → bands.x → projwfc.x → fat-band SVG) and GPAW 26.11 (PBE silicon SCF). The fixed-cell silicon cutoff and k-mesh series also reached the 1 meV/atom adjacent-step target; lattice relaxation and material/property-specific scientific checks remain open. See `docs/PROJECT_STATUS.md` section 14 and `docs/QE_REFERENCE_VALIDATION.md`.


**UI-03/04/05 completion update (2026-12-03):** Completed the remaining user-facing checklist items: UI-03 now previews the working directory and required QE pseudopotential file presence without creating anything; UI-04 supports cancelling a queued job before execution (running QE/GPAW cancellation is intentionally not exposed until safe interruption is implemented); UI-05 follows job selection into Results and compares selected persisted summaries, suppressing energy deltas when recorded computational setups differ. Added regression tests for preview, queued cancellation and compatible result comparison. Resource scheduling/restart remains explicitly deferred rather than simulated.


## UI-06 — Material discovery: STARTED

**UI-06A (2026-12-03):** Implemented `molecular_lab/materials/catalog.py` with versioned `molecular-lab-material-catalog/v1` records, property units, source/method and evidence categories; added the Material Discovery dock with catalog import, formula/required-element filters, optional numeric property bounds, candidate list and provenance detail view. Project catalog path is `.molecular-lab/materials.json`. Missing properties remain unknown; no external source or scientific value is invented. Schema documented in `docs/MATERIAL_CATALOG_FORMAT.md`. UI-06A code is in place. Python tests passed on commit `f5769430` (run [46994807348](https://github.com/benimprojem/MolecularLab/actions/runs/46994807348)); desktop Qt/OpenGL smoke passed on the same commit (run [46994807272](https://github.com/benimprojem/MolecularLab/actions/runs/46994807272)). Catalog-specific regression coverage will be added in the agreed collective test pass.


**UI-03/04/05 CI closure:** Python tests passed after the queued-cancel assertion fix (run [46994511119](https://github.com/benimprojem/MolecularLab/actions/runs/46994511119)); Qt/OpenGL desktop smoke passed (run [46994511195](https://github.com/benimprojem/MolecularLab/actions/runs/46994511195)). The first failing smoke run was a test-string mismatch, not a cancellation-state defect; the assertion was corrected and rerun successfully.
