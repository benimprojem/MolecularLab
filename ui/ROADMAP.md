# Molecular Lab Desktop UI Roadmap

**Framework:** PySide6 / Qt 6  
**Package:** optional, separately installed under `ui/`  
**Architecture:** presentation widgets call application/domain APIs; no chemistry or solver process logic belongs in widget code.

## Current verified checkpoint (2026-12-03)

- Python + RDKit: **586 passed, 7 skipped** — [CI run 47780672651](https://github.com/benimprojem/MolecularLab/actions/runs/47780672651)
- Python without RDKit: **572 passed, 13 skipped** (same matrix run)
- Qt/OpenGL desktop smoke: **27 passed** — [CI run 47780651136](https://github.com/benimprojem/MolecularLab/actions/runs/47780651136)
- New material-catalog regression coverage is included in commit `1574e95237da1a06d835797681bf6ddd104026fe`.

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

**Scope:** read-only viewing only. Structure editing, cell editing, bond inference and geometry optimization are not part of UI-02. Windows/macOS manual visual smoke is recommended.

## UI-03 — Calculation setup: DONE (settings + basic preflight)

- [x] Backend/task selection and settings bound to existing DFT settings model
- [x] SCF/RELAX/VC_RELAX/BANDS/DOS settings; QE exposes PDOS as optional DOS output
- [x] Installed executable/package status separate from declared backend capability
- [x] k-mesh and QE pseudopotential element coverage validation
- [x] QE input-deck and GPAW parameter previews; no solver launch
- [x] Basic preflight: working directory/parent writability, QE executable and referenced UPF presence
- [x] Bind controls to `DFTCalculationSettings`, `BandPath`, `DOSSettings`
- [x] Read-only working-directory and required-file presence preview
- [x] Queue-only submission; execution requires explicit Jobs-panel action

**Limitations:** UPF contents and GPAW PAW setup data are not inspected; preflight does not certify scientific suitability.

## UI-04 — Job manager: ACTIVE (safe execution baseline complete)

- [x] Persistent job records and explicit lifecycle states
- [x] Atomic persistence to `.molecular-lab/jobs.json`
- [x] Load/refresh persisted records
- [x] Queue validated settings snapshots
- [x] Run selected job in Qt thread-pool worker outside event loop
- [x] Persist execution log, summary and output artifacts
- [x] Safe cancellation while queued, before solver launch
- [x] QE running-process cancellation with process-tree cleanup; cancellation state/log persists
- [x] Conservative one-active-DFT-job cap
- [ ] GPAW mid-run interruption, configurable CPU/memory budgets, checkpoint/restart and crash recovery; do not simulate unsupported behavior

QE and GPAW SCF/RELAX/VC_RELAX, BANDS and DOS are supported in the execution layer; QE collinear spin BANDS/fat bands and GPAW spin channels are implemented. The UI worker exposes the supported task subset but remains synchronous within one worker. GPAW interruption and recovery are future items.

## UI-05 — Results workspace: DONE (current scope)

- [x] Read persisted execution summaries and preserve units/provenance
- [x] Link job selection to Results
- [x] Versioned persistence/readback for band structure, DOS, PDOS and fat-band records
- [x] SVG renderers for bands, DOS and PDOS
- [x] Results Plot tab discovers persisted artifacts
- [x] Fermi Surface tab loads the versioned triangle-mesh JSON and supports rotate/zoom/reset; synthetic Qt tests pass
- [x] Fat-band plotting requires explicit BandPath + lattice context
- [x] Multi-job persisted-result comparison; energy deltas only for matching recorded setups

**Scientific validation:** QE 7.6 SCF → BANDS → bands.x → projwfc.x → fat-band SVG and GPAW 26.11 PBE silicon references passed. A real GPAW Al Fermi-mesh series through 24³ generated triangle JSON but remains mesh-sensitive (20³→24³ EF −40.5 meV, band-3 area +7.6%); it is not converged. The viewer tests use synthetic meshes; real-artifact visual inspection remains open. See `docs/ELECTRONIC_STRUCTURE.md`.

## UI-06 — Material discovery: ACTIVE

- [x] Local versioned candidate catalog model
- [x] Formula/element filters and one active numeric property range with exact-unit matching
- [x] Candidate list and provenance/evidence detail view
- [x] Catalog-specific regression tests
- [x] Load bundled offline materials library by default
- [x] Search local element/material/structure records and project overlays
- [x] Preview selected candidate structure and inspect its verified calculation recipe
- [x] Import selected structure into active project/Calculation Setup without auto-queue; repeated hand-off is idempotent
- [ ] Optional external source adapters after offline data and licensing policy are complete

The bundled offline catalog is loaded by default and project catalogs are merged as non-destructive overlays. Candidate preview/recipe inspection and safe calculation hand-off are implemented at prototype scope; external live-source adapters remain deferred.

## Materials library implementation plan

A separate ordered plan has been created: [`docs/MATERIALS_LIBRARY_PLAN.md`](../docs/MATERIALS_LIBRARY_PLAN.md).

**MATLIB-00 — Inventory and completeness rules: DONE (2026-12-03):**
- [x] Audit existing element data, examples/structures and current catalog; see `docs/MATERIALS_LIBRARY_INVENTORY.md`
- [x] Define scope, stable IDs, schemas, units, evidence, licensing and manifest/checksum rules in `docs/MATERIALS_LIBRARY_PLAN.md`
- [x] Preserve current examples and folders; synthetic demo structure remains a UI fixture

**MATLIB-01 — Complete periodic reference and overlapping research facets:**
- [x] Preserve all 118 elements in the periodic reference; no element is removed from research availability
- [x] Add overlapping molecular-bonding, crystal/solid-structure, combined and all-element starting sets (curated convenience sets, not exclusive capability labels)
- [x] Add API and regression tests for complete coverage, overlap, valid symbols and unknown-set handling
- [x] Implement independent, non-exclusive facet data/API for all 118 elements (molecular bonding, elemental phase, compound crystal roles, coordination/complex chemistry, special conditions); unknown is not negative and all non-unknown claims require source-backed evidence
- [x] Add a periodic-element research browser with facet/status filters; the selector always retains all 118 elements and unknown elements remain visible/selectable
- [x] Seed an initial source-backed evidence set across 12 molecularly represented elements; keep all unreviewed facets explicitly unknown. Further evidence expansion is iterative data curation, not a selector/eligibility gate.

**MATLIB-02 — Elemental structures and complete silicon example:**
- [x] Bundle the initial eight COD/CC0 elemental structures (Fe, Al, Cu, Mg, Zn, Au, Ag, diamond C) with source attribution; add further phases only when separately reviewed
- [x] Make the QE silicon reference input self-contained offline: shared Si-I structure, bundled PBE USPP, GPL license text, third-party notice, checksum-pinned manifest and calculation recipe/artifact expectations (real QE 7.6 run passed)
- [x] Validate structure and QE calculation preparation offline in CI; GPAW PAW setup remains environment-provided and is not yet bundled

**MATLIB-03 — Initial compound/mineral library:**
- [x] Add an initial source-backed set: halite (NaCl), periclase (MgO), sphalerite (ZnS), GaAs zinc blende and rutile (TiO2)
- [x] Include formula, elements, class, phase/polymorph, structure type, space group, conditions, tags, unit-bearing properties, evidence/source and license

**MATLIB-04 — Offline package/index:**
- [x] One 21-record manifest with file SHA-256, size, source, license and validation status
- [x] Local lookup/validation APIs and project-local user overlay
- [x] No network dependency for the bundled baseline

**MATLIB-05 — Discovery integration:**
- [x] Load bundled 14-record library by default
- [x] Filter by formula/elements/material class/phase/tags/property/evidence/structure availability
- [x] Display missing data, sources and redistribution/license limitations explicitly

**MATLIB-06 — Calculation-ready references:**
- [x] Add verified QE 7.6 and GPAW 26.11.0 silicon smoke recipes with pseudopotential/PAW provenance
- [x] Keep verified recipes separate from suggestions; QE UPF is bundled, GPAW PAW setups are an explicit external runtime dependency

**MATLIB-07 — Completeness/maintenance:**
- [x] CI verifies manifest schema, file presence, SHA-256, size, source/license metadata and structure validity
- [x] Offline-loading, catalog overlay and silicon QE/GPAW recipe tests
- [x] Versioned dataset review/update workflow: update guide, dated changelog, manifest version and offline validation CLI

**MATLIB-08 — Optional external adapters:**
- [x] Evaluate source licensing/API/cache/credentials; defer live adapters by design until a source-specific review is justified
- [x] External search remains optional; never required to access bundled records

## Guardrails

- Core modules do not import PySide6.
- Widgets do not launch QE/GPAW directly.
- Long-running work never blocks the Qt event loop.
- Numerical results require units, method, provenance and convergence status.
- Placeholder/mock output must never be represented as a completed scientific calculation.
- Bundled data must have source/license and must not be silently replaced by fetched data.


## Work order agreed 2026-12-03

1. Complete MATLIB-01 through MATLIB-08 and satisfy the offline-library completion gate.
2. Close the §6 implementation sequence at its agreed smoke/prototype scope; deferred scientific and production capabilities are tracked in `docs/PROJECT_AUDIT_2026-12-03.md`.
3. Only then begin the Discovery modes workstream, including large-system workflows.

Latest verification: Python + RDKit 586 passed/7 skipped; without RDKit 572 passed/13 skipped (run 47780672651); Qt/OpenGL 27 passed (run 47780651136); corrected real GPAW Al 20³/24³ mesh + triangle export passed (run 47777569048).


## MATLIB-01..08 initial baseline (2026-12-03; implementation complete, latest CLI CI running)

Implemented five independent evidence-backed facets for all 118 elements, the query API, and a Qt periodic-element browser. The browser filters by facet/status but keeps the explicit element selector populated with all 118 elements; unknown is clearly described as unreviewed rather than negative. Seeded evidence includes Si-I elemental phase and 17 NIST molecular species supporting 12 elements, plus COD compound-crystal roles for Na, Cl, Mg, O, Zn, S, Ga, As and Ti. The material library has 14 structured records, a 21-file SHA-256 manifest, an offline validator CLI, a dated update guide/changelog, and a reviewed decision to defer live adapters. Material Discovery loads the bundled catalog by default, merges project overlays, and filters class/phase/tags/evidence/structure availability. QE and GPAW silicon smoke recipes are validated; GPAW PAW setups remain an explicit external package. Core CI: 495 passed/5 skipped with RDKit and 490 passed/10 skipped without RDKit (run 47014850361); Qt/OpenGL: 15 passed (run 47014850467).

Agreed order: MATLIB-00..08 initial baseline is complete; §6 is closed at the bounded prototype/smoke scope. Follow the prioritized project-wide audit before starting broader Discovery/large-system workflows.
