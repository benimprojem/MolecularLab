# Molecular Lab bundled materials library plan

Status: approved working plan, started 2026-12-03  
Source of truth: repository data and documentation. The application must work offline with the bundled baseline; external APIs are optional enhancements, never required to find a basic element/material record.

## User requirement

Keep the scientific reference data needed by the project in the repository so routine work does not depend on searching the web for a missing structure or reference file. Prioritize naturally occurring elements and practical materials, including a complete local silicon example with its structure and calculation metadata.

"Complete" means the declared scope is fully covered, every bundled file is indexed, and every scientific record has provenance and license metadata. Do not imply that every possible compound, polymorph, or physical property is exhaustively known.

## Scope and data policy

- Include every element documented as occurring naturally on Earth, including trace/radioactive occurrence where evidence supports it. The initial element reference is expected to cover Z=1–94; Tc, Pm, Np and Pu must be classified as trace/decay-produced rather than falsely excluded or treated as abundant. Record the occurrence class and source, not just a boolean.
- Do not add Z=95–118 to the natural-occurrence catalog merely because they are recognized elements. Keep synthetic/short-lived elements in an optional full periodic-table reference later if useful.
- Element records and material records are different data types. An element entry does not imply that a stable elemental crystal structure exists under ambient conditions.
- Every structure is a standalone, versioned file in the repository with stable ID, composition, phase/polymorph, cell and atomic coordinates, units, source/reference, license, provenance, and validation status.
- Every property carries value, unit, method/conditions where applicable, evidence level, source citation, and uncertainty or range when available. Unknown is null/absent, never fabricated.
- Do not bundle copyrighted or license-unclear structures/data. Prefer authoritative public datasets and explicit open licenses; maintain a source/license manifest and attribution.
- Pseudopotential/PAW setup files are separate: include only where redistribution terms permit. Otherwise bundle exact metadata, source URL, checksum, element/functional/valence details and a clear offline-availability status. Never silently download or substitute.
- Store stable, project-relative paths. No references to external user's local machine paths.

## Ordered implementation plan

### MATLIB-00 — Inventory and completeness rules
- Audit existing examples, structure formats, material records, calculation inputs, documentation and CI.
- Define required files per bundled material and a machine-checkable manifest.
- Establish file naming, IDs, schema versions, units, evidence grades, licensing and checksum rules.
- Keep existing examples/folders; do not remove or overwrite working examples.

### MATLIB-01 — Natural element reference
- Add a bundled element table covering the declared natural-occurrence scope (target Z=1–94, with occurrence classes and notes).
- Include core periodic metadata: atomic number, symbol, canonical name, atomic mass convention, category, phase at standard conditions where sourced, and stable citation/source metadata.
- Explicitly mark uncertain/trace/radioactive natural occurrence and distinguish naturally occurring from naturally abundant.
- Validate atomic-number and symbol uniqueness, expected coverage, and provenance completeness.

### MATLIB-02 — Elemental structures and complete silicon example
- Add trusted crystal structures for commonly used naturally occurring elemental solids, with phase/polymorph and conditions.
- Make silicon a fully bundled reference example: structure file, cell/coordinates, structure citation/license, calculation recipe, settings/provenance, expected output-artifact schema and explanatory notes.
- Include other common elemental structures in a staged, evidence-ranked set; no unsupported blanket promise that all elements have ambient crystal structures.
- Validate every structure with the existing domain parser and unit/cell checks.

### MATLIB-03 — Initial compound/mineral library
- Bundle a practical first collection of common minerals, semiconductors, oxides, metals/alloys only when the structure is well-sourced and license-compatible.
- Include formula, elements, phase/polymorph, structure, tags, properties, references and evidence.
- Prioritize useful reference/test materials (e.g. Si, C polymorphs, common oxides and simple crystals) over a large low-quality scraped dataset.

### MATLIB-04 — Offline library packaging and index
- Add one top-level data manifest listing every bundled file, stable record ID, version, source, license, checksum and validation state.
- Add local search/index APIs for element/material/structure lookup and property filtering.
- Ensure installation and opening a project do not require network access for bundled baseline data.
- Add a project-local overlay for user-added materials without modifying the shared built-in library.

### MATLIB-05 — Material Discovery integration
- Load the bundled index by default; project-imported catalogs become overlays rather than the only source.
- Search by element/formula, material class, phase, structure availability, property/unit and evidence/source.
- Show missing data and offline/redistribution limitations clearly.
- Open structure preview and calculation recipe from the result.

### MATLIB-06 — Calculation-ready references
- Provide validated calculation recipes for selected materials with backend, functional, cutoff/k-mesh convergence notes, structure source and pseudopotential/PAW metadata.
- Separate tested settings from suggested settings. Do not label a recipe validated unless the matching real solver workflow and provenance are stored.
- Add structure-to-calculation setup without automatic execution.

### MATLIB-07 — Completeness, tests and maintenance
- CI checks manifest paths/checksums, schemas, element coverage, structure validity, source/license fields and broken internal references.
- Add tests for offline loading, no network fallback, catalog search, silicon example, and project overlay behavior.
- Document dataset update/review workflow; updates are versioned and never silently replace data.

### MATLIB-08 — Optional external source adapters
- Only after the offline baseline is reliable, add source adapters for further discovery.
- Review each source's API terms, license, attribution, cache policy, credentials and redistribution restrictions before implementation.
- External results must be importable with provenance and must not be required for existing records.

## Completion gate

The bundled baseline is considered complete for a release only when:
1. every record/file in the manifest exists and its checksum matches;
2. declared natural-element scope is covered with occurrence classifications;
3. each bundled structure validates and has source/license/provenance;
4. the silicon example opens and its recipe can be prepared offline;
5. no routine lookup requires an external document or API;
6. tests and CI pass, and documentation accurately states remaining scope gaps.

## Immediate next task

Start MATLIB-00 by auditing existing example structures and their source/license metadata. Then implement MATLIB-01 and MATLIB-02 before expanding compound coverage. This avoids accumulating a large catalog whose files cannot be trusted or used in calculations.
