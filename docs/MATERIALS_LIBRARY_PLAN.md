# Molecular Lab bundled materials library plan

Status: approved working plan, started 2026-12-03  
Source of truth: repository data and documentation. The application must work offline with the bundled baseline; external APIs are optional enhancements, never required to find a basic element/material record.

## User requirement

Keep the scientific reference data needed by the project in the repository so routine work does not depend on searching the web for a missing structure or reference file. Prioritize chemically meaningful molecular bonds, crystal structures and practical materials, including a complete local silicon example with its structure and calculation metadata. Natural occurrence is useful provenance, not the primary eligibility test for molecular/crystal discovery.

"Complete" means the declared scope is fully covered, every bundled file is indexed, and every scientific record has provenance and license metadata. Do not imply that every possible compound, polymorph, or physical property is exhaustively known.

## Scope and data policy

- Retain all 118 element identity records and keep every element searchable and explicitly selectable. Research starter sets are convenience scopes only; they are not eligibility gates or exhaustive scientific classifications. Evidence-backed facet filters may refine a query, but unknown elements remain available.
- Add independent, multi-valued, evidence-backed research facets. Do not create a single `discovery_relevance`/eligibility flag or mutually exclusive element classes. A record may independently describe molecular bonding, elemental solid/phase evidence, compound-crystal roles, coordination/complex chemistry, special conditions, and confidence. Missing evidence means unknown, not incapable. Every element remains searchable and explicitly selectable.
- Natural occurrence remains a separate optional attribute (`confirmed`, `trace_or_decay_product`, `possible_unconfirmed`, `not_documented`, `synthetic`) and must never be the sole filter for bonding/material discovery. Lab-created or radioactive elements may be relevant if bonding or structures have been experimentally established; weakly bound/pressure-stabilized/short-lived cases should be labeled as special cases rather than erased.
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

### MATLIB-01 — Complete periodic reference and research facets
- Preserve all 118 identity records; never restrict the periodic reference to naturally occurring elements.
- Implemented foundation: `element_research_facets.json` defines five independent facets: molecular bonding, elemental phase, compound-crystal roles, coordination/complex chemistry, and special conditions. Every element has an explicit record for every facet.
- Facet statuses are `unknown`, `supported`, `condition_dependent`, or `not_supported`. Unknown is not a negative claim; any non-unknown status requires evidence and a source. Facets are independent and non-exclusive.
- Seeded evidence currently includes the bundled Si-I diamond-cubic elemental structure (IUCr) and NIST molecular-species records H2, N2, CO2, H2O, CH4, NH3, HCl, HF, SO2, PH3, SiH4, HBr, BF3, B2H6, H2S, CS2 and HI, supporting molecular-bonding facets for H, N, C, O, Cl, F, S, P, Si, Br, B and I. Other empty/unknown records must not be filled by guessing from starter sets.
- Natural occurrence remains optional provenance metadata and is never a discovery eligibility condition. Every element remains searchable/selectable regardless of facet status.
- Baseline complete: all 118 elements have independent facet records; the first 17 NIST molecular-species records and Si-I phase evidence are source-backed; typed evidence/source validation, source lookup, facet-aware UI and clickable citations are implemented. Further evidence enrichment remains incremental and never controls element eligibility.
- Validate all 118 identities, facet schema/value domains, evidence/source presence, unknown-vs-negative handling, facet independence, and default/advanced search behavior.

### MATLIB-02 — Elemental structures and complete silicon example
- Initial baseline complete: eight COD/CC0 elemental structures plus Si-I are bundled (Fe, Al, Cu, Mg, Zn, Au, Ag and diamond C). Each retains phase, space group, COD record and source attribution; temperature is explicitly unknown where COD does not state it. Additional polymorphs/conditions can be added in later curation.
- QE silicon reference input complete: bundled Si-I structure and PBE USPP, separate GPL-2.0-or-later license, third-party notice, exact checksum, recipe/settings/provenance and expected artifact list. GPAW PAW setup remains environment-provided.
- **MATLIB-02B (QE offline input complete):** the 1,299,382-byte Si PBE USPP is bundled with its GPL-2.0-or-later license text and third-party notice. Its SHA-256 is pinned in `molecular_lab/materials/data/pseudopotentials/si_pbe_sssp_1.3.0.json`; the local file is checked by tests and real QE CI. The verified smoke recipe `molecular_lab/materials/data/recipes/si_qe_pbe_fatbands_smoke.json` links structure, pseudopotential, settings and expected artifacts.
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
2. all 118 element identities are retained; every declared facet has an explicit evidence state, and all non-unknown claims are source-backed;
3. each bundled structure validates and has source/license/provenance;
4. the silicon example opens and its recipe can be prepared offline;
5. no routine lookup requires an external document or API;
6. tests and CI pass, and documentation accurately states remaining scope gaps.

## Current checkpoint and next task

MATLIB-00 through the MATLIB-04 baseline are implemented: all 118 elements have independent facets, source-backed seed evidence, typed evidence/source validation, source lookup, and a Qt browser that never removes unknown elements from the explicit selector. NIST species now cover H, N, C, O, Cl, F, S, P, Si, Br, B and I. Current Python CI: 486 passed/5 skipped with RDKit and 481 passed/10 skipped without RDKit (run 47012486435). MATLIB-02 has eight COD/CC0 elemental structures plus the shared Si-I structure. The Si PBE UPF and GPL license are bundled, SHA-256-pinned, and used by the real QE 7.6 fat-band run (run 47012392281); a machine-readable offline-input recipe is included. MATLIB-03 initial compound seed is in place: halite (NaCl), periclase (MgO), sphalerite (ZnS), GaAs zinc blende and rutile (TiO2). The 14-record material catalog carries structured class/phase/structure/space-group/conditions/tags/license/source metadata and unit-bearing lattice/cell-volume values. MATLIB-04 has a 21-record SHA-256 library manifest plus `validate_bundled_library()`; integrity tests pass. MATLIB-05 loads the 14-record bundled catalog by default, merges project records as a non-destructive overlay, and filters formula/elements/class/phase/tags/evidence/structure availability/properties. MATLIB-06 has verified QE 7.6 and GPAW 26.11.0 silicon smoke recipes; GPAW's `gpaw-data` 1.2.1 PAW setups remain an external runtime package. Latest CI: 494 passed/5 skipped with RDKit, 489 passed/10 skipped without RDKit, and 15 Qt/OpenGL tests passed. Next: finish the versioned data-maintenance workflow (MATLIB-07) and record the optional external-adapter decision (MATLIB-08).
