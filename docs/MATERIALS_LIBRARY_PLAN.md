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
- Baseline complete: all 118 elements have independent facet records; 17 NIST molecular-species records support 12 elements, and COD compound-crystal evidence supports Na, Cl, Mg, O, Zn, S, Ga, As and Ti. Typed evidence/source validation, source lookup, facet-aware UI and clickable citations are implemented. Further evidence enrichment remains incremental and never controls element eligibility.
- Validate all 118 identities, facet schema/value domains, evidence/source presence, unknown-vs-negative handling, facet independence, and default/advanced search behavior.

### MATLIB-02 — Elemental structures and complete silicon example
- Initial baseline complete: eight COD/CC0 elemental structures plus Si-I are bundled (Fe, Al, Cu, Mg, Zn, Au, Ag and diamond C). Each retains phase, space group, COD record and source attribution; temperature is explicitly unknown where COD does not state it. Additional polymorphs/conditions can be added in later curation.
- QE silicon reference input complete: bundled Si-I structure and PBE USPP, separate GPL-2.0-or-later license, third-party notice, exact checksum, recipe/settings/provenance and expected artifact list. GPAW PAW setup remains environment-provided.
- **MATLIB-02B (QE offline input complete):** the 1,299,382-byte Si PBE USPP is bundled with its GPL-2.0-or-later license text and third-party notice. Its SHA-256 is pinned in `molecular_lab/materials/data/pseudopotentials/si_pbe_sssp_1.3.0.json`; the local file is checked by tests and real QE CI. The verified smoke recipe `molecular_lab/materials/data/recipes/si_qe_pbe_fatbands_smoke.json` links structure, pseudopotential, settings and expected artifacts.
- Include other common elemental structures in a staged, evidence-ranked set; no unsupported blanket promise that all elements have ambient crystal structures.
- Validate every structure with the existing domain parser and unit/cell checks.

### MATLIB-03 — Initial compound/mineral library
- **Initial seed implemented:** halite (NaCl), periclase (MgO), sphalerite (ZnS), GaAs zinc blende and rutile (TiO2), each with COD ID, CC0 license, source attribution and conventional-cell coordinates.
- The 14-record material catalog carries formula/elements, material class, phase, structure type, space group, conditions, tags, source/license and unit-bearing lattice/cell-volume properties.
- Continue adding useful reference materials (e.g. quartz, corundum, iron oxides and additional C polymorphs) only when source and license are verified.

### MATLIB-04 — Offline library packaging and index
- **Implemented:** `library_manifest.json` contains 21 stable records with SHA-256, byte size, source, license and validation metadata.
- `load_bundled_library_manifest()`, `validate_bundled_library()` and `load_bundled_material_catalog()` load and validate without network access.
- The bundled catalog is included in package data; project-local records are merged as non-destructive overlays with duplicate-ID rejection.

### MATLIB-05 — Material Discovery integration
- **Implemented:** the 14-record bundled catalog loads by default; project-imported catalogs are non-destructive overlays.
- UI filters formula/elements, material class, phase, tags, evidence type, structure availability and exact-unit property ranges.
- Details show missing values, source, license, conditions and structure path. Structure preview/recipe launch remains a later UI enhancement.

### MATLIB-06 — Calculation-ready references
- **Verified recipes:** QE 7.6 silicon PBE SCF/bands/projections/fat-bands using the bundled GPL-2.0-or-later UPF; GPAW 26.11.0 silicon PBE SCF using `gpaw-data` 1.2.1.
- Both recipes record backend, settings, structure, setup/pseudopotential provenance, expected artifacts and real-solver workflow evidence. Smoke settings are explicitly not production convergence recommendations.
- QE scientific inputs are bundled; GPAW PAW setups remain an external runtime package. Structure-to-calculation setup is documented; automatic execution is not triggered by catalog browsing.

### MATLIB-07 — Completeness, tests and maintenance
- **Implemented:** CI verifies manifest schema, unique IDs/paths, file presence, byte size, SHA-256, source/license metadata, structure records and catalog/recipe links.
- Tests cover offline manifest/catalog loading, class/phase/tag/property/evidence/structure filters, project overlays and real QE/GPAW silicon recipes.
- `python -m molecular_lab.materials.library --validate` provides an offline JSON validation report. `docs/MATERIALS_LIBRARY_UPDATE_GUIDE.md` and `docs/MATERIALS_LIBRARY_CHANGELOG.md` define the versioned review/update process.

### MATLIB-08 — Optional external source adapters
- **Decision recorded:** defer live adapters for the initial release; current NIST/COD/IUCr references are source-linked but not auto-fetched.
- `docs/MATERIALS_EXTERNAL_ADAPTER_DECISION.md` records license/API/cache/credential requirements for any future adapter.
- External search remains optional and never required to access bundled records.

## Completion gate

The bundled baseline is considered complete for a release only when:
1. every record/file in the manifest exists and its checksum matches;
2. all 118 element identities are retained; every declared facet has an explicit evidence state, and all non-unknown claims are source-backed;
3. each bundled structure validates and has source/license/provenance;
4. the QE silicon example opens and its scientific inputs (structure and UPF) can be prepared offline; GPAW's PAW setup dependency is explicitly documented as external;
5. no routine lookup requires an external document or API;
6. tests and CI pass, and documentation accurately states remaining scope gaps.

## Current checkpoint and next task

MATLIB-00 through MATLIB-08 initial baseline are implemented. All 118 elements have independent evidence facets and remain selectable; 17 NIST molecular-species records plus COD compound-crystal evidence are source-backed. The catalog contains 14 materials (8 elemental plus Si-I and 5 compounds), with structured metadata and exact-unit properties. The 21-file SHA-256 manifest, offline validator CLI, project overlay and full Discovery filters are implemented. QE 7.6 and GPAW 26.11.0 silicon smoke recipes are verified; QE's UPF is bundled, while GPAW's gpaw-data 1.2.1 PAW setup package remains an explicit external runtime dependency. MATLIB-07's update guide/changelog and MATLIB-08's external-adapter deferral decision are recorded. Latest Python CI: 495 passed/5 skipped with RDKit and 490 passed/10 skipped without RDKit (run 47014850361); Qt/OpenGL suite passed 15 tests (run 47014552013).
