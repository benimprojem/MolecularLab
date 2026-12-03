# Bundled materials library — inventory

Audit date: 2026-12-03  
Related plan: [MATERIALS_LIBRARY_PLAN.md](MATERIALS_LIBRARY_PLAN.md)

## Existing files and current gaps

| Existing asset | What it contains | Gap / action |
|---|---|---|
| `molecular_lab/chemistry/data/elements.json` | Complete identity list of all 118 named elements: atomic number, symbol, English name | Does not yet classify chemical discovery relevance, bonding/structure evidence, source/license per field, or material structures. Natural occurrence should be optional metadata, not the discovery gate. Preserve and extend through a versioned data model rather than duplicate element identity. |
| `examples/ui-demo/structures/demo-crystal.json` | Synthetic four-site carbon FCC-shaped viewer fixture | Explicitly not a physical material; keep as UI fixture, never list as scientific material. |
| `examples/gpaw_silicon_scf.py` | Uses the shared bundled Si-I primitive structure and performs real GPAW SCF | Real run passed; PAW setup remains environment-provided and is not bundled. |
| `examples/qe_silicon_fatbands.py` | Uses the shared Si-I structure for QE fat-band workflow | Bundled Si PBE USPP, GPL license text, SHA-256-pinned manifest and smoke recipe; real QE 7.6 workflow passes from the local file. |
| `examples/silicon_convergence.py` | Silicon cutoff/k-mesh convergence workflow | Depends on backend/pseudopotential setup; no library record linking structure, recipe and results. |
| `molecular_lab/materials/catalog.py` | Versioned local candidate catalog and exact-unit property filtering | Project-local overlay works; bundled global index/search remains MATLIB-04/05. |
| `examples/ui-demo/.molecular-lab/project.json` | Demo project metadata | No bundled material-library manifest. |

## Added bundled structures

- `fe_alpha_bcc.json` — COD 9008536
- `al_fcc.json` — COD 9008460
- `cu_fcc.json` — COD 9008468
- `mg_hcp.json` — COD 9008506
- `zn_hcp.json` — COD 9008522
- `au_fcc.json` — COD 9008463
- `ag_fcc.json` — COD 9008459
- `c_diamond_cubic.json` — COD 9008564
- `si_diamond_primitive.json` — shared Si-I reference

The eight elemental COD structures are normalized conventional cells, public domain/CC0, and retain Wyckoff attribution; their source CIFs do not state measurement temperature.

Initial compound/mineral structures are also bundled:

- `nacl_halite.json` — COD 9008678
- `mgo_periclase.json` — COD 9008671
- `zns_sphalerite.json` — COD 9000107
- `gaas_zincblende.json` — COD 9008845
- `tio2_rutile.json` — COD 9009083

`material_catalog.json` contains 14 searchable material records with structured class, phase, structure type, space group, conditions, tags, license, source, and unit-bearing lattice/cell-volume properties. `library_manifest.json` covers 21 bundled files with SHA-256, size, source, license and validation metadata, including QE and GPAW recipes. QE's PBE UPF is bundled; GPAW's `gpaw-data` PAW setups are version-pinned in the recipe but remain an external runtime package. `load_bundled_material_catalog()`, `load_bundled_library_manifest()` and `validate_bundled_library()` are offline APIs. Run `python -m molecular_lab.materials.library --validate` for a versioned JSON integrity report.

## Audit conclusions

1. The repository already has a 118-element identity table; do not create a second competing list.
2. All 118 elements remain searchable and explicitly selectable. Starter sets are convenience scopes, not eligibility gates. Use independent, evidence-backed facets to refine searches without hiding unknown elements; natural occurrence is optional provenance only.
3. A source-backed shared silicon structure JSON now exists at `molecular_lab/materials/data/structures/si_diamond_primitive.json`; the existing demo crystal remains a synthetic UI fixture.
4. The shared silicon structure/loader, bundled Si PBE UPF, GPL license text, exact checksum and QE smoke recipe are implemented. Real QE 7.6 fat-band CI now uses the bundled file and passes. The solver executable is still an external runtime dependency; the global library manifest/index remains open.
5. No global materials manifest currently certifies that all expected files exist or that source/license/checksum fields are complete.
6. Material Discovery now loads the bundled 14-record catalog by default and merges project catalogs as overlays. Formula, element, class, phase, tag and property filters are active; evidence and structure-availability filters remain future refinements.

## Immediate implementation sequence

- **MATLIB-00 audit:** completed by this inventory and the plan.
- **MATLIB-01A (implementation committed; CI verified):** added `molecular_lab/chemistry/data/element_research_facets.json` with five independent facets and explicit records for all 118 elements. Unknown is a first-class status, not a negative. Non-unknown statuses require evidence and a source. Seeded source-backed positives: Si-I elemental phase (IUCr); NIST molecular species H2, N2, CO2, H2O, CH4, NH3, HCl, HF, SO2, PH3, SiH4, HBr, BF3, B2H6, H2S, CS2 and HI support molecular-bonding facets for H, N, C, O, Cl, F, S, P, Si, Br, B and I. All other unreviewed claims remain unknown.
- **MATLIB-01B (implementation committed; CI verified):** added `molecular_lab/chemistry/research_facets.py`, exported query APIs and `tests/test_chemistry_research_facets.py`. Tests cover complete 118-element coverage, independent facets, unknown handling, cited Si/NIST evidence, and defensive copies. Runtime validation enforces source URL, confidence, evidence identity and conditional/not-supported scope requirements. Expanded NIST/source tests passed: 486 with RDKit (5 skipped) and 481 without RDKit (10 skipped), run 47012486435. New structure, license and pseudopotential regression tests are included; Qt/OpenGL test run 47012486501 is pending.
- **MATLIB-02A (implemented and verified):** added `molecular_lab/materials/data/structures/si_diamond_primitive.json`, based on diamond-cubic Si-I (Fd-3m) and a cited room-temperature lattice parameter. Added `molecular_lab/materials/silicon.py` as the shared loader and switched the QE, GPAW and convergence examples to it. Keep the UI demo structure separate. Commit sequence ends at `4188446a74543b3d767cb21fc51f152814254597`; regression tests are in `tests/test_materials_silicon_reference.py`. Latest real QE and GPAW workflows pass (Actions 47007501783 and 47007502295).
- **MATLIB-02B (QE offline input complete):** the 1,299,382-byte Si PBE USPP is bundled at `molecular_lab/materials/data/pseudopotentials/Si.pbe-n-rrkjus_psl.1.0.0.UPF`, with GPL-2.0-or-later text, third-party notice and SHA-256 `ae3aefd0811f9499dbc4a72f1f9ae02ef4fc7f3568bf6f559b68668719c69e2b`. `si_qe_pbe_fatbands_smoke.json` links the structure, UPF and expected artifacts. The real QE 7.6 workflow passes using the bundled file (run 47012392281).
- **MATLIB-02A (initial elemental structures):** added eight COD/CC0 conventional-cell structures: alpha-Fe bcc (9008536), Al fcc (9008460), Cu fcc (9008468), Mg hcp (9008506), Zn hcp (9008522), Au fcc (9008463), Ag fcc (9008459), and diamond C (9008564). Temperature is not stated in the historical COD entries and is explicitly noted.
- **MATLIB-04:** introduce the global manifest/checksum validator before bulk adding many structures.

No physical-property values, bonding classifications or natural-occurrence claims are added by this audit document. Those require source-backed data in the implementation tasks.

## Reference sources to use during MATLIB-01

- PubChem periodic table (machine-readable element properties; PubChem notes IUPAC collaboration): https://pubchem.ncbi.nlm.nih.gov/ptable/
- IUPAC Periodic Table of the Elements and Isotopes education technical report (element-specific occurrence/isotope information): https://doi.org/10.1515/pac-2015-0703
- PubChem/Los Alamos element page for curium: https://pubchem.ncbi.nlm.nih.gov/element/Curium (reports no confirmed crustal occurrence while noting possible minute amounts in uranium deposits)
- EPA technical report on natural trace plutonium in uranium ore: https://semspub.epa.gov/work/HQ/153375.pdf
- NCBI Bookshelf, natural radioactivity and decay-chain radionuclides: https://www.ncbi.nlm.nih.gov/books/NBK230654/

These sources do not remove the need for element-by-element review. Each classification should retain a citation and the strength of the occurrence claim.
