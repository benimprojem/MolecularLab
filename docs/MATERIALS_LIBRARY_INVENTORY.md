# Bundled materials library — inventory

Audit date: 2026-12-03  
Related plan: [MATERIALS_LIBRARY_PLAN.md](MATERIALS_LIBRARY_PLAN.md)

## Existing files and current gaps

| Existing asset | What it contains | Gap / action |
|---|---|---|
| `molecular_lab/chemistry/data/elements.json` | Complete identity list of all 118 named elements: atomic number, symbol, English name | Does not yet classify chemical discovery relevance, bonding/structure evidence, source/license per field, or material structures. Natural occurrence should be optional metadata, not the discovery gate. Preserve and extend through a versioned data model rather than duplicate element identity. |
| `examples/ui-demo/structures/demo-crystal.json` | Synthetic four-site carbon FCC-shaped viewer fixture | Explicitly not a physical material; keep as UI fixture, never list as scientific material. |
| `examples/gpaw_silicon_scf.py` | Constructs a primitive Si diamond cell in code and performs real GPAW SCF | Structure is not a reusable bundled structure file; no standalone structure/source manifest. |
| `examples/qe_silicon_fatbands.py` | Builds silicon for QE fat-band workflow; requires user-supplied UPF, source/license and cutoffs | QE example is not self-contained offline; pseudopotential redistribution and required metadata need handling. |
| `examples/silicon_convergence.py` | Silicon cutoff/k-mesh convergence workflow | Depends on backend/pseudopotential setup; no library record linking structure, recipe and results. |
| `molecular_lab/materials/catalog.py` | Versioned local candidate catalog and exact-unit property filtering | Catalog is import-driven/project-local; no bundled dataset, file manifest or global local-search index. |
| `examples/ui-demo/.molecular-lab/project.json` | Demo project metadata | No bundled material-library manifest. |

## Audit conclusions

1. The repository already has a 118-element identity table; do not create a second competing list.
2. The 118-element identity table is a periodic reference, not the default molecule/crystal candidate list. Add evidence-based chemical relevance and bonding/structure capability; keep natural occurrence as separate optional provenance. Do not exclude a lab-made or radioactive element solely because it is not naturally abundant if useful bonding/structure evidence exists.
3. There is no currently registered, source-backed, calculation-ready silicon structure JSON in the shared library. The existing demo crystal is synthetic and must remain labeled as such.
4. The silicon scripts encode the primitive-cell geometry, but source citation, structure license, reusable file, bundled index and offline recipe linkage are missing.
5. No global materials manifest currently certifies that all expected files exist or that source/license/checksum fields are complete.
6. Current catalog import and filtering tests are green, but the UI is not yet backed by a bundled offline materials dataset.

## Immediate implementation sequence

- **MATLIB-00 audit:** completed by this inventory and the plan.
- **MATLIB-01A (implementation committed; CI pending):** added `molecular_lab/chemistry/data/element_research_facets.json` with five independent facets and explicit records for all 118 elements. Unknown is a first-class status, not a negative. Non-unknown statuses require evidence and a source. Seeded source-backed positives: Si-I elemental phase (IUCr); H2, N2, CO2, H2O, CH4, NH3, HCl and HF molecular species (NIST), supporting molecular-bonding facets for H, N, C, O, Cl and F. All other unreviewed claims remain unknown.
- **MATLIB-01B (implementation committed; CI pending):** added `molecular_lab/chemistry/research_facets.py`, exported query APIs and `tests/test_chemistry_research_facets.py`. Tests cover complete 118-element coverage, independent facets, unknown handling, cited Si/NIST evidence, and defensive copies. Runtime validation enforces source URL, confidence, evidence identity and conditional/not-supported scope requirements. Expanded NIST-data facet tests passed: 478 with RDKit (4 skipped) and 473 without RDKit (9 skipped), run 47009386243; Qt smoke remains in progress.
- **MATLIB-02A (implemented and verified):** added `molecular_lab/materials/data/structures/si_diamond_primitive.json`, based on diamond-cubic Si-I (Fd-3m) and a cited room-temperature lattice parameter. Added `molecular_lab/materials/silicon.py` as the shared loader and switched the QE, GPAW and convergence examples to it. Keep the UI demo structure separate. Commit sequence ends at `4188446a74543b3d767cb21fc51f152814254597`; regression tests are in `tests/test_materials_silicon_reference.py`. Latest real QE and GPAW workflows pass (Actions 47007501783 and 47007502295).
- **MATLIB-02B:** finish the silicon record, recipe/provenance/artifact expectations, and offline setup contract; examples already use the shared structure.
- **MATLIB-04:** introduce the global manifest/checksum validator before bulk adding many structures.

No physical-property values, bonding classifications or natural-occurrence claims are added by this audit document. Those require source-backed data in the implementation tasks.

## Reference sources to use during MATLIB-01

- PubChem periodic table (machine-readable element properties; PubChem notes IUPAC collaboration): https://pubchem.ncbi.nlm.nih.gov/ptable/
- IUPAC Periodic Table of the Elements and Isotopes education technical report (element-specific occurrence/isotope information): https://doi.org/10.1515/pac-2015-0703
- PubChem/Los Alamos element page for curium: https://pubchem.ncbi.nlm.nih.gov/element/Curium (reports no confirmed crustal occurrence while noting possible minute amounts in uranium deposits)
- EPA technical report on natural trace plutonium in uranium ore: https://semspub.epa.gov/work/HQ/153375.pdf
- NCBI Bookshelf, natural radioactivity and decay-chain radionuclides: https://www.ncbi.nlm.nih.gov/books/NBK230654/

These sources do not remove the need for element-by-element review. Each classification should retain a citation and the strength of the occurrence claim.
