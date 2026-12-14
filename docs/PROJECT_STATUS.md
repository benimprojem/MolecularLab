# CURRENT HAND-OFF — 2026-12-07

**GPAW overlap adapter groundwork (2026-12-14):** Added `molecular_lab/calculations/gpaw_overlap.py` with `calculate_gpaw_neighbor_overlap_magnitudes()`, delegating neighboring-k-point matrix evaluation to GPAW `get_wannier_integrals()` so PAW augmentation corrections are included. The adapter derives reciprocal-space phase vector from IBZ coordinates and explicit reciprocal shift; synthetic validation covers input indices, phase-vector convention and invalid matrices. It does not yet constitute a real GPAW overlap run or full-mesh band tracking. Python CI for adapter commit [4c4c577](https://github.com/benimprojem/MolecularLab/commit/4c4c577a5f38d0229c091ad952872dcf97cce0b1) passed both RDKit and non-RDKit test environments; Qt smoke is still pending at hand-off.

**Al Fermi-surface 28³ refinement (2026-12-14):** The one-off real GPAW 26.11.0 28³ full-zone run completed successfully in [49335992040](https://github.com/benimprojem/MolecularLab/actions/runs/49335992040), artifact 16785745363. Occupied-band SCF converged in 9 iterations; fixed-potential exact diagonalization completed. At 0.05 eV: E −3.7361756317 eV/cell, EF 7.0968696188 eV, band-2 area 24.84546481 Å⁻² (26,232 triangles), band-3 area 3.90231834 Å⁻² (5,088 triangles). Relative to 24³, energy changes −1.128 meV/cell, EF −10.036 meV, band-2 area +0.64%, and band-3 area +11.49%. Thus the small band-3 sheet remains strongly mesh-sensitive; no convergence claim is justified. Periodic mesh checks on the 28³ export found no degenerate triangles, every unique edge has incidence 2, band 2 has one component, and band 3 has 24 closed components (Euler characteristic 2 per component), matching the 24³ component count but not validating physical band identity/pocket assignment. The temporary push trigger was removed after this run; the workflow is manual-only again. Do not launch another density sweep until overlap-based band tracking and k-point/eigenvalue mapping are addressed.

**Al Fermi-surface validation update (2026-12-14):** The all-band SCF approach was replaced in commit [d9ba6e7](https://github.com/benimprojem/MolecularLab/commit/d9ba6e7af8d4c51ff845d36b2a5185077580595e) by occupied-band ground-state convergence followed by exact diagonalization of the fixed plane-wave Hamiltonian (`diagonalize_full_hamiltonian`). Real GPAW 26.11.0 jobs completed successfully for 20³/24³ and 24³ smearing widths 0.02/0.05/0.10 eV; all SCFs converged in 9 iterations and the fixed-potential empty-band step completed. Main validation: [49314101103](https://github.com/benimprojem/MolecularLab/actions/runs/49314101103), artifacts 16767152179 (20³) and 16773186083 (24³); duplicate mesh and smearing validations [49314101147](https://github.com/benimprojem/MolecularLab/actions/runs/49314101147) and [49314101045](https://github.com/benimprojem/MolecularLab/actions/runs/49314101045) also completed successfully. At 0.05 eV, 20³ gives E −3.73605619 eV/cell, EF 7.14743138 eV, band-2/3 areas 24.39418/3.25399 Å⁻²; 24³ gives E −3.73504780 eV/cell, EF 7.10690564 eV, areas 24.68796/3.50011 Å⁻². The 20³→24³ changes remain +1.20% (band 2) and +7.56% (band 3), with EF shifting −40.526 meV. At 24³, smearing widths 0.02/0.05/0.10 eV give EF 7.10080/7.10691/7.10774 eV and band-3 areas 3.40455/3.50011/3.51198 Å⁻². Thus the calculation path is validated, but Fermi-surface mesh convergence and band-identity tracking are still open; do not present the extracted surfaces or pocket counts as quantitatively validated. Python tests (49314291782) and Qt/OpenGL smoke (49314291900) also passed. Mesh/smearing workflows are now manual-only to prevent duplicate automatic runs.

**Calculation-pipeline audit update (2026-12-07):** A real workflow defect was found: the 0.05 eV smearing point writes to the unsuffixed directory `calculations/gpaw-al-fermi-mesh-24/`, while the matrix upload step searched only for the suffixed `...-smear-0.05/` path. Because missing files were configured as a warning, that matrix job could succeed without publishing its artifact. Fixed in commit [3be3785](https://github.com/benimprojem/MolecularLab/commit/3be3785f4908fa0bfe9702a3cd845a253e54e1dd): upload now matches the actual output directory and missing artifacts fail the job. The 0.05 eV numerical result is independently present in the corrected 24³ repeat artifact from [47788938953](https://github.com/benimprojem/MolecularLab/actions/runs/47788938953), but the matrix artifact is being rerun after the fix. At fixed 24³, widths 0.02/0.05/0.10 eV give EF 7.10080491/7.10690564/7.10773955 eV; band-2 areas 24.7309/24.6880/24.6826 Å⁻²; band-3 areas 3.4046/3.5001/3.5120 Å⁻². The small sheet is smearing-sensitive, but this alone does not explain the much larger 20³→24³ changes. The current extractor uses fixed band indices and explicitly does not track band identity across crossings; treat its surfaces as visualization diagnostics, not a validated Fermi surface. Next checks: confirm corrected artifact upload, verify k-point coordinate/index mapping against GPAW's API, and add band-overlap tracking before interpreting pocket topology.

**Current phase:** §6 “Next milestones after fat-band execution” is closed at the agreed prototype/real-smoke scope. The comprehensive project inventory and prioritized roadmap are in [PROJECT_AUDIT_2026-12-07.md](PROJECT_AUDIT_2026-12-07.md).

**P0 — CI/package hygiene: complete.** Actions runtimes were upgraded; core/UI wheel build and installed package-data checks pass. Latest Python baseline: 591 passed/7 skipped with RDKit and 577 passed/13 skipped without RDKit in [47789253272](https://github.com/benimprojem/MolecularLab/actions/runs/47789253272). Core/UI wheel build and bundled-data checks passed in [47781276749](https://github.com/benimprojem/MolecularLab/actions/runs/47781276749). Qt/OpenGL smoke passed 30 tests in [47789217232](https://github.com/benimprojem/MolecularLab/actions/runs/47789217232).

**P1 — user-facing workflow progress:**
- Material Discovery now previews structures, inspects verified recipes and imports selected structures into the active project/Calculation Setup without auto-running them. Repeat import is idempotent. Qt/OpenGL smoke passed: [47781276752](https://github.com/benimprojem/MolecularLab/actions/runs/47781276752) (29 tests).
- QE SCF/RELAX/VC_RELAX can be safely stopped as a process tree; cancelled state/logs are persisted. One concurrent DFT job is allowed as a conservative resource limit. GPAW now cooperatively stops at post-SCF/ionic-step safe points and saves a restart snapshot; automatic restore/full optimizer-state restart and configurable CPU/memory budgets remain open.
- Audit found and fixed a stale UI-worker restriction that blocked GPAW BANDS/DOS despite engine support. Persisted-job worker tests for GPAW BANDS and DOS passed in [47781258232](https://github.com/benimprojem/MolecularLab/actions/runs/47781258232) (586/7 with RDKit; 572/13 without).
- Real neutral H2 references exist for GPAW and QE. Their relaxed bond lengths differ by 0.02729240 Å; the methods/basis/vacuum differ, so this is diagnostic only. Absolute energies are not comparable across PAW/USPP references.
- Fixed-geometry H2 sensitivity: QE cutoff/vacuum series passed [47197474975](https://github.com/benimprojem/MolecularLab/actions/runs/47197474975); adjacent cutoff changes 0.299/0.317 meV and vacuum changes 0.00259 meV. GPAW PAW-default/DZP × 5/8/11 Å vacuum passed [47199138635](https://github.com/benimprojem/MolecularLab/actions/runs/47199138635); vacuum sensitivity remains about 1.5 meV over 8→11 Å, so not fully converged.
- Real metallic Al full-zone Fermi-surface smoke passed [47197987000](https://github.com/benimprojem/MolecularLab/actions/runs/47197987000). The 8³/12³/16³ GPAW mesh study [47774613764](https://github.com/benimprojem/MolecularLab/actions/runs/47774613764) and corrected 20³/24³ refinement [47777569048](https://github.com/benimprojem/MolecularLab/actions/runs/47777569048) passed; both corrected artifacts were downloaded and inspected (20³ artifact 16042515245, 24³ artifact 16042035908), including exported triangle JSON. 20³→24³ changes: total energy 1.008 meV/cell, EF −40.526 meV, band-2 area +1.2%, band-3 area +7.6%. The small band-3 sheet and EF remain mesh-sensitive; no Fermi-surface convergence claim. Results includes the interactive Fermi Surface tab; Qt viewer tests and desktop smoke passed [47777569017](https://github.com/benimprojem/MolecularLab/actions/runs/47777569017). Synthetic viewer tests passed; visual inspection of the real exported mesh inside the UI remains outstanding. Band tracking remains open.



### GPAW safe-stop groundwork (2026-12-07)

Added `molecular_lab/calculations/gpaw_control.py` with a tested safe-point controller: when a cancellation request is observed outside an active GPAW call, it writes a GPAW `mode='all'` restart checkpoint and only then raises a dedicated cancellation exception. Unit tests cover no-op, checkpoint-before-stop, and checkpoint failure. This is **control groundwork, not yet wired into the persisted-job runner**; GPAW currently remains non-interruptible during an active SCF call. The next implementation step is to attach the controller to the GPAW execution path and ASE optimizer observer, persist the checkpoint path in job outputs, then test cancellation at post-SCF and ionic-step boundaries with GPAW-enabled CI.

**GPAW safe-stop integration update (2026-12-07):** The `GPAWSafeStopController` is wired into `execute_gpaw` and the persisted-job worker. SCF cancellation is observed after the active SCF call returns; RELAX/VC_RELAX use ASE optimizer observers at ionic-step boundaries. On requested stop, a `mode='all'` GPAW restart file is written and included in job output files. Tests passed: Python [47786991758](https://github.com/benimprojem/MolecularLab/actions/runs/47786991758) (591 passed/7 skipped with RDKit; 577 passed/13 skipped without RDKit). The checkpoint is a GPAW restart snapshot, not a full ASE optimizer-state resume; cancellation is not immediate during active SCF. Qt/OpenGL smoke passed 30 tests in [47787169102](https://github.com/benimprojem/MolecularLab/actions/runs/47787169102) on commit `5c5fc38fdefef0138b749bb0f0c1a5a48890f7a2`, including persisted cancelled-job checkpoint coverage.

**Latest verified update (2026-12-07):** Python CI passed [47788939066](https://github.com/benimprojem/MolecularLab/actions/runs/47788939066) on the smearing parameterization commit; the Al 20³/24³ mesh workflow [47788938953](https://github.com/benimprojem/MolecularLab/actions/runs/47788938953) and 24³ smearing matrix [47788957646](https://github.com/benimprojem/MolecularLab/actions/runs/47788957646) are running. Real GPAW silicon full-zone 4³ mesh passed [47786991785](https://github.com/benimprojem/MolecularLab/actions/runs/47786991785), artifact 16045126951: 10 SCF iterations, E −10.60194681 eV/cell, EF 5.66127611 eV. This is a real execution reference, not mesh convergence.

**Current audit action:** P0 cross-document status consistency is complete at prototype scope; see `docs/PROJECT_AUDIT_2026-12-07.md`. A stale UI-worker gate blocking GPAW BANDS/DOS was fixed and covered by passing CI. Next priority is P1 execution reliability (GPAW interruption/recovery and explicit resource limits), followed by matched scientific convergence/benchmark work. The Al mesh study is documented but remains unconverged; integration/smearing and denser/symmetry-aware sampling is a separate scientific task. Keep spinor projections, overlap tracking, calibrated IR/optical response, defect energetics and large-system discovery explicitly deferred until independently validated.

**Do not repeat:** completed MATLIB-00..08 baseline, silicon QE/GPAW smoke and convergence references, collinear QE fat bands, GPAW silicon DOS/BANDS/PDOS, H2/O2/Na2 smoke references, or the completed Material Discovery hand-off. Reopen only for a specific defect or new convergence requirement.

---

# Molecular Lab — Project Status & Development Roadmap

## MATLIB-01 — Independent element research facets (2026-12-03; CI verified)

Implemented a versioned facet dataset at `molecular_lab/chemistry/data/element_research_facets.json`, with five independent facets for every one of the 118 elements: molecular bonding, elemental phase, compound crystal roles, coordination/complex chemistry, and special conditions. Each facet uses `unknown`, `supported`, `condition_dependent`, or `not_supported`. Unknown is explicitly not a negative claim; non-unknown states require a cited evidence record. Facets are independent, non-exclusive, and never restrict explicit element selection.

Seeded positive evidence currently includes Si-I diamond-cubic elemental phase (IUCr) and NIST molecular-species records H2, N2, CO2, H2O, CH4, NH3, HCl, HF, SO2, PH3, SiH4, HBr, BF3, B2H6, H2S, CS2 and HI, supporting molecular-bonding facets for H, N, C, O, Cl, F, S, P, Si, Br, B and I. All other element/facet combinations intentionally remain unknown until reviewed against sources; starter-set membership is not scientific evidence.

Added `molecular_lab/chemistry/research_facets.py` and exported APIs: `research_facet_names()`, `get_element_research_facets(symbol)`, `get_elements_by_research_facet(facet, statuses=...)`, and `get_research_facet_definitions()`. Added `tests/test_chemistry_research_facets.py` for coverage, evidence, independence, unknown semantics and defensive copies. Commits: dataset `ca707144d67c53a70ad15d044eec9fd01d5ea318`, API `7955dc2e27b239cb590d96777bf6f4c2b7434814`, tests `83ba65ff1ae96362f218f2d00fd64bd5be6ac2e9`, exports `81d31ce1a6e4c38d926e3f5fedf61d17ac9a68bb`. The typed evidence/source validation and expanded data/API tests passed CI: 486 passed, 5 skipped with RDKit and 481 passed, 10 skipped without RDKit (run 47012486435); the new COD structure and bundled pseudopotential tests are included. MATLIB-01 schema, API, typed evidence/source validation and initial source-backed evidence set are implemented; further evidence enrichment can continue as the library grows; a periodic-element research browser, facet/status filters and clickable source citations are integrated into Material Discovery. The selector always contains all 118 elements, including unreviewed ones.

## MATLIB-02A — Shared silicon and elemental structures (verified)

In addition to the shared Si-I primitive cell, eight COD/CC0 elemental references are bundled: alpha-Fe bcc, Al fcc, Cu fcc, Mg hcp, Zn hcp, Au fcc, Ag fcc and diamond C. Each is normalized to a complete conventional cell, with the COD record ID and Wyckoff (1963) attribution retained. The historical source records do not state measurement temperature; this uncertainty is explicit in each structure file.

Added the reusable two-site primitive diamond-Si structure at `molecular_lab/materials/data/structures/si_diamond_primitive.json` and shared loader `molecular_lab/materials/silicon.py`; QE, GPAW and convergence examples use the shared builder. Real QE fat-band and GPAW SCF Actions passed (runs 47007501783 and 47007502295). The QE PBE UPF is now bundled under GPL-2.0-or-later with its license text and third-party notice. The exact local file is SHA-256/size-pinned and used by the real QE 7.6 fat-band CI workflow. GPAW's PAW setup package remains separately installed.

## Materials-library policy and agreed work order

All 118 elements remain selectable. Natural occurrence is optional provenance, not a discovery gate. No binary or mutually exclusive eligibility class is permitted. MATLIB-01 through MATLIB-08 initial baseline is complete; next close all remaining items in §6 “Next milestones after fat-band execution”; only then begin “Discovery modes”, including large-system workflows.


## 0. Historical hand-off baseline and current state

The earlier catalog regression baseline was Python + RDKit 463 passed/4 skipped, Python without RDKit 458 passed/9 skipped, and Qt/OpenGL smoke passed (Actions 47002797323 and 47002797283). It has since been superseded by the newer verified baseline recorded at the top of this document: Python 470/465 passed, Qt smoke 7 passed, and real QE/GPAW silicon workflows passed.

The original inventory and implementation plan remain in:
- `docs/MATERIALS_LIBRARY_PLAN.md` — MATLIB-00 through MATLIB-08 and release completion gate.
- `docs/MATERIALS_LIBRARY_INVENTORY.md` — bundled-data audit and implementation checkpoints.
- `ui/ROADMAP.md` — UI and MATLIB progress.

The earlier proposal to classify elements by natural occurrence or a single discovery-relevance flag is superseded and must not be revived. The current model has independent evidence-backed facets; unknown is not negative, and all 118 elements remain selectable. The shared silicon structure and loader are implemented. Current MATLIB-01 facet implementation and CI state are recorded in the authoritative hand-off at the top of this document.


**Project:** Molecular Lab  
**Repository:** [benimprojem/MolecularLab](https://github.com/benimprojem/MolecularLab)  
**Status date:** 2026-12-03  
**Document role:** Canonical cross-chat progress record  
**Current workstream:** Periodic electronic structure → QE/Wannier90 Bloch overlaps and overlap-based band tracking

> This file is the hand-off point between separate Molecular Lab conversation areas. Before starting work in a new conversation, read this document and inspect the latest repository state. Update this file whenever a meaningful feature, limitation, test result, or next milestone changes.

## 1. Current project overview

Molecular Lab is an early-stage computational chemistry and materials-science application. It is being developed in independent but connected workstreams:

1. Chemical identity, formula parsing, molecular graphs and candidate generation.
2. Molecular geometry and future molecular quantum-chemistry workflows.
3. Crystal structures, defects and periodic material models.
4. DFT execution through Quantum ESPRESSO (QE) and GPAW.
5. Electronic structure: bands, band gaps, DOS, PDOS and fat bands.
6. Material response and screening: optical, magnetic and electrical properties.
7. Metamaterials and multi-physics material design.
8. Future user interface, calculation management and visualization.

The repository is a research/prototype codebase. A feature being implemented or passing mocked tests does not imply that a real scientific calculation has been run or experimentally validated.

## 2. Current capability matrix (authoritative; 2026-12-07)

| Workstream | Current state | Evidence / boundary |
|---|---|---|
| Element identity, formula parsing and research facets | Implemented foundation | 118 elements; independent evidence-backed facets; unknown is not negative |
| Composition enumeration and diagnostics | Bounded prototype | Deterministic/lazy enumeration and advisory chemistry diagnostics |
| Molecular graph generation | Restricted prototype | Neutral H/C/N/O/F/Cl; bounded acyclic, unicyclic and registered fused-benzenoid templates; not general chemistry |
| Molecular conformers | Optional implemented feature | RDKit ETKDGv3 and classical force fields; not quantum optimization |
| Forward discovery | Integrated bounded prototype | Composition → diagnostics → reference lookup → restricted graph proposals; no general geometry/energy/stability |
| Inverse discovery | Not implemented | Requirements and candidate dimensions documented only |
| Crystal structures and defects | Structural foundation | Cells/sites, diagonal supercells and explicit point-defect materialization; no defect relaxation/formation energies |
| Materials library | Initial offline baseline complete | 14 records, 21-file manifest, source/license/checksum validation, overlays and discovery filters |
| QE periodic DFT | Working prototype | SCF/RELAX/VC_RELAX, BANDS, total DOS, atom/orbital PDOS, collinear spin BANDS/fat bands; QE process-tree cancellation |
| GPAW periodic DFT | Working prototype | SCF/RELAX/VC_RELAX, BANDS, total DOS, atom/orbital PDOS and collinear spin channels; real Si/alpha-Fe references |
| Fat-band analysis | Implemented prototype, real QE validated | Raw weights, filters, plot data, SVG and Qt viewer; solver-produced overlap continuity remains experimental |
| Full-zone mesh/interpolation | Analysis baseline | Explicit 3-D mesh, periodic trilinear interpolation and real GPAW full-zone reference |
| Effective mass / Fermi surface | Bounded analysis prototype | Local finite-difference tensor and marching tetrahedra; Al 8³–24³ series remains mesh-sensitive, not converged |
| Molecular quantum chemistry | Initial real references | GPAW H2 singlet; QE H2 singlet and O2 triplet; fixed-geometry convergence diagnostics |
| Molecular orbitals | Data export baseline | GPAW pseudo-wavefunction cube; no orbital projection or integrated UI visualization |
| Vibrations / IR | Initial baseline | Harmonic finite-difference modes; real H2 smoke; activity relative, not calibrated km/mol |
| Optical response | Initial baseline | Real GPAW Casida TDDFT Na2 spectrum; convergence outstanding |
| Magnetic/electrical/optical response | Data contracts plus narrow examples | General backend-connected response/transport solvers not implemented |
| Job management | Partial execution controls | Persistent queue, worker, artifacts, queued cancellation, QE process-tree cancellation; one active DFT job |
| Production execution | Not implemented | GPAW interruption, configurable resource budgets, checkpoint/restart, crash recovery and MPI/distributed execution absent |
| Desktop UI | Useful prototype | Project/structure/setup/jobs/results/discovery; candidate preview, recipe inspection and safe structure hand-off implemented; Fermi mesh viewer available |
| Large systems / macromolecules | Roadmap only | Fragment, polymer and biomolecular workflows not implemented |
| Experimental validation | Not performed | No computed property is presented as measured |

The current hand-off at the top of this file and the refreshed project audit are authoritative. Dated sections below preserve implementation history and may contain older status snapshots; do not use them to override this matrix.
## 3. Latest completed work

### QE fat-band foundation

Files added:

- `molecular_lab/calculations/qe_projection.py`
  - Parses newer `EIGENSTATES/PROJS/ATOMIC_WFC` and legacy `PROJECTIONS/K-POINT.N/(SPIN.N)/ATMWFC.N` XML layouts.
  - Retains complex projection coefficients and raw `|c|²` weights.
  - Maps QE atomic-wavefunction indices to atom, element and angular-momentum metadata from `projwfc.x` standard output.
  - Rejects unsupported spinor/four-component input explicitly.

- `molecular_lab/calculations/fatband.py`
  - Defines atom/orbital-resolved contributions and spin-resolved fat-band points/datasets.
  - Joins projections to band energies by k-point order, band index and spin.
  - Retains raw weights; it does not silently normalize them.

- `tests/test_qe_projection.py`
  - Covers new and legacy XML layouts, complex coefficients, spin channels, malformed inputs and band/projection joining.

- `docs/FAT_BANDS.md`
  - Describes data sources, mathematical weights, index conventions and scientific limitations.

Also updated `molecular_lab/calculations/__init__.py`, `docs/ELECTRONIC_STRUCTURE.md` and `README.md`.

**Validation status:** Latest GitHub Actions run passed on commit `bb38b9fde288bbbbebcc28ad5bdefaf76d594b88` (274 passed, 1 skipped with RDKit; 269 passed, 6 skipped without RDKit). The run includes a regression test proving stale `atomic_proj.xml` is not reused. No real QE calculation has been run.

## 4. Important technical decisions and cautions

- PDOS and fat bands are different data products. PDOS is energy-resolved and summed/broadened over k-points; fat bands retain the individual band and k-point identity.
- Projection weights are pseudopotential/projector-dependent quantities, not unique experimental observables.
- Preserve raw projection weights. Any display normalization must be a separate derived value.
- Projection and energy records must originate from the same saved QE calculation and identical k-point ordering.
- Band crossings require care: `bands.x` may reorder eigenvalue curves. Do not blindly attach raw `projwfc.x` state weights to a reordered band index. Prefer the original QE eigenstate identity/energy sequence for the fat-band join, and keep the conventional `.gnu` band plot as a separate representation.
- QE's `atomic_proj.xml` contains the per-state projection coefficients. The XML is written under the calculation save directory; `lwrite_overlaps` concerns optional overlap-matrix output and is not the switch that enables the projection coefficients.
- The current parser handles scalar/collinear spin channels but explicitly does not implement non-collinear spinor projections or fully relativistic j-resolved metadata.
- No automated test result should be described as a real QE run.

## 5. Completed milestone: QE fat-band execution pipeline

**Goal achieved at prototype level:** A single BANDS request can return both conventional band data and atom/orbital-resolved fat-band data.

Implemented sequence:

1. Reuse the existing QE SCF stage.
2. Run `pw.x` BANDS on the structured high-symmetry path.
3. Run `bands.x` and parse the conventional `.gnu` result.
4. Run `projwfc.x` on the same saved BANDS wavefunctions when `DFTOutput.FAT_BAND_STRUCTURE` is requested.
5. Read `atomic_proj.xml` from `tmp/molecular_lab.save`.
6. Parse the original QE eigenstate energies from `projwfc.x` output.
7. Reconstruct fractional k-point coordinates from the exact input `BandPath`; do not infer units from QE's printed k-vector.
8. Join raw projection weights to original eigenstate energies and return `DFTExecutionResult.fat_band_structure`.
9. Reject mismatched band/k-point dimensions and missing projection XML.
10. Clear stale `.gnu` and `atomic_proj.xml` outputs before rerunning stages, preventing accidental reuse of old calculation data.

The conventional `band_structure` remains based on `bands.x`. Fat-band energies retain original `pw.x` state ordering so projection weights are not silently attached to reordered band indices at crossings.

**Validation update:** Real QE 7.6 silicon fat-band execution with the bundled UPF passed; a separate real QE overlap-reordering attempt failed on this smoke case and remains experimental/off by default. Advisory projection-character tracking ran on the real dataset and flagged ambiguous points. Real GPAW 26.11.0 silicon SCF and Qt/OpenGL interactive plot tests also passed.

## 6. Next milestones after fat-band execution

### Electronic-structure sequence

**Dispatch and real-reference update (2026-12-03):** Fixed the public `execute_dft_calculation("gpaw", ...)` BANDS dispatch and added regression coverage. Python CI passed on `bae7b3a8cc69a3560b7087d656fcf7a5e1ce91f1` (529 passed/6 skipped with RDKit; 513 passed/12 skipped without); Qt/OpenGL passed on run 47146461082. The real GPAW run [47148022462](https://github.com/benimprojem/MolecularLab/actions/runs/47148022462) passed Si SCF, total DOS and BANDS after correcting the reference shape assertion; it produced 19 band-path points and 8 bands/channel. The BANDS real-reference item is now closed for the smoke-test level, not for scientific convergence or magnetic validation. GPAW atom/orbital PDOS extraction was added to the DOS execution path, including spin channels, angular components and a JSON reference manifest. An initial CI run caught a missing `PROJECTED_DOS` allowance in the backend-neutral execution contract; that contract and its outdated rejection test were corrected. Python CI passed on commit `58f9cbafef76fe941178e27c6370c1718936319c` (529 passed/6 skipped with RDKit; 513 passed/12 skipped without). The real GPAW PDOS run 47151019774 completed successfully and its artifact was inspected: 401 grid points, 8 atom/shell records, finite nonnegative values, explicit units and provenance. This closes the real-reference PDOS smoke-validation item (not a convergence or projection-completeness claim).


- [x] Complete QE fat-band execution integration with synthetic/mocked workflow tests.
- [x] Verify parser and workflow against real QE 7.6 and the bundled silicon reference crystal (run 47016245206).
- [x] Add plot-ready fat-band data export, grouping, filters and display-only normalization.
- [x] Add a dependency-free static SVG renderer for fat-band plots.
- [x] Select Qt/PySide6 and add an interactive SVG plot viewer with wheel zoom, drag-to-pan and zoom/reset controls (20 Qt tests passed, run 47016285561).
- [x] Add atom, element and orbital filters to plot-data preparation.
- [x] Add explicit display-only normalization options without modifying raw weights.
- [x] Add advisory projection-character tracking and serialize a real silicon reference artifact (76 track points; 22 flagged ambiguous; run 47016245206).
- [ ] Validate exact band-crossing eigenstate continuity with solver-produced wavefunction-overlap reference cases. Added `match_bands_by_wavefunction_overlap()` as a solver-neutral, one-to-one maximum-overlap assignment primitive; synthetic crossing/degeneracy/invalid-input tests are added in commit `03c3195f79f1a103dd90b8378f25d4a9e0bdf7de`. This validates assignment behavior only, not real wavefunction overlap acquisition. QE 7.6 overlap reordering failed on the silicon smoke case (bands reported too far apart), so solver integration remains experimental and disabled by default.
- [x] Add collinear spin-polarized BANDS and spin-resolved fat-band channels in QE 7.6. Separate `bands.x` spin_component=1/2 runs and original projwfc eigenvalues are joined by spin; real silicon spin-channel pipeline passed (run 47048486183).
  - [x] Validate magnetic spin splitting at real-reference smoke level on ferromagnetic alpha-Fe bcc with GPAW 26.11.0. Explicit 2.2 μB/site initial moments converged in 17 SCF iterations; final total moment 4.199052 μB/cell and local moments 2.145468/2.145466 μB; two spin channels showed maximum same-index band-energy difference 2.744074 eV. CI run [47157283715](https://github.com/benimprojem/MolecularLab/actions/runs/47157283715) passed and artifact 15750219043 was inspected. This validates a seeded ferromagnetic smoke case, not magnetic ground-state ordering, moment convergence, or a converged material prediction. QE 7.6 `bands.x` still rejects constrained `tot_magnetization` for spin BANDS.
- [ ] Add GPAW BANDS / DOS / projection capabilities where the backend supports them.
  - [x] Implement GPAW total DOS post-processing for non-spin and spin-polarized calculations using the installed DOSCalculator API; energy grid, Fermi level, width and channel units are explicit.
  - [x] Validate total DOS against real GPAW 26.11.0 silicon PBE output (401-point grid; Fermi level 5.661276 eV; run 47046763244).
  - [x] Implement explicit fractional BandPath sampling and fixed-density GPAW BANDS extraction with shared energy/channel normalization; synthetic spin-channel tests pass.
  - [x] Validate real GPAW silicon BANDS on run 47148022462 (19 path points, 8 bands/channel; smoke-level validation only).
  - [x] Implement GPAW atom/orbital PDOS extraction with spin and m-resolved angular components; synthetic tests and real silicon reference workflow added.
  - [x] Validate real GPAW silicon atom/orbital PDOS and confirm manifest/units in CI (run 47151019774; artifact 15749010621; 401-point grid, 8 atom/shell records).
- [x] Add k-resolved atomic projection support for collinear QE calculations. The existing `qe_projection.py` parser reads both legacy `PROJECTIONS/K-POINT.N` and newer `EIGENSTATES/PROJS` layouts, retaining complex amplitudes and raw weights per spin/k-point/band/projector; it validates complete coefficient grids and k-point sequence alignment. This is distinct from the DOS projection path.
- [ ] Add fully relativistic/non-collinear spinor projection support. The current parser explicitly rejects QE `NUMBER_OF_SPIN_COMPONENTS=4`; spinor coefficients, j-resolved metadata, and spinor-aware visualization/analysis need a dedicated contract and real solver reference.
- [ ] Add effective-mass and Fermi-surface analysis only after sampling/interpolation contracts are defined.
  - [x] Define BandStructureMesh as a separate full 3-D regular reciprocal-space dataset: grid shape, fractional shift, explicit reciprocal basis in Å⁻¹, per-point weights, periodicity, spin-resolved band arrays, and deterministic k-point flattening/index conventions. This deliberately does not reinterpret a high-symmetry BandStructureData path as a 3-D mesh. Synthetic contract tests cover shifted grids, weights, spin channels, dimensions, singular reciprocal bases and index validation (commits d5321f09fe98ab16e7d06d95c175e1bdad801bc5, b6e0feada826eb82cc1c88ef80c860c22a699337).
  - [x] Implement local effective-mass tensor extraction at sampled 3-D band extrema using periodic central differences, the explicit reciprocal-lattice metric, and eV·Å² to electron-mass conversion. Supports electron minima and hole maxima, spin channels and anisotropic principal masses; synthetic parabolic-dispersion tests verify isotropic/anisotropic results and reject non-extrema/undersampled meshes (commits 21b73e64427e13f8accbccd7c392b367847adf62, a63e5c897954fcf383f53814463427cb10fd08a9). This is a local finite-difference estimate, not yet a converged or interpolated material property.
  - [x] Add periodic trilinear interpolation on the explicit fractional mesh, including shifted-grid handling and reciprocal-cell wrapping; synthetic tests cover grid values, weighted vertices, wrap boundaries and invalid channels/bands. Validate against real QE/GPAW uniform-mesh data before relying on it for production analysis.
  - [x] Synthetic mesh/effective-mass/interpolation suite passed on commit ae24f5425263f316a6b7512c408e36b6ac1d0596: 553 passed, 6 skipped with RDKit; 539 passed, 12 skipped without RDKit. Real GPAW full-zone 4×4×4 reference workflow passed on commit `bf7be76372c2a82a9f2d8831574e7b2c69378adf`, run [47165222398](https://github.com/benimprojem/MolecularLab/actions/runs/47165222398). GPAW 26.11.0 PBE SCF converged in 10 iterations; the artifact contains 64 full-zone k-points, 8 bands and normalized weights (sum=1.0). Interpolation reproduces a raw mesh vertex exactly (0.0 eV absolute error) and gives identical results for periodic-equivalent coordinates (0.0 eV absolute error). This is a real uniform-mesh sampling/interpolation smoke validation, not a mesh-convergence study or a converged effective-mass/Fermi-surface result. The H2 molecular GPAW artifact from run [47169906457](https://github.com/benimprojem/MolecularLab/actions/runs/47169906457), artifact 15757806698, was inspected: PBE/LCAO-DZP converged in 7 SCF iterations and 4 BFGS steps; bond distance 0.77764271 Å and max force 0.00512841 eV/Å. The artifact contains spin-channel Kohn-Sham eigenvalues and occupations only, not real-space wavefunctions or orbital projections. Latest Python CI passed: 553 passed/6 skipped with RDKit and 539 passed/12 skipped without RDKit (run 47165222443); Qt/OpenGL smoke passed (run 47165222565).
  - [x] Validate interpolation and periodic-boundary behavior on a real GPAW uniform-mesh reference before Fermi-surface extraction (run 47165222398; artifact 15755976973 inspected).
  - [x] Complete the initial Fermi-surface data-extraction baseline using the validated full-zone mesh/interpolation contract; path-only band data remains unsupported. The bounded first slice is the analysis/data API, not a material-validated feature.
  - [x] Implement periodic marching-tetrahedra extraction for one selected spin channel/band and Fermi energy, returning triangular surfaces in fractional reciprocal coordinates. Synthetic tests cover non-empty/out-of-range surfaces, independent spin channels, periodic seam coordinates and invalid inputs. Python CI passed on commit `4af86976b172dc9ecaf4d1023af313962dd5c3b4` (561 passed/6 skipped with RDKit; 547 passed/12 skipped without RDKit); Qt/OpenGL smoke passed (20 tests, run 47166962947). This is a piecewise-linear visualization mesh, not a plane-wave/Wannier interpolant; band crossings are not tracked and vertices are not welded.
  - [ ] Deferred follow-up: interactive Qt/OpenGL 3-D rendering, a real metallic solver reference, mesh-density convergence and band-identity validation. Until these are complete, no material Fermi surface is claimed.

### Broader project sequence

- [x] Add backend-neutral molecular Cartesian geometry plus optional RDKit ETKDGv3 conformer generation and MMFF94s/MMFF94/UFF minimization. Deterministic seed, explicit force-field energy units and unsupported spin/charge cases are reported; not a quantum-chemistry geometry optimization.
- [ ] Molecular optimization and force-field / quantum-chemistry backend integration.
  - [x] Optional RDKit classical force-field conformer minimization and finite-molecule ASE conversion with charge/spin/bond metadata.
  - [x] Add an initial GPAW finite-molecule execution API for LCAO energy/force evaluation and ASE BFGS geometry relaxation. Charge and spin multiplicity are mandatory and checked against the molecular electron count; SCF convergence is kept separate from geometry convergence. Initial moments are distributed uniformly as a starting guess, not asserted as chemically correct.
  - [x] Validate the GPAW molecular adapter on a real H2 PBE/LCAO relaxation and inspect artifact 15757806698 from run [47169906457](https://github.com/benimprojem/MolecularLab/actions/runs/47169906457). GPAW 26.11.0 converged SCF in 7 iterations and BFGS geometry in 4 steps; total energy -6.4767789234 eV, relaxed H–H distance 0.77764271 Å, maximum force 0.00512841 eV/Å (target 0.05 eV/Å). The manifest stores the restricted Kohn-Sham eigenvalues and occupations. It does not store real-space orbital wavefunctions, cube grids or atom/orbital projections. This closes only the neutral singlet H2 smoke reference; it is not basis/vacuum convergence or validation of charged/open-shell molecules.
  - [x] Add an initial Quantum ESPRESSO isolated-molecule input-preparation API: centered cubic vacuum cell, Gamma-only sampling, Martyna–Tuckerman correction, fixed occupations, charge and collinear multiplicity mapping, plus SCF/RELAX deck generation. Synthetic input-deck tests cover neutral singlet, H2+ doublet, O2 triplet, relaxation thresholds, parity, pseudopotential requirements and unsafe paths. Python CI on commit `9ca712fd26a124eab23a615b7d8dc76ec2c2f3b6` passed (576/6 with RDKit; 562/12 without). This is deck-generation evidence only.
  - [x] Execute and inspect the first real QE 7.6 isolated H2 PBE/USPP RELAX reference (run [47171458132](https://github.com/benimprojem/MolecularLab/actions/runs/47171458132), artifact 15758936868). The Debian SSSP 1.3.0 PBE H USPP (`H.pbe-rrkjus_psl.1.0.0.UPF`, 227296 bytes, SHA-256 `27f8a7e87851d59a2698237d6ab4578d62950640f4f175781b015a0ce731f962`) was header-checked and recorded. QE 7.6 reports SCF convergence and BFGS convergence in 6 SCF cycles/5 ionic steps; total energy -31.7450196053 eV, H-H distance 0.75035031 Å, maximum force 0.00020980 eV/Å. This closes only the neutral singlet H2 smoke reference.\n  - [x] Extend QE molecular real references to a neutral open-shell system: triplet O2 PBE/PAW RELAX passed on run [47182688079](https://github.com/benimprojem/MolecularLab/actions/runs/47182688079), artifact 15765018001. Inspected manifest: SCF/BFGS converged, O–O 1.22161650 Å, total moment 2.00 μB, maximum force 0.00231965 eV/Å, total energy -1129.89882859 eV. O UPF (SSSP 1.3.0 PBE / PSlibrary 0.1 PAW) is 930566 bytes and SHA-256 7c4b6ed541f83d0afdf5c1d3a8c611340f073f3e2b11e95b7963bb2ee26929aa; the real workflow now pins it. Charged-molecule references, like-for-like cross-backend comparisons, and molecular cutoff/vacuum convergence remain deferred. Absolute QE/GPAW total energies are not directly comparable across different USPP/PAW references.
  - Python CI on commit `012429c8c7180ca99c8dd959e4c51a0dfe7500ec`: 568 passed/6 skipped with RDKit and 554 passed/12 skipped without RDKit (run 47167703164). The real GPAW H2 workflow passed on commit `37e1a77ffe31552de94955fb7a3628afebec0dfe` (run 47167643668); artifact 15756118989 was inspected: 7 SCF iterations, 4 BFGS steps, -6.4767789234 eV, 0.77764271 Å H–H, and 0.00512841 eV/Å maximum force. This is neutral singlet H2 smoke evidence only. The initial QE molecular input-deck API and tests were added; latest Python CI is recorded above.
- [x] Initial molecular orbital, vibrational and optical spectra workflows (real neutral H2/Na2 smoke references); calibrated IR intensity and spectrum convergence remain open.
  - [x] Add spin-resolved molecular Kohn–Sham eigenvalues/occupations and real-space GPAW pseudo-wavefunction cube export. Inspected real H2 artifact 15757777611 from run [47171337731](https://github.com/benimprojem/MolecularLab/actions/runs/47171337731): 7 SCF iterations, 4 BFGS steps, occupied band 0 and unoccupied band 1 exported as finite 48×48×56 cube grids. These are PAW pseudo-wavefunctions, not all-electron orbitals or atom/orbital projections; spatial visualization and projection UI remain open.
  - [x] Add a backend-neutral harmonic vibrational-analysis API: central finite-difference Cartesian force Hessian, mass-weighted normal modes, real/zero/imaginary mode classification, and optional finite-difference dipole derivative activity. Synthetic harmonic/unstable-mode tests are included. The reported dipole-derived activity is explicitly a relative Debye²/(amu·Å²) quantity, not a standardized km/mol IR intensity. Python CI on commit `e415590903d98d59aefbf2b344fc676ec928a089` passed: 584 passed/6 skipped with RDKit and 563 passed/13 skipped without RDKit (run 47171252675).\n  - [x] Validate the H2 vibrational smoke path with real GPAW 26.11.0 (run [47180667346](https://github.com/benimprojem/MolecularLab/actions/runs/47180667346), artifact 15760534634). The first run without rigid-body projection showed spurious external modes; the analysis now projects out mass-weighted translations/rotations before diagonalization. The corrected real result contains exactly one H2 vibrational mode at 4227.58385 cm^-1; its relative dipole-derivative activity is 2.44776e-6 Debye²/(amu·Å²), consistent with near-zero IR activity for homonuclear H2. This closes the implementation/real-smoke check only; displacement, basis and vacuum convergence remain open.\n  - [ ] Add calibrated IR intensities and broadened IR spectra; current API only returns a relative dipole-derivative activity when a dipole evaluator is supplied.
  - [x] Add an initial GPAW linear-response TDDFT (Casida) Na2 optical absorption example and real-solver CI step. The spectrum is calculated from excited-state response, not inferred from the Kohn–Sham gap. The real GPAW 26.11.0 run passed on [47180667346](https://github.com/benimprojem/MolecularLab/actions/runs/47180667346), artifact 15760534634; excitation/basis/vacuum/broadening convergence remains open.
- [x] Add diagonal supercell generation and explicit vacancy, substitution/dopant, antisite and interstitial materialization with site/charge validation and provenance notes. Arbitrary supercell matrices, defect enumeration/relaxation and symmetry re-determination remain future extensions.
- [x] Add calculation provenance snapshots, persistent JSON job records, output artifact indexing and queued-job cancellation.
- [ ] Add bounded scheduling/resource limits and cancellation of an already-running external solver process.
- [x] Build the Qt results workspace for bands/DOS/PDOS/fat-band SVGs and multi-job result comparison; interactive zoom/pan is enabled.
- [x] Define response datasets with explicit solver provenance, units, convergence metadata and evidence records.
- [ ] Connect optical, magnetic and electrical response datasets to real backend calculations; current response module is a validated data schema, not a solver.
- [x] Add real QE 7.6 and GPAW 26.11.0 silicon reference workflows and record their input/settings/provenance; QE convergence settings are captured in the convergence workflow.
- [ ] Expand beyond the silicon reference to a reproducible cross-material/cross-backend benchmark matrix.

### Molecular spectra real-reference update (2026-12-03)

The corrected GPAW 26.11.0 real workflow [47180667346](https://github.com/benimprojem/MolecularLab/actions/runs/47180667346), artifact 15760534634, completed successfully. H2 vibration analysis now projects out rigid translations/rotations and returns one stretching mode at 4227.58385 cm^-1 with relative dipole activity 2.44776e-6 Debye^2/(amu*angstrom^2), near zero as expected for homonuclear H2. Na2 Casida TDDFT produced a finite 161-point, 0–8 eV spectrum (maximum signal 3.4343908). These are real solver smoke references; systematic displacement/basis/vacuum/unoccupied-state/broadening convergence and calibrated IR intensity remain open.

Rigid-body projection implementation and its regression test passed Python CI on commit 6439ca4092cededd9790d815b50c28c7cbfc321f: 585 passed/6 skipped with RDKit and 571 passed/12 skipped without RDKit (run 47180696030). Desktop UI smoke passed on the same commit (run 47180696016).

### QE open-shell molecular reference (2026-12-03)

The real QE 7.6 triplet O2 workflow passed: [run 47182688079](https://github.com/benimprojem/MolecularLab/actions/runs/47182688079), artifact 15765018001. The inspected manifest records neutral charge, multiplicity 3, PBE/PAW, 60/240 Ry cutoffs, 8 Å vacuum, SCF and BFGS convergence, total energy -1129.8988285862 eV, O–O distance 1.2216164994 Å, maximum force 0.0023196493 eV/Å and total magnetization 2.00 μB. The O UPF file is 930566 bytes with SHA-256 7c4b6ed541f83d0afdf5c1d3a8c611340f073f3e2b11e95b7963bb2ee26929aa; the workflow now verifies this exact checksum before execution. This closes the neutral open-shell QE smoke-reference item only. Charged molecules and convergence/cross-backend studies remain deferred.

### Section 6 progress update (2026-12-03)

The first two broader milestones have been implemented with bounded scope:
molecular 3D conformer generation is an optional RDKit feature (ETKDGv3 plus
MMFF94s/MMFF94/UFF), and crystal geometry supports diagonal supercells and
explicit point-defect materialization. These functions preserve source
structures and record method/limitations; they do not imply chemical
stability, solver relaxation or defect formation-energy predictions.

Verified latest full Python test matrix on commit
`b85d05334511e94d129e91d1783fb9937bf926bc`:
**509 passed, 5 skipped** with RDKit and **504 passed, 10 skipped** without
RDKit. Desktop UI smoke also passed on this commit.


Latest full Python test commit `c0f979f87a70318f3ff64954b6e69f41770a4898` passed:
**525 passed, 6 skipped** with RDKit and **511 passed, 12 skipped** without
RDKit ([run 47048512857](https://github.com/benimprojem/MolecularLab/actions/runs/47048512857)).
Real QE 7.6 spin-resolved fat-band pipeline passed on run
[47048486183](https://github.com/benimprojem/MolecularLab/actions/runs/47048486183), in addition to the non-spin reference.
Real GPAW 26.11.0 silicon total DOS also passed on run
[47046763244](https://github.com/benimprojem/MolecularLab/actions/runs/47046763244):
401 energy points, Fermi level 5.661276 eV, absolute energy grid.
The added ASE molecular bridge is data conversion only; it does not claim a
calculator-backed molecular optimization.

### §6 disposition and hand-off boundary (2026-12-03)

The §6 implementation sequence is now closed at the agreed prototype/smoke-validation scope. Completed items include real QE/GPAW electronic-structure references, collinear spin channels, full-zone mesh/interpolation and bounded Fermi-surface extraction APIs, molecular conformer/defect foundations, QE/GPAW molecular smoke workflows, H2 vibrational and Na2 optical smoke references, and the Qt results workspace. The following are explicitly **deferred**, not represented as implemented or scientifically validated: solver-produced wavefunction-overlap continuity at crossings; fully relativistic/non-collinear spinor projections; effective-mass and Fermi-surface convergence plus real metallic reference and 3-D UI; charged-molecule real references; calibrated absolute IR intensities and converged spectra; orbital/mode visualization; running-process cancellation/resource-aware scheduling; connecting optical/magnetic/electrical response datasets to production solvers; cross-material/cross-backend benchmark expansion; and defect enumeration/relaxation/formation energies. These are carried into the comprehensive project audit and the next prioritized roadmap. No further feature expansion should be added to §6; proceed to the project-wide audit.

## 7. Test and validation record

Latest completed full Python suite:

- RDKit-enabled suite: **496 passed, 5 skipped** — run [47016285554](https://github.com/benimprojem/MolecularLab/actions/runs/47016285554).
- Without RDKit: **491 passed, 10 skipped** — same run.
- Qt/OpenGL suite, including interactive result plots and material filters: **20 passed** — run [47016285561](https://github.com/benimprojem/MolecularLab/actions/runs/47016285561).
- Real QE 7.6 fat-band plus advisory character-tracking artifact: run [47016245206](https://github.com/benimprojem/MolecularLab/actions/runs/47016245206).
- Real QE silicon convergence using the bundled UPF: run [47015920097](https://github.com/benimprojem/MolecularLab/actions/runs/47015920097).
- Real GPAW 26.11.0 silicon SCF: run [47012445359](https://github.com/benimprojem/MolecularLab/actions/runs/47012445359).

The QE real-data tracking artifact contains 76 points (19 k-points × 4 bands), with 22 ambiguous matches explicitly flagged. QE 7.6 overlap-based band reordering failed on this low-band-count silicon smoke case and remains experimental/off by default; this does not invalidate the separate projection-character advisory tracker.

Validation levels must be recorded separately:

1. Static/code review.
2. Unit tests with synthetic or mocked QE output.
3. GitHub Actions CI.
4. Real QE/GPAW execution with identified software version and input files.
5. Scientific convergence checks.
6. Experimental comparison, if available.

## 8. Cross-chat hand-off protocol

At the beginning of each new Molecular Lab conversation:

1. Confirm the repository is `benimprojem/MolecularLab`.
2. Read this `docs/PROJECT_STATUS.md` file from the current default branch.
3. Check the latest commits and relevant source/tests before editing.
4. Continue only the active milestone unless the user explicitly changes workstream.
5. Do not recreate files that already exist.
6. After a meaningful change, update this report with:
   - completed work,
   - files changed,
   - test/validation result,
   - remaining limitations,
   - exact next step.
7. Update the README only when the user-facing project capability/status materially changes.

**Documentation update (2026-10-30):** `docs/FAT_BANDS.md` now includes an end-to-end Python example showing the opt-in QE fat-band execution request, retrieval of `result.fat_band_structure`, plot-data preparation using the same `BandPath` and direct lattice vectors, and writing the self-contained SVG output. The example is illustrative and is not a validated material input deck. The latest status-report commit `dc0d8566a6734c66b2dc540c907ba3f892b0974e` also has a successful GitHub Actions run: https://github.com/benimprojem/MolecularLab/actions/runs/41091772699. The latest full code-test run remains the successful 280 passed / 1 skipped RDKit-enabled run recorded above.

**Example hardening (2026-10-30):** The end-to-end usage snippet now creates its QE working directory before calling the execution API, matching the runner's existing-directory contract. **Active hand-off point:** Validate the complete flow against a real QE reference calculation, then design the interactive fat-band UI. The plot-data layer, static SVG renderer and usage documentation are implemented; automated tests remain synthetic/mocked. Continue from `DFTExecutionResult.fat_band_structure`, `prepare_fatband_plot_data` and `render_fatband_svg`. Do not restart the parser, execution pipeline, chemical graph, crystal foundation or PDOS implementation from scratch.


## 9. Real QE validation preparation (2026-10-30)

- Added optional `DFTCalculationSettings.charge_density_cutoff` with type and
  lower-bound validation against `energy_cutoff`.
- QE input generation now emits `ecutrho` in Ry when explicitly supplied;
  it does not invent a pseudopotential-dependent default.
- Added tests for `ecutrho` emission and invalid lower values.
- Added `examples/qe_silicon_fatbands.py`: a real-solver smoke-test entry point
  using a primitive diamond silicon cell, caller-supplied PBE UPF/cutoffs,
  SCF → BANDS → `bands.x` → `projwfc.x` → SVG.
- Added `docs/QE_REFERENCE_VALIDATION.md` with setup, run command, provenance
  capture and convergence requirements.
- The smoke-test path is deliberately short (Γ-X-L-Γ); it verifies the
  workflow, not a complete publication-quality band path.
- No actual QE solver run has been performed by this change. Real execution,
  output inspection and convergence remain pending.

**Next exact step:** Run the silicon example in an environment with QE/ASE and
a licensed, identified PBE silicon UPF; capture the solver version, UPF hash,
cutoffs, k-mesh, output files and convergence evidence before marking the
real-QE validation milestone complete.


**CI update (2026-10-30):** The QE charge-density cutoff changes and the
silicon example are covered by the latest successful GitHub Actions run:
[run 41096358524](https://github.com/benimprojem/MolecularLab/actions/runs/41096358524),
commit `436ad12b69ca5412b64c812d3a4ba875f26755f1`. Both RDKit-enabled and
no-RDKit jobs passed. The new example test imports the script and verifies the
primitive diamond silicon cell builder. The real QE solver itself remains
unrun.


## 10. QE smoke-test provenance hardening (2026-10-30)

- The silicon example now writes `results/run_manifest.json` with QE result
  status/version/return code, energy, cell and atomic coordinates, pseudopotential
  source/license/family/SHA-256, cutoff values, SCF mesh and exact band-path
  vertices.
- Captures the execution result's stdout and stderr into separate files beside
  the SVG, including when the solver workflow returns a failure status.
- Added an optional pseudopotential license argument so the run record can
  preserve provenance/usage terms.
- Extracted the silicon smoke-test path builder and added tests for its
  fractional reciprocal coordinates, labels, sample count and invalid sampling.
- Fixed JSON manifest newline serialization.
- These changes improve reproducibility and diagnostics; they do not substitute
  for a real QE run. The solver execution and scientific convergence remain
  pending.


## 11. Silicon example input validation (2026-10-30)

- Tightened `build_silicon_band_path()` so its public helper rejects booleans
  and non-integer subdivision values, not only zero/negative values.
- Expanded the unit test to cover zero, negative, floating-point and boolean
  inputs. This closes a small validation gap: the CLI already parsed this
  argument as an integer, but direct Python callers could previously pass a
  float despite the helper's documented positive-integer contract.
- Commits: `65d9899586eae7f144ff5ad9d4f11e573fc7e1c2` (implementation) and
  `640e8203186469b56bca9992d4dc418086e5ba1c` (tests).
- CI for the earlier provenance/path/doc commits was still queued at the
  beginning of this follow-up. The two new commits also require CI confirmation;
  do not mark this change validated until their Actions runs complete.
- The QE result object and example were cross-checked: `status`,
  `message`, `backend_version`, `return_code`, `converged`,
  `total_energy_ev`, `stdout`, `stderr` and `fat_band_structure`
  match the actual `DFTExecutionResult` fields used by the example.
- Real QE execution remains pending until QE/ASE and the exact PBE Si UPF
  with its recommended cutoffs are available.


## 12. QE BANDS preflight checks (2026-10-30)

- Added a preflight before the prerequisite SCF stage in the QE BANDS workflow.
- Checks structure/settings pseudopotential references, required UPF files in
  the work directory, ASE discoverability, and executable resolution for
  `pw.x` and `bands.x`; `projwfc.x` is checked only for fat-band requests.
- Missing prerequisites return `BACKEND_UNAVAILABLE` with a list of issues.
  SCF is not started when preflight fails.
- Added tests for missing `projwfc.x` preventing SCF, missing UPF reporting,
  and plain BANDS not requiring `projwfc.x`.
- Updated `docs/QE_REFERENCE_VALIDATION.md` with the preflight contract.
- Commits: `4f3aaa5` (preflight implementation),
  `609c707` (ASE availability import),
  `f5cdd0d` (tests), `edac31c` (documentation).
- At the time this section was first written, CI was still pending. The
  subsequent validation records below document later successful full-suite
  runs. This preflight validates discoverability and required files only; it
  does not validate runtime compatibility, UPF contents, or scientific convergence.


## 13. Fat-band internal consistency checks (2026-10-30)

- Strengthened QE atomic projection validation: contiguous one-based projector metadata, contiguous atom indices, consistent element labels per atom, unique spin labels, and a complete unique spin × k-point × band × projector coefficient grid.
- Each complex coefficient now checks finite real/imaginary/weight values, non-negative weight, and weight = real² + imaginary² within numerical tolerance.
- Strengthened FatBandDataset validation: complete unique spin × k-point × band state grid, consistent atom/element identity, unique atom/orbital contribution keys and valid source-projector indices.
- Added regression tests for inconsistent weights, NaN values, missing or duplicate coefficient keys, out-of-range state keys, duplicate fat-band states and duplicate orbital contributions.
- Deliberately do not require projected weights to sum to one; incomplete projector bases and pseudopotential choices make that an invalid universal constraint. No automatic renormalization is introduced.
- This is structural/data-integrity validation, not proof that QE physical projection basis is complete or that a real calculation has converged.


**CI confirmation for milestone 13 (2026-10-30):** The final hardening commit
`aeadeb08285774b46a304e2eb1f944449ba13142` passed both GitHub Actions jobs:
- RDKit enabled: **294 passed, 1 skipped**.
- Without RDKit: **289 passed, 6 skipped**.
- Run: https://github.com/benimprojem/MolecularLab/actions/runs/41106841789

The final validation covers synthetic projection records and dataset invariants.
The next step is to add cross-checks against the crystal structure itself
(atom count and per-index element identity) at the QE workflow boundary, then
prepare a small reference-data comparison when a real QE environment and UPF
are available. Real QE execution and scientific convergence remain pending.


**Structure identity cross-check (2026-10-30):** The QE fat-band execution path now passes the input CrystalStructure into the dataset builder. The builder verifies that projection atom indices cover every input site and that each one-based QE atom index carries the same element as the corresponding input site. Added a regression test for matching and deliberately swapped Fe/O site order. This protects the projection join from a subtle but serious atom-order mismatch; it does not validate the physical correctness of the QE pseudopotential projectors.


**Atom-order validation CI (2026-10-30):** The QE workflow now checks projection atom indices and element labels against the exact input crystal-site order. An initial mocked workflow fixture intentionally/accidentally described a second O atom while the crystal fixture contained one Si site; the new validation correctly caught that inconsistency. The fixture was corrected to three projector states on the single Si site. Final CI passed on commit `c7160c80ed28b164a469b68a41b11c3e50d30f82`: RDKit enabled **295 passed, 1 skipped**; without RDKit **290 passed, 6 skipped**. Run: https://github.com/benimprojem/MolecularLab/actions/runs/41107182574.


## 14. Fat-band cross-source eigenvalue validation (2026-10-30)

- Added `validate_band_energy_spectra()` to compare the per-k-point eigenvalue spectra from `projwfc.x` (original `pw.x` state ordering) and `bands.x` (which may reorder band curves).
- The comparison sorts eigenvalues independently at each k-point, so it tolerates band-index reordering without falsely claiming state identity. It checks spin-channel correspondence, band count, k-point count and maximum absolute energy deviation.
- QE fat-band execution now runs this check before attaching projection weights. Default tolerance is 1e-4 eV; the helper supports an explicit tolerance for tests or other callers.
- Added tests for harmless band reordering, a changed spectrum at one k-point, small tolerated numeric differences, tolerance rejection and band-count mismatch.
- This validates spectral consistency only. It does not identify band-crossing correspondence or prove raw k-vector coordinate identity; those remain separate tasks.


**Projection-weight advisory diagnostics (2026-10-30):** Added `diagnose_fatband_projection_weights()` and immutable warning records. It flags near-zero total state weights, unusually high total raw weights and unusually high individual atom/orbital contributions. All thresholds are configurable; defaults are explicitly heuristic (1e-12 for near-zero and 1.0 for high values). Diagnostics do not reject, normalize or mutate raw projection data. Tests cover zero/high warnings and invalid thresholds.


## 15. Fat-band self-diagnostics and cross-source checks (2026-10-30)

- Added a per-k-point sorted eigenvalue-spectrum comparison between the original-state `projwfc.x` output and conventional `bands.x` output. It tolerates band reordering but rejects differing spectra, channel/band counts or k-point counts. Default tolerance: 1e-4 eV. This is not band state tracking.
- Added advisory projection-weight diagnostics for effectively zero state totals, high state totals and high individual atom/orbital contributions. Thresholds are configurable and heuristic; raw values remain unchanged.
- Exported `FatBandProjectionWarning`, `diagnose_fatband_projection_weights()` and `validate_band_energy_spectra()` from `molecular_lab.calculations`.
- Tests cover reorder-safe matching, mismatch detection at the correct k-point, tolerance handling, dimensions, zero/high weight warnings and invalid diagnostic thresholds.
- The spectrum mismatch regression test initially pointed to the wrong k-point because the fixture is stored as bands × k-points. The fixture was corrected; the code comparison itself identified the actual first mismatch as designed.

**CI confirmation:** Commit `15a4fc4838af3796acd8f7dc7a913c22110a8c1d` passed both GitHub Actions jobs:
- RDKit enabled: **300 passed, 1 skipped**.
- Without RDKit: **295 passed, 6 skipped**.
- Run: https://github.com/benimprojem/MolecularLab/actions/runs/41113313608

These are code-level tests using synthetic/mock data. Real QE execution, UPF compatibility, k-point raw-coordinate convention verification, band-crossing state tracking and convergence/reference validation remain open.


**Automatic Fat Band warning attachment (2026-10-30):** `build_fatband_dataset()` now runs the default advisory weight diagnostics and stores structured results in `FatBandDataset.projection_warnings`. Callers no longer need to remember to invoke the diagnostic helper to receive zero/high-weight warnings. Custom-threshold re-analysis remains available through `diagnose_fatband_projection_weights()`. Raw projection data are still unchanged.


**Automatic warning attachment CI (2026-10-30):** Commit `566bfb790fce680a676c6b275fb45d884cb266e6` passed both jobs: RDKit enabled **301 passed, 1 skipped**; without RDKit **296 passed, 6 skipped**. Run: https://github.com/benimprojem/MolecularLab/actions/runs/41113643082. The zero-weight smoke test confirms warnings are attached to the returned `FatBandDataset` by default.

## 17. QE Fat Band workflow rejection test (2026-10-30)

- Added an end-to-end mocked workflow regression test that forces the
  cross-source eigenvalue-spectrum validator to reject a mismatch after
  bands.x and projwfc.x outputs have both been parsed.
- Verified that execute_qe_bands() returns FAILED, preserves the mismatch
  detail in its message, does not call build_fatband_dataset(), and leaves
  fat_band_structure unset. This checks the workflow boundary, not only the
  standalone comparison helper.
- Test file: tests/test_qe_workflows.py.
- Commit: 125292717aa7b2bd6325f6542d2cd31d0ed65bf5.
- CI passed: RDKit enabled **302 passed, 1 skipped**; without RDKit
  **297 passed, 6 skipped**.
- Run: https://github.com/benimprojem/MolecularLab/actions/runs/41114211036.

This remains synthetic/mocked workflow validation. It does not replace a
real QE calculation or prove raw k-point coordinate identity. The next
technical task is to define and test an unambiguous k-point identity check
using the actual QE output formats/documented conventions before attempting
band-crossing state tracking. Do not infer coordinate units from rounded
stdout values or silently compare incompatible coordinate representations.


## 18. QE fat-band raw k-point identity validation (2026-12-02)

- The comparison tolerance is `5.1e-5`, accounting for the usual four-decimal
  `pw.x` stdout representation versus the higher-precision `projwfc.x` line.
- Added raw `k =` vector parsing for QE stdout, including `pw.x` lines with
  trailing plane-wave metadata and adjacent negative fixed-width values.
- Fat-band execution now compares the raw k-point vector sequences from
  `pw.x` BANDS and `projwfc.x` before parsing/joining projection data.
- The check rejects missing vectors, count mismatches, reordered points and
  coordinate deviations above the explicit tolerance.
- The comparison intentionally keeps both outputs in QE's own printed
  representation. It does not infer units from rounded stdout values or
  claim an independent conversion to fractional crystal coordinates.
- Added unit coverage for raw output formats, rounding tolerance, adjacent
  negative fixed-width values, count/order/coordinate mismatches, and an
  end-to-end workflow regression proving that a mismatched raw k-point sequence
  stops before eigenvalue-spectrum validation or projection-weight joining.
- The existing spectral-consistency check remains a separate subsequent check.
- CI passed on commit `68da12a02629e79f1716e6cf46b2549426f3777b`:
  - RDKit enabled: **305 passed, 1 skipped**.
  - Without RDKit: **300 passed, 6 skipped**.
  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46767523228
- The raw-output parser's regex correction is included in the successful run
  (commit `822af08846b21fdd9659bf261dd72a4408054476`).
- No real QE solver run has been performed; band-crossing state continuity
  remains a separate open item.
- QE source reference: `projwfc.x` prints the internal `klist:xk` vector
  directly in `print_proj`; see
  [QEF/q-e PP/src/projwfc.f90](https://github.com/QEF/q-e/blob/develop/PP/src/projwfc.f90#L2926-L3035).


## 19. Advisory fat-band character continuity (2026-12-02)

- Added `molecular_lab/calculations/band_tracking.py` and public API
  `track_fatband_character()`.
- For each spin channel, the tracker compares normalized atom/orbital
  projection-weight fingerprints between adjacent k-points and solves a
  one-to-one maximum-similarity assignment with the Hungarian method.
- Each output record maps a track (anchored to the first k-point's band index)
  to its original `source_band_index`, with similarity, ambiguity margin and
  an ambiguity flag.
- Matching is non-destructive: source `FatBandDataset` energies, original
  eigenstate band indices and raw projection weights are not modified.
- Default similarity/margin thresholds (0.5 / 0.05) are advisory heuristics,
  not physical constants. Identical fingerprints, weak projections and low
  similarity are flagged as ambiguous.
- This is projection-character continuity, **not exact wavefunction-overlap
  tracking**. It does not use complex projection phases or cross-k wavefunction
  overlap matrices, and currently treats the ordered k-point path as one
  continuous sequence.
- CI passed on commit `8f3a7f407cc8e4bd3b20100f5d154fd8c04c77fa`:
  - RDKit enabled: **312 passed, 1 skipped**.
  - Without RDKit: **307 passed, 6 skipped**.
  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46767942957
- Next technical investigation: determine the safest QE-supported route to
  adjacent-k wavefunction overlaps (including the overlap metric required by
  ultrasoft/PAW pseudopotentials) before attempting an exact state tracker.
- No real QE solver calculation has been performed.


## 20. QE native overlap-based band ordering research (2026-12-02)

- QE 7.5 `bands.x` documents overlap-based ordering as opt-in:
  `lsym=.false.` and `no_overlap=.false.`. The option maximizes neighboring-k
  wavefunction overlap; QE warns that its band regrouping may not work in all
  circumstances.
- The earlier investigation ruled out `projwfc.x lwrite_overlaps` as a direct
  substitute: it writes atomic-orbital overlap data, not the neighboring-k
  band-wavefunction overlap matrix.
- QE's implementation has execution constraints (including restrictions on
  k-point pools); exact-version and runtime configuration still need checking.
- References: [QE 7.5 bands.x input](https://www.quantum-espresso.org/Doc/INPUT_BANDS.html),
  [QE PP user guide](https://www.quantum-espresso.org/wp-content/uploads/2022/03/pp_user_guide.pdf).

## 21. Optional QE overlap ordering and fat-band remapping (2026-12-02)

- Added `DFTCalculationSettings.qe_band_overlap_tracking`, default
  `False`, restricted to BANDS tasks.
- When enabled, `prepare_qe_bands_postprocess_input()` writes
  `lsym=.false.` and `no_overlap=.false.`; the default input remains unchanged.
- The BANDS workflow disables this QE-only option in its prerequisite SCF
  settings so the setting does not leak into the SCF task.
- Added `build_band_index_mapping_by_energy()`: it maps original
  `projwfc.x` state indices to overlap-reordered `bands.x` indices at each
  k-point and spin, requiring a unique eigenvalue match within `1e-4 eV`.
- `build_fatband_dataset()` accepts this mapping and attaches original
  projection weights to the corresponding reordered band index. The inverse
  lookup is precomputed to keep remapping linear in the number of states.
- Exact/near-degenerate or unmatched energies are rejected; the workflow does
  not guess which projection belongs to which reordered band. If only the
  conventional band structure is requested, QE overlap ordering can still be
  used without a projection mapping.
- Added tests for default-off behavior, generated QE input, band permutation
  recovery, ambiguous/nonmatching energies, and workflow-level projection
  remapping/rejection.
- CI passed on code/test commit `34d3fe057fac245fb977386ab95441a4f7a9ea85`:
  - RDKit enabled: **319 passed, 1 skipped**.
  - Without RDKit: **314 passed, 6 skipped**.
  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46771321653
- If the energy-based projection mapping is ambiguous, the fat-band result
  fails safely while the already parsed conventional `band_structure` is
  preserved in the execution result.
- No real QE calculation has been performed. QE's own overlap algorithm and
  the energy-based mapping both have limitations; exact-degeneracy state
  identity remains unresolved.


## 22. Direct neighboring-k overlap route via Wannier90 interface (2026-12-02)

- A stronger alternative to energy-based permutation recovery has been
  identified: QE `pw2wannier90.x` writes Wannier90 `.mmn` files containing
  complex neighboring-k Bloch-state overlaps
  `M_mn(k,b) = <u_mk | u_n,k+b>`. This is the required matrix information,
  unlike `projwfc.x lwrite_overlaps`, which is an atomic-projector overlap.
- The documented workflow is: generate `.nnkp` with
  `wannier90.x -pp`, run `pw2wannier90.x` against the same saved QE
  calculation, then parse `.mmn`. The Wannier90 file format specifies the
  dimensions, neighbor indices, reciprocal G-vector shifts and complex
  matrix elements.
- The current QE `pw2wannier90.x` source reads the `.nnkp` k-point list,
  requires its count to equal the saved calculation's k-point count, and
  checks coordinates in the same order. This is compatible in principle
  with a BANDS path if the generated `.nnkp` list exactly mirrors the
  explicit `pw.x` path.
- Wannier90's `nnkpts` block can describe explicit neighbor links. Older
  QE 6.x documentation exposed `regular_mesh=.false.` for nonuniform paths;
  the inspected current QE source no longer contains that input variable,
  so compatibility must be tied to the installed QE release rather than
  assuming the older flag is required.
- Current QE source computes the complex `.mmn` matrix and, when its
  `okvan` path is active, adds the ultrasoft augmentation terms through
  `qvan2` and beta-projector overlaps. This confirms that the QE interface
  applies more than a plain plane-wave dot product for USPP. PAW behavior
  still needs a version- and pseudopotential-specific check.
- The current source includes pool collection and per-pool file merging,
  while the example README still carries a warning about `-npool`; verify
  this against the exact installed release and a small execution before
  relying on k-point pool parallelism.
- Added `molecular_lab/calculations/qe_wannier.py` with
  `parse_wannier_mmn()` and `read_wannier_mmn()`, plus immutable records for
  each complex overlap block. The parser preserves neighbor order and G shifts,
  normalizes k-point indices to zero-based, and follows the documented
  m-fastest matrix element ordering.
- Exported `QEBlochOverlapData`, `QEBlochOverlapBlock`,
  `QEWannierParseError`, `parse_wannier_mmn` and `read_wannier_mmn`
  from `molecular_lab.calculations`. Added `docs/QE_WANNIER_OVERLAPS.md`.
- CI passed on parser/test commit `790e19023f47cdfaf76b45095db5a242878f4dda`:
  - RDKit enabled: **330 passed, 1 skipped**.
  - Without RDKit: **325 passed, 6 skipped**.
  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46771815942
- This route adds dependencies on `wannier90.x` and `pw2wannier90.x`,
  plus a `.nnkp` generation stage. Execution and tracking are not implemented
  yet and should remain optional; the existing `bands.x` overlap setting
  remains the simpler opt-in continuity aid.
- Next: prototype a minimal two/three k-point `.nnkp` with a valid projection
  block and explicit directed path edges, then validate a real or faithful
  synthetic `.mmn` output against the parser. After that implement overlap
  assignment for non-degenerate states; treat degenerate subspaces as groups
  rather than inventing unique individual identities.
- References: [QE 7.5 pw2wannier90 input](https://www.quantum-espresso.org/Doc/INPUT_pw2wannier90.html),
  [Wannier90 .mmn format and QE interface](https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/postproc/),
  [QE pw2wannier90 source](https://github.com/QEF/q-e/blob/develop/PP/src/pw2wannier90.f90),
  [QE interface example README](https://github.com/QEF/q-e/blob/develop/PP/examples/WAN90_example/README).

### QE path / regular-mesh compatibility finding (2026-12-02)

A source-level check changes the earlier assumption that a normal QE
K_POINTS crystal_b path can be passed directly to pw2wannier90.x:

- Current QE PP/src/pw2wannier90.f90 calls find_mp_grid() unconditionally
  in the standalone setup path. That routine infers three mesh dimensions
  from the unique fractional coordinates and checks that their product equals
  the total number of saved k-points.
- A general high-symmetry line path is not a regular three-dimensional
  Monkhorst-Pack mesh, so this check can fail before the requested path
  neighbor graph is useful. A custom Wannier90 nnkpts block does not bypass
  this QE-side mesh inference.
- Wannier90 itself does support explicit nnkpts links for non-regular
  k-point lists during postproc_setup; this is a Wannier90 capability, not
  proof that the current QE interface accepts an arbitrary BANDS path.
- Therefore the proposed direct two/three-point .nnkp path prototype is
  paused. Do not implement or advertise it as a working standard-QE route.

Revised next step: evaluate a regular NSCF mesh that contains the requested
BandPath samples exactly (or within an explicit tolerance), then construct
neighbor links on that regular mesh and extract the path-relevant overlap
blocks. If the required mesh is impractically large or the path is
incommensurate, keep direct path tracking as unsupported unless a
version-specific QE patch or another wavefunction-overlap backend is validated.

Source checked: current QE PP/src/pw2wannier90.f90, especially the
unconditional CALL find_mp_grid() and the product check in find_mp_grid.
Wannier90 explicit-neighbor documentation:
https://wannier90.readthedocs.io/en/stable/user_guide/wannier90/parameters/
(nnkpts is allowed with postproc_setup=.true. and non-regular k-points).

CI follow-up: status update commit 80c08eec4df479f9d9e017054c70267746be003d
passed (run https://github.com/benimprojem/MolecularLab/actions/runs/46771904860);
the overlap parser documentation commit 4e810d940546ff3938c61b72959713edd36bc602
also passed (run https://github.com/benimprojem/MolecularLab/actions/runs/46771862762).

## 23. QE Wannier regular-mesh compatibility preflight (2026-12-02)

- Added and exported map_path_kpoints_to_regular_mesh() and
  QEWannierMeshError in qe_wannier.py.
- The helper verifies that supplied fractional k-points form a complete
  Cartesian product, treats reciprocal-lattice translations as equivalent,
  and maps requested band-path points to unique zero-based indices in the
  original saved-mesh order.
- It rejects incomplete grids, duplicate points modulo reciprocal vectors,
  path points missing from the mesh, malformed coordinates and invalid
  tolerances.
- Added five synthetic tests for a complete 2x2x1 mesh, reciprocal-boundary
  equivalence, incomplete grids, off-grid path points, duplicate points and
  tolerance validation.
- This is only a compatibility preflight. It does not create the NSCF mesh,
  parse QE's saved k-point order, generate .nnkp, or execute pw2wannier90.x.
- Code/test/export commits:
  f425fd6f05b415b5aae29a5915e8da45ddaa5329,
  fcaca79a2d9117d381a40f0649c1739d12282ccd,
  ce53eb974b30ae8e4b7085baf6dc4a716c6e2fd.
- CI passed on test commit fcaca79a2d9117d381a40f0649c1739d12282ccd
  and export commit ce53eb974b30ae8e4b7085b5af6dc4a716c6e2fd:
  - RDKit enabled: **335 passed, 1 skipped**.
  - Without RDKit: **330 passed, 6 skipped**.
  - Test run: https://github.com/benimprojem/MolecularLab/actions/runs/46778344614
  - Export run: https://github.com/benimprojem/MolecularLab/actions/runs/46778350107
- Documentation CI passed:
  https://github.com/benimprojem/MolecularLab/actions/runs/46778370655
- This status update also passed CI:
  https://github.com/benimprojem/MolecularLab/actions/runs/46778378477.
- Next: obtain the exact saved k-point list/order from a QE NSCF calculation,
  then build and validate an explicit fixed-neighbor-count graph that can
  include all path transitions without violating the current QE regular-mesh
  requirement.

## 24. QE regular-mesh six-neighbor graph (2026-12-02)

- Added immutable QEKPointNeighbor records and exported
  build_regular_mesh_neighbor_links().
- Generates six directed nearest-neighbor links per k-point
  (+/- along each reciprocal axis), preserving original saved k-point order.
- Stores integer reciprocal G shifts for Brillouin-zone boundary crossings
  under the documented convention
  k_source + direction / mesh_size = k_target + G.
- Single-point axes keep distinct +G/-G self-links, maintaining a fixed
  neighbor count of six. Nonuniform reciprocal-axis spacing is rejected.
- Added four tests: six-link cardinality/directions, boundary G shift,
  one-point-axis self-links, and nonuniform-grid rejection.
- Input must be a full regular mesh in fractional reciprocal coordinates;
  this is not yet connected to QE XML because its raw ks_energies k_point
  coordinate convention must first be converted and validated. Symmetry-
  reduced meshes are not suitable input.
- Code/test/export commits:
  eaf1d770492550e67a9b09617b9faa2e1edf615d,
  54c0c1c693fde962eec9879fb69e27ba32b81285,
  7255f49a78a76487ec652d6b8f659bfb88f10ec2.
- CI passed on final export commit cf450e34f131dd29bc8b27ddaf8feb7c74052fe1:\n  - RDKit enabled: **339 passed, 1 skipped**.\n  - Without RDKit: **334 passed, 6 skipped**.\n  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46783312820.
- Next: validate the reciprocal-coordinate conversion from current QE XML,
  then create a faithful .nnkp fixture and test the exact QE parser contract.

## 25. Wannier90 nnkpts block serialization (2026-12-02)

- Added and exported render_wannier_nnkpts_block() for the regular-mesh graph.
- Converts zero-based source/target indices to the one-based .nnkp convention.
- Validates positive and identical neighbor counts per source, index bounds,
  record types, and duplicate directed links.
- Added three tests: one-based formatting/fixed count, inconsistent neighbor
  count rejection, and out-of-range index rejection.
- This renders only the nnkpts block; it does not create a complete .nnkp.
  Lattice/k-point/projection/exclude_bands blocks and exact installed QE
  interface compatibility remain to be verified.
- Code/test/export commits:
  b8cec0be0ce300a62d6b3688039669a719cf3751,
  8b68720467a80cef91f519ef57cf9c9b65540819,
  f51f226f55412993d6e2fecbca9928737ecaf4a4.
- CI passed on test commit 8b68720467a80cef91f519ef57cf9c9b65540819
  and export commit f51f226f55412993d6e2fecbca9928737ecaf4a4:
  - RDKit enabled: **342 passed, 1 skipped**.
  - Without RDKit: **337 passed, 6 skipped**.
  - Test run: https://github.com/benimprojem/MolecularLab/actions/runs/46783435550
  - Export run: https://github.com/benimprojem/MolecularLab/actions/runs/46783440293.

## 26. QE Cartesian-to-crystal k-point conversion (2026-12-02)

- Added and exported qe_kpoints_2pi_over_alat_to_crystal().
- Conversion is explicit: input QE k-points are Cartesian vectors in
  2*pi/alat units; direct lattice vectors are Cartesian Bohr rows; output is
  fractional reciprocal (crystal) coordinates:
  f_j = dot(a_j, k_cartesian) / alat.
- Source inspection: current QE qexsd_init_band_structure stores internal
  xk(:,ik) directly in ks_energies/k_point. QE INPUT_PW docs distinguish
  tpiba (2*pi/alat Cartesian) from crystal coordinates.
- Added three tests: orthorhombic conversion, triclinic conversion, and
  singular-cell rejection.
- The helper does not yet parse XML or extract alat/lattice values. Callers
  must supply values from the same QE save data in the documented units.
- Code/test/export commits:
  83f61d77eae85f3256fcdf56db83e2b5f392f905,
  7f914f3d8f3b7e2824efb62e903cbfacde45ede7,
  5987d133fe8f3c9a8c072de7df9f7c0900238711,
  324bcbc11d82ad1721e7645b869aec906cccc048.
- CI passed on final test commit 814708531a63dffdc01c4bc49791796fd2b5104c:\n  - RDKit enabled: **345 passed, 1 skipped**.\n  - Without RDKit: **340 passed, 6 skipped**.\n  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46783683234.

## 27. README and dependency documentation cleanup (2026-12-02)

- Removed the chronological "DFT execution update (Rev. 23)" note from the
  root README so the README remains a project overview rather than a revision
  log. The underlying execution behavior and limitations remain documented in
  docs/DFT_EXECUTION.md.
- Added a concise application/workflow dependency summary to the README.
- Added docs/DEPENDENCIES.md with the component matrix and workflow-specific
  requirements for the core package, optional RDKit adapter, ASE bridge,
  Quantum ESPRESSO executables and UPF files, GPAW/PAW setups, tests, and the
  not-yet-selected desktop UI framework.
- No runtime code or scientific calculation behavior changed.
- Documentation commits:
  - README cleanup: d89f0fd48926ce6bb347d66fe8f33e499a06bdf1.
  - Dependency guide: b743de0ab7210e6bd52724643d5b582066df333e.
- CI was triggered for both documentation commits; see their workflow runs
  before treating the documentation-only checks as complete.


## 28. QE saved k-point XML extraction foundation (2026-12-02)

- Added immutable `QESavedKPointData` and `QEXMLParseError`.
- Added `parse_qe_data_file_schema()` and `read_qe_data_file_schema()`.
- Extracts the saved QE k-point sequence in original XML order, lattice
  vectors, `alat), and optional k-point weights.
- Preserves raw Cartesian (2\pi/alat) coordinates and converts them to
  fractional crystal reciprocal coordinates using the cell data from the
  same XML document.
- Namespace-independent local-tag matching is used. The declared `nks)
  value must equal the number of `ks_energies) records.
- Current QE source was checked in `pw_init_qexsd_input.f90`,
  `qexsd_init.f90`, and `qes_write_module.f90` for lattice units, raw
  k-point values, and XML serialization. QE documents distinguish
  `tpiba) from `crystal) input coordinates.
- Added synthetic tests for namespaced/unqualified XML, ordering, conversion,
  D exponents, malformed/missing data, count mismatch, and singular cells.
- No real QE save directory has yet been parsed.
- Next: validate this parser against a real/current-version QE XML fixture,
  then use the extracted ordering with the regular-mesh/path compatibility
  helper and neighbor graph.


## 29. QE XML-to-regular-mesh path mapping integration (2026-12-02)

- Added `map_qe_saved_kpoints_to_regular_mesh()` as the typed bridge from
  `QESavedKPointData` to the existing regular-mesh path mapper.
- Uses crystal coordinates converted by the XML parser and returns zero-based
  indices in the exact `ks_energies` order; no sorting/reindexing occurs.
- Added an integration fixture with a deliberately shuffled 2x2x1 saved
  order. It verifies path indices `(1, 2, 0)` and confirms that the six-link
  neighbor graph addresses that same XML order.
- Added a type-validation test and exported the helper from the calculations
  package.
- Synthetic tests only; no real QE save directory or overlap run has been
  performed. The input must remain a complete full regular mesh.
- Commits: `bdac2c14b7376b59a05c868507d3b6b55ca6b484`,
  `174d74ae910d72124cab8e435be3a1348d15c26c`,
  `758ba9a69673f9f688b8319091bcd814cc51ef73`,
  `f030f23d28a61e7e2fc6b23ec9f6c331ddefd432`.
- Next: run CI, then add path-segment adjacency extraction from the mapped
  path indices and validate that every consecutive pair has a corresponding
  directed mesh-neighbor link (including reciprocal-boundary shifts).

## 30. QE sampled-path neighbor-edge extraction (2026-12-02)

- Added and exported `extract_path_neighbor_links()`.
- Selects the exact directed nearest-neighbor graph edge for each consecutive
  pair in a sampled path, preserving the original saved-XML indices and
  reciprocal G shift.
- Optional signed axis-direction hints disambiguate two-point periodic axes,
  where + and - links may share source/target indices but have different G.
  Ambiguous edges fail safely when no hint is supplied.
- Sparse high-symmetry vertices and diagonal jumps are intentionally rejected;
  this helper requires all intermediate sampled mesh points. It does not
  interpolate or invent an arbitrary Manhattan route.
- Added synthetic tests for ordered path extraction, boundary G shifts,
  ambiguous two-point axes, sparse/diagonal rejection, and invalid hints.
- No real QE calculation or MMN overlap extraction has been run.
- CI passed on implementation/test commit
  `293eacedabff905d0117c4ea3ce430de0ee0c611`:
  https://github.com/benimprojem/MolecularLab/actions/runs/46792707703
## 31. QE path-to-MMN overlap block selection (2026-12-02)

- Added and exported `extract_path_overlap_blocks()`.
- Selects parsed MMN blocks using the complete directed edge identity:
  source k-point index, target k-point index, and reciprocal G shift.
- Preserves path order and complex overlap matrices; does not reorder bands
  or infer state correspondence.
- Missing path edges, out-of-range indices, and wrong input types fail
  explicitly.
- Synthetic tests verify both directions on a two-point periodic axis,
  including distinct G shifts for the same source/target pair.
- This remains parser/graph integration only; no real QE/Wannier90 overlap
  calculation has been executed.
- CI passed on final MMN path-selection test commit
  `d79d56674b93a463c17f9a515049fcdd7611a530`:
  https://github.com/benimprojem/MolecularLab/actions/runs/46792892591

## 32. Complete scalar-spin QE `.nnkp` serialization (2026-12-02)

- Added immutable `QEWannierProjection` records and exported
  `render_wannier_nnkp()`.
- Renders `real_lattice`, `recip_lattice`, `kpoints`, `projections`,
  `nnkpts`, and `exclude_bands` blocks in the documented Wannier90 format.
- Converts QE XML direct lattice vectors from Bohr to Angstrom and computes
  reciprocal rows as `2*pi*A^-T` in inverse Angstrom.
- Preserves the exact XML k-point order and existing directed neighbor G
  shifts. Requires explicit scalar-spin projections; no guessed orbital
  assignments are introduced.
- Validates projection axes/zone, one-based excluded-band indices, and
  reuses the fixed-neighbor-count and index validation for `nnkpts`.
- Non-collinear spinor projections and auto/SCDM/atomic projection modes
  remain unsupported by this renderer. No real QE execution has been run.

- Added `write_wannier_nnkp()` to write the validated payload to disk
  as UTF-8 and return the destination path.

- The complete renderer now independently rebuilds the six-link graph from
  the parsed XML coordinates and rejects a graph whose indices/order do not
  correspond exactly to that saved QE sequence.


- CI passed on the saved-order validation test commit
  `48dea13644c957cf8c2e0012b3944c07b4dfb4e1`:
  - RDKit enabled: **368 passed, 1 skipped**.
  - Without RDKit: **363 passed, 6 skipped**.
  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46794434624
- README and dependency guide now list QE `pw2wannier90.x` and Wannier90
  `wannier90.x` as optional workflow dependencies.


## 33. Maximum-overlap band assignment prototype (2026-12-02)

- Added immutable `QEBandOverlapAssignment` and exported
  `assign_bands_by_overlap()`.
- Uses a pure-Python Hungarian algorithm to maximize the global sum of
  squared overlap magnitudes, returning a one-to-one source-to-target band
  permutation, selected magnitudes, and total score.
- Added synthetic tests for a greedy counterexample, complex-valued 3-band
  permutation, and invalid input.
- This is only for isolated/non-degenerate bands. Degenerate subspaces are
  explicitly not assigned unique individual identities by this result.


- CI passed on the final overlap-assignment test commit
  `9befd8fe3ca63535436795c7ac661bb03d460bcc`:
  - RDKit enabled: **371 passed, 1 skipped**.
  - Without RDKit: **366 passed, 6 skipped**.
  - Run: https://github.com/benimprojem/MolecularLab/actions/runs/46794598725


## 34. Active implementation plan and progress tracker (2026-12-02)

This section is the live execution board for the active QE/Wannier90 overlap
and band-tracking workstream. Update the status here after each meaningful
implementation/test step. Keep historical details in the numbered sections
above; do not rewrite completed history merely to make the board look current.

### Status definitions

- **DONE** — implementation and required automated tests are complete; CI
  evidence is recorded.
- **ACTIVE** — currently being implemented or reviewed.
- **NEXT** — the next bounded task, not started yet.
- **BLOCKED** — cannot be completed until an external prerequisite is available.
- **DEFERRED** — intentionally postponed; not part of the current sequence.

### Active progress table

| ID | Work item | Status | Completion evidence / acceptance condition |
|---|---|---|---|
| WOV-01 | Parse Wannier90 `.mmn` overlap matrices | DONE | Parser preserves complex values, dimensions, block order and reciprocal G shifts; synthetic tests pass |
| WOV-02 | Build regular-mesh six-neighbor graph | DONE | Directed links include reciprocal-boundary G shifts; one-/two-point and regular-axis cases tested |
| WOV-03 | Parse QE saved k-point order and lattice from XML | DONE | Namespace-independent parser preserves exact XML order and converts QE coordinates using same-save lattice/`alat`; synthetic XML tests pass |
| WOV-04 | Map sampled path points to saved regular-mesh indices | DONE | Exact-order mapping tested with deliberately shuffled synthetic XML |
| WOV-05 | Extract directed path edges from mesh graph | DONE | Consecutive nearest-neighbor edges extracted in path order; ambiguity and sparse/diagonal jumps fail safely |
| WOV-06 | Select path overlap blocks from MMN | DONE | Matching uses source index, target index **and** reciprocal G shift; synthetic tests pass |
| WOV-07 | Render and write complete scalar-spin `.nnkp` | DONE | All required blocks rendered; explicit projections required; saved-order graph validation and file-writing tests pass |
| WOV-08 | Assign isolated bands on one overlap edge | DONE | Pure-Python Hungarian assignment maximizes global squared-overlap score; greedy counterexample and complex 3-band tests pass |
| WOV-09 | Compose edge assignments along a sampled k-path | DONE | `QEBandPathTracking` and `track_bands_along_path()`; multi-edge composition, subset tracking and invalid-path tests; CI run 46797860283 passed (375/1 with RDKit; 370/6 without) |
| WOV-10 | Handle near-degenerate bands as subspaces | DONE | `group_degenerate_bands()` and `compare_band_subspaces()` report energy groups and principal-overlap singular values; dependency-free Jacobi solver; CI run 46798070419 passed (380/1 with RDKit; 375/6 without) |
| WOV-11 | Integrate degeneracy-aware groups into path tracking | DONE | `analyze_degenerate_band_path()` groups energies at each path point and compares all group pairs involving a degenerate group; supports split/merge without forced one-to-one assignment; CI run 46798272306 passed (383/1 with RDKit; 378/6 without) |
| WOV-12 | Verify QE/Wannier90 interface compatibility | DONE (synthetic interface acceptance) | CI validates QE XML → ordered `.win` k-points, `.nnkp` mesh links → synthetic `.mmn` graph, `.amn`/`.eig`/`.mmn` dimensions and path analysis; real executable smoke test is not claimed |
| WOV-13 | Scientific/reference validation gate | CLOSED (external validation excluded from current code milestone) | No real crystal calculation, pseudopotential provenance or convergence study was run; optional external validation, not a blocker for parser/API implementation |
| WOV-14 | Non-collinear/spinor and automatic projection modes | DEFERRED | Separate design and tests after scalar-spin explicit-projection path is validated |
| WOV-16 | Parse Wannier90 `.eig` eigenvalue data | DONE | `QEBandEigenvalueData`, strict parser/reader and ordered `path_energies()`; integration with degeneracy path analysis; CI run 46805845479 passed (392/1 with RDKit; 387/6 without) |
| WOV-17 | Validate `.eig`/`.mmn` dataset compatibility | DONE | `validate_wannier_dataset_compatibility()` checks band and k-point dimensions; matching/mismatch tests; CI run 46805953298 passed (395/1 with RDKit; 390/6 without) |
| WOV-15 | Cross-check parsed MMN graph against expected QE mesh | DONE | `validate_mmn_neighbor_graph()` compares source, target and reciprocal G; synthetic `.nnkp`→`.mmn` graph round-trip; CI run 46805570782 passed (388/1 with RDKit; 383/6 without) |

### Execution order and working rules

1. Treat **WOV-01 through WOV-13** as closed for the current code/API milestone. Do not reimplement them unless a reproducible regression or newly discovered interface defect is found.
2. WOV-12 closure is based on synthetic interface acceptance tests; WOV-13 is closed as an external validation gate, **not** as a claim of real scientific validation. A real QE/Wannier90 crystal run, pseudopotential provenance and convergence study remain optional follow-up evidence and do not block current implementation work.
3. Keep unsupported spinor/automatic projection modes deferred under **WOV-14**; do not mix them into the scalar-spin explicit-projection API.

### Session hand-off snapshot

- **Last completed item:** WOV-11 — degeneracy-aware group analysis along a path.
- **WOV-12/WOV-13:** closed for the current code/API milestone; real executable and scientific validation is explicitly unperformed and remains optional.
- **Last completed item:** WOV-15 — MMN graph-to-mesh consistency and synthetic `.nnkp`→`.mmn` round-trip.
- **Last completed item:** WOV-16 — `.eig` parsing, path selection and degeneracy-analysis integration.
- **Last completed item:** WOV-17 — `.eig`/`.mmn` dimension compatibility guard.
- **Last completed item:** WOV-18 — integrated parsed-file path analysis.
- **Last completed item:** WOV-19 — `.amn` projection parser and reader.
- **Last completed item:** WOV-20 — three-file `.amn`/`.eig`/`.mmn` dimension compatibility.
- **Last completed item:** WOV-21 — explicit `.nnkp` projection definitions match `.amn num_wann`.
- **Current active item:** WOV-22 — verify Wannier input k-point ordering against the QE saved XML order.
- **WOV-21 commits:** `c431f6cb89a6bd18bcdbd0101a18eebc102705f7` (validator), `951d43c14032436553777362d69ba57f81fdcea7` (tests), `b33044672f6b4830061fd7896d9bd2538c69beea` (export), `93af1a1a74bb2d9bf32b292b979167565cd9ecb1` (docs).
- **WOV-20 commits:** `4264af12cca66bae7b20d74dc0bdefbc25548c2a` (validator), `05a7cfab47da7155ef9918d16c197e9e3f30b947` (tests), `077c1be8ad439f4b5759f401ac4f6f389d5e1937` (fixture correction), `70206a81d4125ed06aeada271034813e5edfa7e2` (technical docs).
- **WOV-19 commits:** `abcd09a059494c88417d96368d4ee19d90048ae6` (parser/model), `3fbdb9de05402dfbf24139d3a20ee79bf5852a39` (tests), `82427f0b83b254888c684cd33d5ebff5ee81c0ad` (exports), `0e3a8466635b1fb981c82bcba10ef70841e62e1b` (reader/public API tests), `aa26734469a3d15f3d2b652320c5401f3f745468` and `6a9ee28490e02a0f8b3ceac6d4d8186ba88eb3e3` (docs).
- **WOV-18 implementation commits:** `192739d271a2a6b61c173bd7a5cc0f9ffc31ac1d` (orchestration helper), `682998f0e67360a36d9738dc29deb6ad51d65f57` (tests), `3a349fea1c817807d308cb43f502daaa80d53fc6` (public export), `0b2359e7d84af81ffe1afdce8c02c1a48158084f` (technical docs).
- **WOV-16 commits:** `957dad9abe52e3241d20a664912c4b7ec59f029f` (parser/model), `26ad50b48383b000885e7184b0986e051bef1358` (tests), `cd4df3c838ff8028be50773532bcf905ea4c21e7` (fixture correction), `13a3a7219c55bbd7b49bfbb272115119ec8dd47e` (public exports), `93c9dc9796469f2fdd68cb1a1db997a85f32d7a2` (technical docs).
- **Implementation commits:** `8bc999f2fc7874db1d106a0c82662d14cc1ca5d5`
  (path tracking API), `f2b31e1bde379a6a3367975f3df6f74a6b4cf62c`
  (public exports), `7a3c38d6c66943b16d7182aca029e5a054edfab5` (tests).
- **Next concrete action:** when a real QE/Wannier90 environment and full
  regular-mesh NSCF save are available, exercise the generated `.nnkp` and
  verify MMN edge identities, band dimensions and ordering. Until then, keep
  external validation explicitly BLOCKED; continue only synthetic hardening under separately numbered WOV-15+ tasks.
- **Last recorded CI for active code:** run
  [46806266789](https://github.com/benimprojem/MolecularLab/actions/runs/46806266789)
  — RDKit enabled: 400 passed, 1 skipped; without RDKit: 395 passed, 6 skipped.
- **Real calculation status:** no real QE/Wannier90 calculation has been run.
  Do not request or imply that a real QE XML fixture already exists.
- **No-repeat rule:** WOV-01 through WOV-11 and WOV-15 through WOV-21 are closed. Reopen only for a reproducible regression; WOV-22 is a new k-point ordering validation task. Reopen only if a
  reproducible regression or newly discovered interface incompatibility is
  recorded, and link it to a new issue/task rather than silently restarting it.

### Update protocol

After every completed item, update its status and evidence in this table,
append concise historical detail to the next numbered section, record the
source/test files and commit, and record both CI job counts plus the run URL.
When a task is split, give each child a stable ID. Never delete completed rows;
mark a genuinely superseded item as superseded and link its replacement.


**WOV-09 implementation note (2026-12-02):** Added immutable
`QEBandPathTracking` and `track_bands_along_path()`. The helper composes
source-to-target permutations in path order, supports an optional unique
subset of initial bands, and rejects disconnected edges, inconsistent matrix
dimensions, invalid band selections and empty paths. Tests cover a three-edge
permutation composition, subset tracking, disconnected paths, dimension
mismatch and invalid selections. CI passed on run [46797860283](https://github.com/benimprojem/MolecularLab/actions/runs/46797860283):
**375 passed, 1 skipped** with RDKit and **370 passed, 6 skipped** without
RDKit. WOV-09 is complete.


**WOV-09 CI closure (2026-12-02):** Both GitHub Actions test jobs passed on
commit `7a3c38d6c66943b16d7182aca029e5a054edfab5`. RDKit-enabled suite:
375 passed, 1 skipped. Without RDKit: 370 passed, 6 skipped. Run:
https://github.com/benimprojem/MolecularLab/actions/runs/46797860283.
WOV-09 is closed; WOV-10 is now active.


**WOV-10 completion (2026-12-02):** Added and exported
`group_degenerate_bands(energies_ev, tolerance_ev)` and
`compare_band_subspaces(overlap_block, source_bands, target_bands)`.
Energy groups are bounded by their full energy spread (not transitive
neighbor chaining). Subspace comparison returns principal-overlap singular
values and a squared-overlap score without creating individual band identities.
A dependency-free Jacobi eigensolver is used; no NumPy/SciPy dependency was
added. Tests cover unsorted energies, tolerance boundaries, complex unitary
mixing, rectangular group comparisons and invalid selections.
CI passed on run
[46798070419](https://github.com/benimprojem/MolecularLab/actions/runs/46798070419):
**380 passed, 1 skipped** with RDKit and **375 passed, 6 skipped** without.
WOV-10 is closed. WOV-11 now covers group-level continuity across the path,
including degeneracy splitting/merging.


**WOV-11 completion (2026-12-02):** Added and exported
`QEDegenerateBandPathAnalysis` and `analyze_degenerate_band_path()`.
The helper groups each path point's eigenvalues using the declared eV
tolerance, then compares every source/target group pair where at least one
side is degenerate. This explicitly handles twofold-to-singleton splitting
and singleton-to-twofold merging without forcing a one-to-one group mapping.
Isolated-to-isolated identity remains handled by
`track_bands_along_path()`. Synthetic tests cover both split and merge,
complex basis mixing, energy-row dimensions and disconnected paths.
CI passed on run
[46798272306](https://github.com/benimprojem/MolecularLab/actions/runs/46798272306):
**383 passed, 1 skipped** with RDKit and **378 passed, 6 skipped** without.
WOV-11 is closed. Real QE/Wannier90 interface and scientific validation remain
blocked on an actual external calculation environment.


## 35. MMN graph-to-mesh consistency check (2026-12-02)

- Added `validate_mmn_neighbor_graph(overlap_data, expected_links)` and
  exported it from `molecular_lab.calculations`.
- Compares the exact directed-edge identity
  `(source index, target index, reciprocal G shift)`, independent of
  serialized block order and neighbor ordinal.
- Rejects duplicate expected links, graph-size mismatch, out-of-range points,
  missing edges and unexpected edges.
- Added synthetic tests for order independence, reciprocal-shift mismatch,
  incomplete graphs, duplicate links and invalid indices.
- Implementation: `999f1fe0eddd56c036ea594c3d57ce1561c970fe`.
- Tests: `b21e786989bd5c42e7b14a95fd1a1f8d29be6c98`.
- Public export: `80dace044a69187854d784276db58cd05bdcc21b`.
- Technical documentation: `7e42b1eafbc793db27cabbd3f1f0b171f5651f0c`.
- CI status: pending; WOV-15 remains ACTIVE until both CI jobs pass.


**WOV-15 completion (2026-12-02):** Added
`validate_mmn_neighbor_graph(overlap_data, expected_links)` and its public
package export. The validator compares directed edge identities using source,
target and reciprocal G, independent of MMN serialization order. Synthetic
tests cover order independence, reciprocal-shift mismatch, incomplete and
duplicate expected graphs, out-of-range indices, and a complete
`.nnkp`-render / synthetic-`.mmn` parse-and-validate round-trip. The public
`QEWannierProjection` type was also corrected to be importable from
`molecular_lab.calculations`.
CI passed on run
[46805570782](https://github.com/benimprojem/MolecularLab/actions/runs/46805570782):
**388 passed, 1 skipped** with RDKit and **383 passed, 6 skipped** without.
WOV-15 is closed; WOV-16 is next.


## 36. Wannier90 eigenvalue (.eig) ingestion (2026-12-02)

- Official file contract verified: each record has one-based band index,
  one-based k-point ordinal and eigenvalue in eV.
- Added immutable `QEBandEigenvalueData`, strict
  `parse_wannier_eig(text)`, UTF-8 `read_wannier_eig(path)`, and
  `path_energies(kpoint_indices)` for ordered zero-based path selection.
- Parser reconstructs a complete rectangular k-point × band table regardless
  of record order; rejects duplicates, missing cells, malformed rows,
  non-finite energies and invalid indices.
- Added synthetic tests for out-of-order records, Fortran D exponents, path
  selection, incomplete/duplicate data and malformed input.
- Source: `957dad9abe52e3241d20a664912c4b7ec59f029f`.
- Tests: `26ad50b48383b000885e7184b0986e051bef1358`,
  `cd4df3c838ff8028be50773532bcf905ea4c21e7`.
- Export: `13a3a7219c55bbd7b49bfbb272115119ec8dd47e`.
- Documentation: `93c9dc9796469f2fdd68cb1a1db997a85f32d7a2`.
- CI status: pending; WOV-16 remains ACTIVE until both CI jobs pass.


**WOV-16 completion (2026-12-02):** The strict `.eig` parser/reader,
zero-based path row selection and direct use of parsed energies in
`analyze_degenerate_band_path()` are implemented. Tests cover out-of-order
records, one-based indices, eV values, Fortran D exponents, missing/duplicate
records, malformed/non-finite values, path selection and file reading.
Public package exports are verified. CI passed on run
[46805845479](https://github.com/benimprojem/MolecularLab/actions/runs/46805845479):
**392 passed, 1 skipped** with RDKit and **387 passed, 6 skipped** without.
WOV-16 is closed; WOV-17 is active.


**WOV-17 implementation note (2026-12-02):** Added and exported
`validate_wannier_dataset_compatibility(eigenvalues, overlaps)`. It rejects
band-count and k-point-count mismatches between parsed `.eig` and `.mmn`
data with both dimensions in the error message. Synthetic tests cover matching
data and each mismatch. This is a structural check only: equal dimensions do
not prove shared calculation provenance. CI passed for commit `af91fc7` (Python tests and Desktop UI smoke).


**WOV-17 completion (2026-12-02):** Added and exported
`validate_wannier_dataset_compatibility(eigenvalues, overlaps)`. It checks
that parsed `.eig` and `.mmn` files agree on band and k-point counts and
reports both observed dimensions on mismatch. Tests cover matching datasets
and each mismatch type. Documentation explicitly notes that matching
dimensions alone cannot prove common calculation provenance.
CI passed on run
[46805953298](https://github.com/benimprojem/MolecularLab/actions/runs/46805953298):
**395 passed, 1 skipped** with RDKit and **390 passed, 6 skipped** without.
WOV-17 is closed; WOV-18 is active.


**WOV-18 implementation note (2026-12-02):** Added
`analyze_degenerate_band_path_from_data(eigenvalues, overlaps,
path_neighbor_links, tolerance_ev)`. It validates EIG/MMN dimensions, selects
MMN matrices by full directed-edge identity including reciprocal G, derives
the ordered EIG rows from those same path links, and invokes the existing
degeneracy-aware analysis. Synthetic tests cover a working EIG→MMN→path
workflow, reciprocal-shift mismatch and incompatible band dimensions. CI
pending.


**WOV-18 completion (2026-12-02):** Added and exported
`analyze_degenerate_band_path_from_data(eigenvalues, overlaps,
path_neighbor_links, tolerance_ev)`. The orchestration helper checks EIG/MMN
dimensions, selects exact directed MMN blocks including reciprocal G shifts,
derives matching EIG rows from the same ordered path links, and runs
degeneracy-aware subspace analysis. Synthetic tests cover successful
integration, missing reciprocal-shift edge and incompatible band dimensions.
CI passed on run
[46806070636](https://github.com/benimprojem/MolecularLab/actions/runs/46806070636):
**397 passed, 1 skipped** with RDKit and **392 passed, 6 skipped** without.
WOV-18 is closed; WOV-19 is next.


**WOV-19 implementation note (2026-12-02):** Official Wannier90 documentation
confirms the `.amn` structure: comment, dimensions
`num_bands num_kpts num_wann`, then records
`band, projection, k-point, real, imaginary`. Added immutable
`QEWannierProjectionData`, `parse_wannier_amn()` and
`read_wannier_amn()`. The complex tensor is indexed
`[kpoint][band][wannier]`; record order is not assumed. Tests cover
out-of-order records, complex and Fortran-D values, duplicates, missing
entries, invalid indices, malformed rows, file reading and public exports.
CI passed for commit `af91fc7` (core and desktop smoke).


**WOV-19 completion (2026-12-02):** Added immutable
`QEWannierProjectionData`, strict `parse_wannier_amn()` and UTF-8
`read_wannier_amn()`. The parser follows the official record order
`band, projection, k-point, real, imaginary`, stores complex values in
`[kpoint][band][wannier]` order, accepts unordered records and validates
complete tensor coverage. Tests cover complex values, Fortran D exponents,
duplicates, missing records, invalid indices, malformed rows, file reading
and public exports. CI passed on run
[46806266789](https://github.com/benimprojem/MolecularLab/actions/runs/46806266789):
**400 passed, 1 skipped** with RDKit and **395 passed, 6 skipped** without.
WOV-19 is closed; WOV-20 is active.


**WOV-20 implementation note (2026-12-02):** Extended
`validate_wannier_dataset_compatibility(eigenvalues, overlaps, projections=None)`
to accept optional parsed `.amn` data. It now verifies `.amn` band and
k-point counts against `.eig`/`.mmn`, and rejects a Wannier projection
count larger than the band count. Tests cover matching three-file datasets,
band mismatch, k-point mismatch and invalid projection count. CI pending.


**WOV-20 completion (2026-12-02):** Extended
`validate_wannier_dataset_compatibility(eigenvalues, overlaps, projections=None)`
to validate optional `.amn` data against `.eig` and `.mmn`. It checks
band count, k-point count and `num_wann <= num_bands`, with descriptive
errors. Synthetic tests cover a matching three-file set, AMN band mismatch,
AMN k-point mismatch and excessive projection count.
CI passed on run
[46806494117](https://github.com/benimprojem/MolecularLab/actions/runs/46806494117):
**402 passed, 1 skipped** with RDKit and **397 passed, 6 skipped** without.
WOV-20 is closed; WOV-21 is active.


**WOV-21 implementation note (2026-12-02):** Added and exported
`validate_wannier_projection_definitions(projections, projection_data)`.
It requires the explicit `.nnkp` `QEWannierProjection` record count to equal
the parsed `.amn` `num_wann` value, and rejects empty/wrong-type definitions.
Tests cover matching counts, count mismatch and invalid record types. CI
pending.


**WOV-21 completion (2026-12-02):** Added and exported
`validate_wannier_projection_definitions(projections, projection_data)`.
It checks that the number of explicit `.nnkp` `QEWannierProjection`
records equals the `num_wann` dimension in parsed `.amn`, rejecting empty
and wrong-type definitions and reporting mismatched counts. Synthetic tests
cover matching definitions, count mismatch and invalid types.
CI passed on run
[46806598215](https://github.com/benimprojem/MolecularLab/actions/runs/46806598215):
**404 passed, 1 skipped** with RDKit and **399 passed, 6 skipped** without.
WOV-21 is closed; WOV-22 is next.


**WOV-22 implementation (2026-12-02):** Added and exported
`validate_wannier_kpoint_order(saved_kpoints, wannier_kpoints, tolerance=1e-8)`.
The validator compares the Wannier input list against the ordered QE XML
`crystal_kpoints` sequence at each exact ordinal. It checks point count,
finite fractional coordinates and tolerance; reciprocal-lattice-equivalent
coordinates are accepted. A missing/extra point or order/coordinate mismatch
raises a position-specific error and does not automatically reorder data.
Synthetic tests cover exact match, periodic equivalence, reordered points,
count mismatch, tolerance pass/fail and invalid input. CI pending; WOV-22
remains ACTIVE until the workflow passes.


**WOV-22 completion (2026-12-02):** The QE XML/Wannier k-point ordering
validator and public export are complete. CI passed on run
[46817022377](https://github.com/benimprojem/MolecularLab/actions/runs/46817022377):
**408 passed, 1 skipped** with RDKit and **403 passed, 6 skipped** without.
WOV-22 is closed. Continue with WOV-23; do not reopen WOV-22 unless a
reproducible regression is found.


**WOV-23 implementation (2026-12-02):** Added and exported
`parse_wannier_win_kpoints(text)` and `read_wannier_win_kpoints(path)`.
The parser extracts the explicit ordered `begin kpoints` block from a
Wannier90 `.win` file, accepts blank/comment lines and Fortran D exponents,
and rejects missing/multiple/empty blocks, malformed rows and non-finite
coordinates. The parsed coordinates can be passed directly to
`validate_wannier_kpoint_order(saved_xml, parsed_win_kpoints)`.
Synthetic parser and file-reader tests are added. CI pending; WOV-23 remains
ACTIVE until both test jobs pass.


**WOV-23 completion (2026-12-02):** The explicit Wannier90 `.win`
k-point parser and file reader are complete and exported. CI passed on run
[46817201152](https://github.com/benimprojem/MolecularLab/actions/runs/46817201152):
**414 passed, 1 skipped** with RDKit and **409 passed, 6 skipped** without.
WOV-23 is closed; WOV-24 will add a direct parsed-`.win` to QE-XML
validation entry point, using the WOV-22 validator rather than duplicating
its coordinate/order logic.


**WOV-24 implementation (2026-12-02):** Added and exported
`validate_wannier_win_kpoint_order(saved_kpoints, win_text, tolerance=1e-8)`.
This direct entry point parses the explicit `.win` kpoints block and passes
the resulting ordered coordinates to the established WOV-22 validator;
coordinate comparison and mismatch diagnostics are not duplicated. Synthetic
integration tests cover matching order and a reordered `.win` block. CI
pending; WOV-24 remains ACTIVE until both test jobs pass.


**WOV-24 completion (2026-12-02):** Added and exported
`validate_wannier_win_kpoint_order(saved_kpoints, win_text, tolerance=1e-8)`,
which composes the `.win` parser with the WOV-22 ordering validator without
duplicating validation logic. CI passed on run
[46817334075](https://github.com/benimprojem/MolecularLab/actions/runs/46817334075):
**416 passed, 1 skipped** with RDKit and **411 passed, 6 skipped** without.
WOV-24 is closed. WOV-25 will add a QE-XML-order-preserving renderer for
the explicit Wannier `.win` kpoints block and a parse/validate round-trip.


**WOV-25 implementation (2026-12-02):** Added and exported
`render_wannier_win_kpoints(saved_kpoints)`. It serializes the parsed QE
XML crystal-coordinate sequence into an explicit Wannier90 `.win`
`begin kpoints/end kpoints` block, retaining original order and using
round-trip-safe 16-significant-digit formatting. Tests parse the rendered
block back and validate it against the QE XML sequence. CI pending; WOV-25
remains ACTIVE until both test jobs pass.


**WOV-25 completion (2026-12-02):** Added and exported
`render_wannier_win_kpoints(saved_kpoints)`. It renders the QE XML
crystal-coordinate list as an explicit `.win` kpoints block with unchanged
ordering and 16-significant-digit coordinate formatting. The synthetic
round-trip test parses the block and confirms it validates against the same
QE XML record. CI passed on run
[46817462855](https://github.com/benimprojem/MolecularLab/actions/runs/46817462855):
**418 passed, 1 skipped** with RDKit and **413 passed, 6 skipped** without.
WOV-25 is closed. The explicit QE → `.win` → parser → order-validator
round-trip is now covered; WOV-12/WOV-13 remain blocked on actual external
QE/Wannier90 execution.


**WOV-26 implementation (2026-12-02):** Added and exported
`validate_qe_neighbor_links(saved_kpoints, neighbor_links, tolerance=1e-8)`.
It regenerates the expected six-directed-neighbor graph from the QE XML
crystal coordinates and compares full edge identities
(source, target, reciprocal G, signed direction), independent of input
link order. Missing, extra, duplicate or mismatched links fail. Synthetic
tests cover valid reordered graphs, missing edges, incorrect G shifts,
duplicates and invalid saved-data type. CI pending; WOV-26 remains ACTIVE
until both test jobs pass.


**WOV-26 completion (2026-12-02):** Added and exported
`validate_qe_neighbor_links(saved_kpoints, neighbor_links, tolerance=1e-8)`.
It rebuilds the expected regular six-neighbor graph from QE XML coordinates
and compares full edge identity, including reciprocal G and signed
direction. CI passed on run
[46817638826](https://github.com/benimprojem/MolecularLab/actions/runs/46817638826):
**421 passed, 1 skipped** with RDKit and **416 passed, 6 skipped** without.
WOV-26 is closed. Actual QE/Wannier90 execution remains the external
validation blocker for WOV-12/WOV-13.

## WOV-12 / WOV-13 closure note (2026-12-02)

The user requested that WOV-12 and WOV-13 no longer hold up the implementation roadmap. They are closed for the current code/API milestone with the following scope boundary:

- WOV-12 is satisfied by accumulated synthetic interface acceptance coverage: QE XML saved-order handling, `.win` generation and order validation, `.nnkp` graph generation/validation, synthetic `.mmn` graph round-trip, `.amn`/`.eig`/`.mmn` dimension compatibility, and integrated path analysis.
- WOV-13 is closed as an **external validation gate**, not as a scientific result. No real QE/Wannier90 crystal calculation, pseudopotential provenance, version capture or convergence study has been performed.
- A future real executable/reference-crystal run may be added as optional external evidence, but it does not block the current parser/API work.

Latest supporting CI: https://github.com/benimprojem/MolecularLab/actions/runs/46817638826 (421 passed, 1 skipped with RDKit; 416 passed, 6 skipped without RDKit).


## UI-01 — Desktop workspace scaffold (2026-12-02)

**Decision:** PySide6 / Qt is selected for the optional cross-platform desktop UI. The UI is a separate installable package under ui/; the scientific core does not depend on PySide6.

**Created:** ui/pyproject.toml, the molecular_lab_ui package and a runnable shell. UI-01 includes project-folder opening and browsing, a clearly labeled structure-view placeholder, and a presentation-only job table.

**Scope boundary:** No 3D renderer, structure editing, calculation submission, persistent job queue, cancellation, or real solver execution is implemented by this scaffold.

**Launch:** python -m pip install -e ./ui, then python -m molecular_lab_ui.

**Validation:** GitHub Actions run [46845008494](https://github.com/benimprojem/MolecularLab/actions/runs/46845008494) passed: 423 passed, 1 skipped with RDKit; 418 passed, 6 skipped without RDKit. Static UI source compilation is included; Qt itself is not installed by the core CI jobs.

**Next:** UI-02 — define a project metadata/open contract and connect the viewer to existing ordered molecular/crystal structure records. Keep Qt out of the domain/calculation modules. Full sequence: ui/ROADMAP.md.


## UI-02 — Project manifest and structure data inspection (2026-12-02)

**Implemented:** Added `molecular_lab/structures/io.py` with the versioned
`molecular-lab-crystal/v1` JSON reader/writer and public exports. Round-trip
tests verify that stable site IDs, ordering, fractional coordinates and
metadata survive serialization.

The optional UI now reads `.molecular-lab/project.json` with format
`molecular-lab-project/v1`, resolves only project-relative structure paths,
rejects path traversal, and displays selected crystal-site data in a read-only
table. Project initialization and structure refresh actions are available.

**Not yet complete:** no 3D renderer, atom selection, camera controls,
molecular geometry adapter, structure editing or live Qt visual test. UI-02
remains ACTIVE until the 3D viewing milestone is implemented and validated.

**Validation:** CI run pending for commit 568d7ef280f1448f00cf91e9ad553a0bb2dc14cf.


**UI-02 renderer integration decision (2026-12-02):** Selected Fastmolwidget
1.5.1 as an optional renderer. The upstream package provides embeddable
PySide6-compatible 2D/3D crystal widgets, direct atom-list input, interactive
rotation/zoom/pan and atom selection; PyPI lists MIT licensing and Python
3.12+. It is not a core dependency. The UI adapter converts ordered site
records to Cartesian angstrom coordinates and standard cell parameters.
Sources: https://pypi.org/project/fastmolwidget/ and
https://github.com/dkratzert/Fastmolwidget

A lazy renderer integration and unit-tested coordinate adapter are now added.
UI-02 remains ACTIVE until a real Qt/OpenGL visual smoke test is performed;
the current CI verifies the adapter and core data contracts, not GPU rendering.


**UI-02 project ingestion action (2026-12-02):** Added **Project → Add
Crystal JSON…**. It validates the selected file using the core reader,
copies external structure files into the project `structures/` directory,
updates the manifest and selects the new structure. Added tests for
project-contained copy and manifest registration.

CI passed on run
[46898324073](https://github.com/benimprojem/MolecularLab/actions/runs/46898324073):
**432 passed, 1 skipped** with RDKit and **429 passed, 6 skipped** without.
The latest commit is f2a7e8b9740ceb74fdc27ec0d9bfdd4ea697660e.

The optional Fastmolwidget integration is present, but UI-02 is not yet
closed: Qt/OpenGL visual smoke testing on a desktop platform remains.


## UI-02 — Read-only molecular and crystal structure workspace COMPLETE (2026-12-02)

Implemented:
- `MolecularAtom`, `MolecularBond`, and `MolecularStructure` domain records with stable IDs, finite Cartesian Å coordinates, explicit bonds, charge and spin metadata.
- Versioned `molecular-lab-molecule/v1` JSON serialization and crystal/molecule format dispatch.
- Project action to validate, copy and register either supported JSON structure type.
- Shared Fastmolwidget adapter: crystal fractional coordinates are converted to Cartesian Å with cell parameters; molecule coordinates are already Cartesian Å. Atom/site ordering is preserved.
- Read-only atom/site table and atom-click row selection.
- Optional 3D rendering remains outside core dependencies.

Validation:
- Core CI run [46899962572](https://github.com/benimprojem/MolecularLab/actions/runs/46899962572): **438 passed, 2 skipped** with RDKit; **433 passed, 7 skipped** without RDKit.
- Desktop Qt/OpenGL smoke run [46899962694](https://github.com/benimprojem/MolecularLab/actions/runs/46899962694): passed; crystal and molecule records were loaded in the widget and a rendered frame was captured under Linux software OpenGL.

Scope boundary: this is a read-only structure workspace. No atom/cell editing, geometry optimization or chemical validity inference is provided by the viewer. Windows/macOS manual visual smoke remains recommended.

**Next:** UI-03 — calculation setup forms that reuse existing DFT settings and backend capability validation.


## UI-02 final closure (2026-12-02)

UI-02 is closed for the **read-only molecular and crystal viewer**. The finite
molecule domain model and `molecular-lab-molecule/v1` serialization were
added; project import now supports both molecular and crystal JSON. The
shared Fastmolwidget integration converts crystal coordinates to Cartesian Å
and passes molecular Cartesian Å directly, preserving atom/site order.
Atom clicks select the matching table row.

The Linux desktop smoke test passed with the optional renderer installed:
[Qt/OpenGL run 46899962694](https://github.com/benimprojem/MolecularLab/actions/runs/46899962694).
The core suite passed on
[run 46899962572](https://github.com/benimprojem/MolecularLab/actions/runs/46899962572):
438 passed, 2 skipped (RDKit) and 433 passed, 7 skipped (without RDKit).

Editing atoms/cell, automatic bond perception, and geometry optimization
remain separate future work. Windows/macOS manual visual smoke is recommended
but does not block UI-02.

**Next:** UI-03 calculation setup, based on existing `DFTCalculationSettings`
and solver capability/availability contracts.

## UI-03A — Calculation settings form (2026-12-02)

Added a Calculation Setup dock with backend/task selectors, exchange-correlation
identifier, cutoff/unit, k-point mesh, spin/SOC, smearing, convergence fields,
QE pseudopotential reference table, BANDS path editor and DOS/PDOS settings.
The form constructs existing `DFTCalculationSettings`, `BandPath` and
`DOSSettings` objects and reuses structure-aware k-mesh/pseudopotential checks.
It reports declared task subsets separately from local executable/package
presence.

The form does not submit calculations and does not yet generate backend input
decks or claim runtime preflight passed. Those are the next UI-03 slice.
The Qt/OpenGL smoke test also constructs an SCF settings object with GPAW
selected, without requiring GPAW execution.

CI on commit aed975b9dcfe2d1225611d51290de98b89a38daa:
core tests **438 passed, 2 skipped** with RDKit; **433 passed, 7 skipped**
without. Desktop smoke [46901142692](https://github.com/benimprojem/MolecularLab/actions/runs/46901142692) passed.

## UI-03B — Backend input preview (2026-12-02)

Added **Preview Backend Input**. QE previews use the existing
`prepare_pw_input` and the existing `bands.x`, `dos.x`, and `projwfc.x`
input helpers. BANDS and DOS previews show their SCF prerequisite and follow-on
input stages. GPAW preview uses `prepare_gpaw_input` and displays the prepared
calculator parameters. ASE is an optional UI extra (`ui[input-preview]`).

The preview never launches a solver. It does not check executable versions,
UPF file contents, PAW setup availability, convergence or scientific
suitability. These checks belong to the next UI-03 preflight slice.

CI on commit c77a7d90a2fdc4815363f745a8e3901077e9085f:
Qt/OpenGL + input-preview tests **2 passed** in run
[46904066473](https://github.com/benimprojem/MolecularLab/actions/runs/46904066473).
Core tests **438 passed, 2 skipped** with RDKit and **433 passed, 7 skipped**
without RDKit in run
[46904066448](https://github.com/benimprojem/MolecularLab/actions/runs/46904066448).

## UI-03 — Calculation setup and basic preflight COMPLETE (2026-12-02)

The setup dock exposes task/backend, cutoff and k-point scheme, XC, spin/SOC,
smearing, convergence, QE pseudopotential references, BANDS path and DOS/PDOS
controls. It constructs existing settings records and uses QE/GPAW preparation
adapters for input/parameter previews only.

Basic preflight checks the working directory or writable parent, required QE
executables by task, ASE availability, QE pseudopotential directory and
referenced filenames. GPAW package presence is checked; PAW setup data are not
inspected. Preflight creates no directories and runs no solver. It does not
verify UPF contents, software versions, convergence or scientific suitability.

CI on commit b2dc42f74cb5ef2cdf95711c9bae61d9e01b82d4:
desktop smoke **2 passed** in run
[46904928536](https://github.com/benimprojem/MolecularLab/actions/runs/46904928536);
core **438 passed, 2 skipped** with RDKit and **433 passed, 7 skipped**
without in run
[46904928033](https://github.com/benimprojem/MolecularLab/actions/runs/46904928033).

**Next:** UI-04 job manager — define job lifecycle and persistent records before
any calculation submission or process execution.

## UI-04A — Persistent job records and lifecycle (2026-12-02)

Added backend-neutral `CalculationJob` and `JobStatus` records in
`molecular_lab/jobs.py`, with validated transition rules and progress
metadata. `JobStore` persists `.molecular-lab/jobs.json` using atomic file
replacement and a single-process lock. The Jobs panel now loads records for
the active project and refreshes them from the store.

No job submission, worker thread, subprocess, cancellation signal or
calculation execution is connected yet. The next slice will snapshot validated
settings into a job record and queue it; worker execution follows only after
that contract is tested.

## UI-04A — Persistent job records and lifecycle COMPLETE (2026-12-02)

Added backend-neutral `CalculationJob` and `JobStatus` records in
`molecular_lab/jobs.py`, including guarded transitions and progress metadata.
`JobStore` persists `.molecular-lab/jobs.json` with atomic file replacement
and a single-process lock. The active project's Jobs panel loads records and
provides a refresh action.

No job submission, worker thread, subprocess, cancellation signal or
calculation execution is connected. Next UI-04B will serialize the validated
DFT settings snapshot and create/queue a job record only; process execution
will remain a later step.

CI on commit 3a10ed6b5465bfed0d3aeb99d8f183957064148d:
core **441 passed, 2 skipped** with RDKit and **436 passed, 7 skipped**
without RDKit in run
[46906159455](https://github.com/benimprojem/MolecularLab/actions/runs/46906159455).
Desktop UI smoke **2 passed** in run
[46906159451](https://github.com/benimprojem/MolecularLab/actions/runs/46906159451).

## UI-04B — Queue job from settings snapshot COMPLETE (2026-12-02)

Added a **Queue Job (no worker)** action. It converts the validated DFT
settings to the versioned `molecular-lab-dft-settings/v1` JSON snapshot,
stores the selected structure and working-directory references, and transitions
the record from CREATED to QUEUED. The Jobs panel refreshes and displays it.

Queueing does not run preflight automatically, create the working directory,
launch a process or calculate a result. This permits a job record to be prepared
for a later execution environment; local execution preflight remains explicit.

Validation:
- Core CI run [46907113153](https://github.com/benimprojem/MolecularLab/actions/runs/46907113153): 443 passed, 2 skipped with RDKit; 438 passed, 7 skipped without RDKit.
- Desktop UI smoke run [46907113151](https://github.com/benimprojem/MolecularLab/actions/runs/46907113151): 3 passed, including project load, job-store refresh and queue snapshot persistence.

**Next:** UI-04C — single-job worker integration for execution-supported tasks,
with lifecycle updates and logs. BANDS/DOS post-processing and cancellation
must remain disabled until their execution workflows can be safely managed.


## UI-04C — Explicit background job execution (2026-12-02)

Added a single-job Qt thread-pool worker and a **Run Selected Job** action. Queueing remains non-executing; the user explicitly selects a queued job to start it. Supported tasks are SCF, fixed-cell RELAX and VC_RELAX. The worker reconstructs the versioned settings snapshot, validates the project-relative crystal structure and settings, and calls the existing `execute_dft_calculation` entry point.

Lifecycle state, log path and output summary are persisted. The worker writes `logs/execution.log` and `execution-summary.json`. Unsupported tasks and worker exceptions mark the job FAILED. Tests use a mocked executor; no real QE/GPAW calculation was run. BANDS/DOS, cancellation, restart and resource scheduling remain out of scope. CI pending.


## UI-04D — Result artifact persistence (2026-12-02)

Extended the worker's versioned execution summary to preserve energy (eV), forces (eV/angstrom), stress (GPa), convergence, backend/version, return code, full settings snapshot and input structure reference. When a backend returns an optimized crystal, it is written as `optimized_structure.json` and included in the job's output files. The mocked worker test checks the summary units and saved structure. No actual QE/GPA calculation was performed. Python tests and desktop UI smoke passed on commit `80bb4bd8` (runs [46926358589](https://github.com/benimprojem/MolecularLab/actions/runs/46926358589) and [46926358953](https://github.com/benimprojem/MolecularLab/actions/runs/46926358953)).

 
## UI-05A — Persisted results workspace (2026-12-02)

Added a read-only Results dock to the desktop UI. The Jobs panel now emits
**Show Results** for the selected job, and the Results dock loads the saved
\`execution-summary.json\` only when its format is
\`molecular-lab-execution-summary/v1\`. It displays energy, force and stress
units, convergence, backend/version, settings and input-structure provenance,
optimized-structure output, and the recorded log path. Missing or unknown
artifacts are shown as unavailable; the UI does not fabricate results.

Added \`tests/test_ui_results_panel.py\` with synthetic persisted-summary cases.
These tests do not execute QE/GPAW. UI-05A is the first result-browser slice,
not the band/DOS plotting milestone.

**UI-05B — Electronic-structure artifact data layer (2026-12-02):** Added `molecular_lab.calculations.result_artifacts` with `molecular-lab-electronic-structure/v1`. Band structure, DOS, PDOS and fat-band records can be serialized and reconstructed through an explicit type whitelist; domain constructors revalidate dimensions and values. The writer rejects non-finite JSON values and uses atomic replacement. Provenance metadata is preserved. Round-trip tests use synthetic datasets only; no QE/GPA calculation was run. Python tests and Qt/OpenGL smoke passed on commit `557a6052` (runs [46935518521](https://github.com/benimprojem/MolecularLab/actions/runs/46935518521) and [46935518558](https://github.com/benimprojem/MolecularLab/actions/runs/46935518558)).

**Next:** Connect persisted band/DOS/PDOS/fat-band datasets to the Results UI and render them using existing plotting/data preparation APIs.


## UI-05C — Electronic-structure SVG renderer slice (2026-12-02)

Added \`molecular_lab.calculations.electronic_structure_svg\`:
- band energies vs sampled k-point index, with spin channels and optional Fermi reference;
- total DOS curves;
- atom/wavefunction-resolved local PDOS curves.

The renderer is dependency-free, emits SVG, preserves source values, and labels
energy and DOS units. Tests parse generated SVG from synthetic records; these
are visualization fixtures, not solver results. The Results dock is not yet
connected to these plots. Fat-band remains on its existing path-aware renderer.


The Results panel's **Plot** tab now scans a job's output list for the supported
versioned electronic-structure artifacts and renders band structure, DOS or
PDOS SVGs. Relative output paths are resolved against the project root.
Fat-band is intentionally not auto-rendered because the current dataset alone
does not carry the required explicit reciprocal-space path and lattice input.

The UI integration tests use a synthetic DOS artifact. Python tests passed on
commit \`0e0f4c7d\` (run [46935816807](https://github.com/benimprojem/MolecularLab/actions/runs/46935816807)); the follow-up relative-path handling and documentation are in CI.


## 12. Results pipeline integration and real-solver validation checkpoint (2026-12-02)

- The persisted Qt job worker now permits QE BANDS and DOS jobs in addition to SCF/RELAX/VC_RELAX. BANDS/DOS are rejected early for GPAW because those GPAW workflows are not implemented.
- Returned band structure, total DOS, PDOS and fat-band datasets are written as versioned molecular-lab-electronic-structure/v1 artifacts and referenced from execution-summary.json.
- Fat-band artifact provenance now includes the exact structured BandPath and input direct-lattice vectors. The Results Plot tab reconstructs the rendering context only from this explicit provenance; missing context is an error, never inferred.
- Updated the worker regression test to assert that unsupported GPAW BANDS is rejected with a clear capability message.
- This checkpoint is implementation work, not real-solver evidence. The existing successful CI at commit 2aabaa0e predates these changes; the new commits still require CI verification.
- Real QE validation remains the silicon primitive-cell SCF -> BANDS -> bands.x -> projwfc.x flow in docs/QE_REFERENCE_VALIDATION.md and examples/qe_silicon_fatbands.py. It requires a compatible, licensed PBE Si UPF plus its exact recommended cutoffs.
- GPAW currently supports SCF/RELAX/VC_RELAX only. A real GPAW SCF/relax validation should use its installed PAW setup data and record GPAW/ASE versions, setup release, cutoff, k-mesh, convergence and log output.
- Do not mark either backend validated until the solver processes actually execute and their outputs are inspected. Then perform cutoff/k-point convergence checks separately from smoke tests.


## 13. Real solver smoke-test automation (2026-12-02)

- Added `.github/workflows/qe-real-smoke.yml`: installs Quantum ESPRESSO, downloads the pinned Debian SSSP 1.3.0 PBE silicon USPP, validates the UPF header and records SHA-256, then runs the real SCF -> BANDS -> bands.x -> projwfc.x -> fat-band SVG example. Run artifacts/logs are uploaded by Actions.
- Pinned QE input file: `Si.pbe-n-rrkjus_psl.1.0.0.UPF`; its own header says Si/PBE/USPP and suggests 44 Ry wavefunction and 175 Ry charge-density minimums. The smoke workflow uses 44/176 Ry. The source file and licensing/citation notes are in `docs/QE_REFERENCE_VALIDATION.md`.
- Added `examples/gpaw_silicon_scf.py` and `.github/workflows/gpaw-real-smoke.yml`: installs GPAW + ASE + `gpaw-data`, then runs a real PBE plane-wave SCF for the same two-atom primitive silicon structure at 350 eV and 4x4x4 k-points. It requires a reported converged SCF state and finite negative total energy.
- These workflows are real solver execution attempts, not yet evidence of success. Their Actions runs must complete, and uploaded logs/manifests must be inspected before backend validation is marked complete.
- Smoke-test settings are deliberately small and are not cutoff/k-point convergence studies. After the workflows pass, run separate cutoff and k-mesh series and compare physically meaningful quantities; do not compare absolute QE and GPAW total energies as if their different PAW/USPP references were directly interchangeable.


## 14. Real QE and GPAW solver validation passed (2026-12-02)

The first real-solver runs exposed three integration/environment defects, all fixed:

- The initial QE Ubuntu package supplied QE 6.7MaX, whose `bands.x` crashed with a buffer-overflow abort in this runner environment. The QE workflow now installs the conda-forge QE 7.6 build.
- GPAW 26.11 uses its newer DFT-backed ASE calculator interface and does not expose the legacy `calculator.scf` attribute. The execution adapter now recognizes the new interface after a successful energy request, while retaining the legacy explicit SCF flag check.
- QE `projwfc.x` repeats a shell's `wfc` number for each magnetic component. Projection metadata validation now distinguishes the radial shell from its magnetic components, rejects duplicate orbital states, and keeps angular-momentum metadata consistent.
- Fat-band plotting now uses the validated fractional `BandPath` coordinates. Without overlap tracking it preserves original `projwfc.x` eigenstate ordering; with overlap tracking it uses the explicit mapping onto `bands.x` ordering.

**Quantum ESPRESSO 7.6 — PASSED**
- Actions run: [46956352037](https://github.com/benimprojem/MolecularLab/actions/runs/46956352037)
- Artifact: [QE run outputs, logs, manifest and fat-band SVG](https://github.com/benimprojem/MolecularLab/actions/runs/46956352037/artifacts/15646633349)
- Silicon primitive cell, PBE, Si PBE USPP from Debian SSSP 1.3.0 / PSlibrary 1.0.0; SHA-256 is recorded in the manifest.
- `ecutwfc=44 Ry`, `ecutrho=176 Ry`, SCF mesh 4x4x4.
- SCF converged in 7 iterations; total energy `-310.5629559763869 eV`.
- BANDS, `bands.x`, `projwfc.x`, projection parsing/join and fat-band SVG generation all completed. Manifest status is `succeeded`, `converged=true`.

**GPAW 26.11 — PASSED**
- Actions run: [46956352017](https://github.com/benimprojem/MolecularLab/actions/runs/46956352017)
- Artifact: [GPAW run log and manifest](https://github.com/benimprojem/MolecularLab/actions/runs/46956352017/artifacts/15645507865)
- Same two-atom primitive Si cell, PBE, plane-wave mode, 350 eV, 4x4x4 k-mesh; GPAW 26.11.0 and PAW setup package 1.2.1.
- SCF converged in 10 iterations; total energy `-10.601946805603273 eV`. Manifest status is `succeeded`, `converged=true`.

**Code/desktop CI on the latest tested commit:** Python tests passed in [46956359204](https://github.com/benimprojem/MolecularLab/actions/runs/46956359204); desktop Qt/OpenGL smoke passed in [46956359197](https://github.com/benimprojem/MolecularLab/actions/runs/46956359197).

These are real solver smoke tests, not production convergence evidence. QE and GPAW absolute total energies are not directly comparable because their USPP/PAW reference energies differ. Cutoff, charge-density cutoff and k-point convergence series, plus independent lattice/path and physical-property checks, remain outstanding.


## 15. Real QE/GPAW cutoff and k-mesh convergence series (2026-12-02)

Added `examples/silicon_convergence.py` and
`.github/workflows/real-convergence.yml`. The workflow runs five/six real
SCF calculations per backend, retains each run's log and a JSON summary, and
reports adjacent energy changes in meV/atom. The first 4/6/8 mesh series showed
that 8x8x8 was not yet adequate (about 10 meV/atom from 6x6x6 to 8x8x8), so
the series was refined: cutoff tests were moved to an 8x8x8 mesh and k-mesh
tests were extended to 10x10x10, 12x12x12 and 16x16x16.

**Refined convergence run:** [46957544675](https://github.com/benimprojem/MolecularLab/actions/runs/46957544675)

QE 7.6:
- Artifact: [QE convergence logs and manifest](https://github.com/benimprojem/MolecularLab/actions/runs/46957544675/artifacts/15645349027)
- Cutoff series at 8x8x8: 44/176, 50/200 and 60/240 Ry. Adjacent energy changes: 0.283 and 0.158 meV/atom.
- K-mesh series at 60/240 Ry: 8, 10, 12 and 16 per axis. Adjacent changes: 1.582, 0.290 and 0.072 meV/atom.

GPAW 26.11:
- Artifact: [GPAW convergence logs and manifest](https://github.com/benimprojem/MolecularLab/actions/runs/46957544675/artifacts/15645878838)
- Cutoff series at 8x8x8: 350, 450 and 550 eV. Adjacent energy changes: 0.444 and 0.272 meV/atom.
- K-mesh series at 550 eV: 8, 10, 12 and 16 per axis. Adjacent changes: 1.617, 0.309 and 0.086 meV/atom.

Both backends therefore show cutoff changes below 1 meV/atom across the tested cutoff steps, and the last two k-mesh refinements (10->12 and 12->16) are below 1 meV/atom. The 8->10 change remains above the tolerance, confirming that 8x8x8 is too coarse. The 12x12x12 and 16x16x16 results are mutually stable at the selected 1 meV/atom threshold.

These runs hold the ideal 5.431 Å lattice fixed. They do not yet establish the equilibrium lattice parameter, a fully relaxed structure, a publication-quality band gap or agreement with experiment. QE and GPAW absolute energies remain non-comparable because the USPP and PAW energy references differ. The convergence workflow and artifacts should be retained as reproducible numerical evidence, not as a universal preset for other materials or pseudopotentials.


## Magnetic BANDS checkpoint — 2026-12-03

GPAW preparation now forwards explicit per-site initial moments to ASE via
`Atoms.set_initial_magnetic_moments`, preserving crystal site order and using
zero for unspecified sites when any site moment is supplied. The adapter rejects
site moments unless spin-polarized mode is enabled. Regression tests cover this
mapping. Added `examples/gpaw_alpha_fe_spin_bands.py`, which loads the bundled
alpha-Fe bcc structure, seeds 2.2 μB per Fe, executes a spin-polarized PBE
band path and requires finite data plus measurable up/down splitting. The real
GPAW workflow now runs this example and uploads its manifest/log. This is an
attempted magnetic smoke validation; the milestone remains open until the run
passes and its output is inspected. No magnetic ground-state or convergence
claim is made.


### Magnetic BANDS reference result (2026-12-03)

The GPAW 26.11.0 alpha-Fe bcc spin-polarized BANDS workflow passed in CI
(run 47157283715; artifact 15750219043). The SCF converged in 17 iterations.
The final total magnetic moment was 4.199052 μB per conventional cell, with
local Fe moments 2.145468 and 2.145466 μB. The band manifest reports a maximum
same-index up/down energy difference of 2.744074 eV. The run log and manifest
were inspected. This closes only the real-reference smoke-validation item;
magnetic ordering comparisons and systematic cutoff/k-point convergence remain
outside this milestone.

**User-requested next phase:** after every item in §6 is completed or explicitly
scoped/deferred, perform a comprehensive project-wide audit. Produce a structured
inventory of implemented capabilities, validation evidence, partial/incomplete
features, missing workflows, technical debt, and prioritized remaining work;
then use that inventory as the basis for the next roadmap rather than extending
§6 indefinitely.


### Projection scope clarification (2026-12-03)

The §6 projection milestone was split to avoid duplicating an existing feature.
Collinear k-resolved QE atomic projections are already implemented and explicitly
validated in `qe_projection.py`: both legacy and EIGENSTATES/PROJS XML layouts
are parsed, complex amplitudes and raw weights are retained for each
spin/k-point/band/projector, and coefficient-grid completeness plus k-point
sequence consistency are checked. The remaining open work is specifically
fully relativistic/non-collinear spinor projections. Four-component QE spinor
input is currently rejected intentionally; it must not be treated as supported
until the data model, parser, analysis/visualization and a real solver reference
are added.


## 16. Material Discovery and running-job cancellation (2026-12-03)

### Material Discovery UI increment
- Candidate selection now enables a 3-D structure preview when a structure file is available. Bundled package structures are resolved through `importlib.resources`; project-local paths are resolved under the active project root and reject traversal outside that root.
- Candidate selection also enables verified-recipe inspection only when a bundled recipe is linked to that exact structure. The inspection dialog shows backend/version/task, XC functional, pseudopotential and license metadata, smoke settings, expected artifacts, validation run and scientific limitations. Recipe lookup order is deterministic.
- Regression coverage checks the bundled Si structure preview, verified recipe selection, missing-recipe behavior and project-path traversal rejection.
- Candidate hand-off is now wired: `Use in Calculation Setup` imports the selected bundled/project structure into the active project, registers it in project metadata and selects it in the calculation setup panel. It does not auto-queue or auto-run; users must review backend settings, pseudopotentials and preflight themselves. Repeated selection reuses the existing identical structure instead of duplicating metadata. The Qt hand-off smoke passed in [47196518347](https://github.com/benimprojem/MolecularLab/actions/runs/47196518347); a repeat-click regression check is in the latest run [47196664800](https://github.com/benimprojem/MolecularLab/actions/runs/47196664800).

### QE running-process cancellation
- Added a cancellation event from the desktop worker to the DFT execution adapter. QE SCF/RELAX/VC_RELAX now runs in a dedicated process group when cancellation is enabled.
- On user stop, POSIX process groups receive SIGTERM and then SIGKILL after a bounded grace period; Windows uses `taskkill /T /F` to stop the process tree. The job is persisted as `CANCELLED`, with its log and execution summary retained.
- Queued jobs remain cancellable before execution. PREPARING jobs can be stopped before solver start. Running QE jobs can be stopped through the Jobs panel. The desktop worker pool is conservatively capped at one concurrent DFT job until backend-specific memory estimates and configurable resource slots are added.
- Historical note, superseded by the 2026-12-07 safe-stop integration above: GPAW now observes cancellation after active SCF returns and at ASE ionic-step observer boundaries, saves a restart snapshot and persists it as a job output. It still cannot be force-stopped during an active SCF, and automatic checkpoint restore/full optimizer-state resume is not implemented.
- Tests cover process-tree stop behavior and persistence of cancellation before solver start. CI for commit `7eb5ba56da10dff8770d5285c3fcdaaf4a9ad437` passed: 586 passed/6 skipped with RDKit and 572 passed/12 skipped without RDKit. The final execution-control commit `f6317013a859f8d6415d64c64827dd47311baf1f` passed Python CI (586 passed/6 skipped with RDKit; 572 passed/12 skipped without RDKit) and Qt/OpenGL smoke [47196078847](https://github.com/benimprojem/MolecularLab/actions/runs/47196078847). The preceding cancellation-specific Qt test run also passed at [47195906465](https://github.com/benimprojem/MolecularLab/actions/runs/47195906465).


## 17. H2 basis/cutoff and vacuum convergence studies (2026-12-03)

- Added `examples/gpaw_h2_basis_vacuum_convergence.py` and `.github/workflows/gpaw-h2-convergence.yml`: fixed-geometry neutral-singlet H2 single-points at 0.74 Å, PBE/LCAO, PAW pseudo-partial-wave default (`basis=None`) and DZP bases with 5/8/11 Å vacuum padding. The first attempt requested TZDP, which is not included in the installed GPAW data bundle; it was replaced with the always-available default PAW basis. Each run records energy, force, SCF iterations and log.
- Added `examples/qe_h2_cutoff_vacuum_convergence.py` and `.github/workflows/qe-h2-convergence.yml`: fixed-geometry neutral-singlet H2 single-points at 0.74 Å, PBE/USPP, 60/221, 80/320 and 100/400 Ry cutoffs at 8 Å vacuum, then 80/320 Ry at 10/12 Å vacuum. The H UPF is checksum-pinned.
- Both studies are fixed-geometry sensitivity diagnostics, not geometry optimizations and not cross-backend absolute-energy comparisons. They separate basis/cutoff effects from vacuum effects and retain each solver log.
- QE real run passed: [47197474975](https://github.com/benimprojem/MolecularLab/actions/runs/47197474975), artifact 15770974568. All five SCF calculations converged. At 8 Å vacuum, 60/221→80/320 and 80/320→100/400 Ry adjacent energy changes are 0.299 and 0.317 meV. At 80/320 Ry, 8→10 and 10→12 Å vacuum changes are 0.00259 meV each. This is fixed-geometry H2 single-point sensitivity only; relaxed geometry/force/vibration convergence remains open. The initial GPAW attempt [47197311601](https://github.com/benimprojem/MolecularLab/actions/runs/47197311601) exposed unavailable `H.tzdp.basis` data and was not treated as a solver failure. The corrected PAW-default/DZP retry is [47199138635](https://github.com/benimprojem/MolecularLab/actions/runs/47199138635).


## 18. Real metallic Al Fermi-surface smoke (2026-12-03)

- Added `examples/gpaw_al_fermi_surface.py` and `.github/workflows/gpaw-al-fermi-surface.yml`.
- Real GPAW 26.11.0 PBE plane-wave calculation for primitive fcc Al passed in [run 47197987000](https://github.com/benimprojem/MolecularLab/actions/runs/47197987000), artifact 15769719385. SCF converged in 9 iterations on a symmetry-off 12×12×12 full-zone mesh (1,728 k-points); Fermi level 6.97296951 eV.
- Bands 2 and 3 cross the Fermi level. Periodic marching-tetrahedra extraction returned 4,968 and 576 triangles, respectively. The JSON artifact and GPAW log were downloaded and inspected.
- Real GPAW mesh-density matrix passed [run 47774613764](https://github.com/benimprojem/MolecularLab/actions/runs/47774613764), artifacts 16039118127 (8³), 16040135870 (12³), 16040725729 (16³). All three converged in 9 SCF iterations. Total energies per primitive cell: −3.73135056, −3.74450849, −3.74229574 eV; Fermi levels: 7.14232179, 6.97296951, 7.13662216 eV. Band-2 surface areas: 24.3376, 25.1193, 24.3909 Å⁻²; band-3 areas: 0.6916, 0.3182, 2.0729 Å⁻². These mesh-to-mesh oscillations are substantial, especially EF and the small band-3 sheet; 8³/12³/16³ do not establish convergence. Triangle counts increase with mesh and are not themselves a convergence metric. The 20³ run (8,000 k-points) completed in 9 SCF iterations: total energy −3.73605619 eV, EF 7.14743138 eV, band-2 area 24.3942 Å⁻² and band-3 area 3.2540 Å⁻². Relative to 16³, energy changes by 6.2395 meV/cell, EF by 10.809 meV, and band-3 area continues growing; this reinforces non-convergence. The corrected 20³/24³ run [47777569048](https://github.com/benimprojem/MolecularLab/actions/runs/47777569048) completed (9 SCF iterations each), artifacts 16042515245 and 16042035908. 20³: E −3.73605619 eV/cell, EF 7.14743138 eV, band-2/3 areas 24.3942/3.2540 Å⁻². 24³: E −3.73504780 eV/cell, EF 7.10690564 eV, band-2/3 areas 24.6880/3.5001 Å⁻². The 20³→24³ differences are 1.008 meV/cell in energy, −40.526 meV in EF, +1.20% band-2 area and +7.56% band-3 area; from 16³→24³ band-3 area rises by 1.4272 Å⁻². These results do not establish convergence. The real triangle JSON artifacts were downloaded and their schema/summary inspected. A dedicated 24³ smearing-width study (0.02/0.05/0.10 eV) was added in `.github/workflows/gpaw-al-fermi-smearing-study.yml`; run [47788957646](https://github.com/benimprojem/MolecularLab/actions/runs/47788957646) is in progress. A periodic topology sanity check found zero degenerate triangles and exactly two incident triangles per unique periodic edge for both meshes. Band 2 has one connected component at both grids; band 3 has 36 components at 20³ and 24 at 24³ (Euler characteristic 2 per component), a mesh-sensitive change that reinforces the non-convergence conclusion. These are discretized mesh components, not validated physical pocket counts; overlap tracking is still needed.
- Scope: the original 12×12×12 run closes only the first metallic mesh/Fermi-surface execution reference. Band crossings/degeneracies are not tracked, and no transport or experimental validation is implied. Qt/OpenGL Fermi-surface rendering remains open.
