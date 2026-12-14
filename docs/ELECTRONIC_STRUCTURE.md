<!-- Project: Molecular Lab | Version: 0.1 | Rev.: 05 -->

# Electronic-Structure Result Model

## Scope

This module defines normalized records for periodic electronic-structure calculations and a conservative band-edge screening helper. It is a data/analysis layer only: no DFT calculation is performed by constructing these objects.

## Band structure

- **KPoint** stores three fractional reciprocal-space coordinates and a positive integration weight.
- **BandChannelData** stores band energies in eV as a bands-by-k-points array for one spin channel. Optional occupations retain the backend occupancy scale through maximum_occupation (commonly 0–2 for spin-degenerate data or 0–1 for a single spin channel).
- **BandStructureData** groups k-points and spin channels and can retain Fermi level, occupation tolerance, method, backend/version, exchange-correlation approximation, pseudopotential set, and notes.
- **BandGapAssessment** reports gap, metallic, or undetermined; indirect and direct gaps when available; VBM/CBM energies and sampled k-point indices.

The assess_band_gap helper uses occupation information when present. Partial occupations are not automatically labelled metallic because finite-temperature or smearing schemes can create fractional values in otherwise gapped systems. A partial state at the supplied Fermi level is labelled metallic; otherwise the result remains undetermined until smearing/temperature context is available. If occupations are absent, an explicit Fermi level is required to separate occupied and unoccupied states. If the global valence/conduction edges overlap within the configured tolerance, the result is metallic. Missing evidence yields undetermined.

The direct gap is the minimum occupied-to-unoccupied separation at the same sampled k-point; the indirect gap is global CBM minus global VBM. These are estimates over the supplied k-point set, not guarantees that the true extrema were sampled. A production adapter must record k-point convergence and whether supplied points form a path, integration mesh, or combined dataset. Spin-channel edge extrema are combined for the global indirect gap; the reported direct gap is evaluated within each spin channel at a common sampled k-point. This convention should be revisited for non-collinear or spin-mixing calculations.

## Full 3-D reciprocal meshes, interpolation and effective mass

A high-symmetry path and a full Brillouin-zone mesh are different sampling objects. Do not pass a path-only BandStructureData object to a 3-D analysis and infer missing points.

- BandStructureMesh stores a complete regular 3-D grid with shape (n1,n2,n3), a fractional shift, spin-resolved band energies, per-point weights and Cartesian reciprocal basis vectors in Å⁻¹.
- Mesh coordinates are fractional reciprocal coordinates: ((i+s1)/n1, (j+s2)/n2, (k+s3)/n3), wrapped modulo one.
- Flattening is ((i*n2)+j)*n3+k; the third index varies fastest. Weights are preserved exactly and are not silently normalized.
- interpolate_band_energy performs periodic trilinear interpolation from the eight surrounding grid vertices. It is a simple piecewise-linear estimate, not a plane-wave or Wannier interpolation.
- calculate_effective_mass uses periodic central finite differences at a sampled local minimum (electron mass) or maximum (hole mass). It transforms the fractional-coordinate Hessian through the explicit reciprocal basis and returns the Cartesian mass tensor and principal masses in units of m_e.

Effective masses are local finite-difference estimates. They are sensitive to mesh spacing, band crossings, degeneracy and the selected extremum. A converged result requires mesh refinement and a stable extremum/band identity. The synthetic analytic tests validate the formulas and coordinate transform; they do not establish convergence for a real material.

- extract_fermi_surface applies periodic marching tetrahedra to one spin channel and one band on a full 3-D mesh. Each cell is split into six tetrahedra; edge crossings are linearly interpolated to produce independent triangles in fractional reciprocal coordinates. The output preserves unwrapped coordinates at periodic seams.

This is a visualization-level piecewise-linear isosurface. It does not track band identity through crossings, weld mesh vertices, perform plane-wave/Wannier interpolation, or establish a converged Fermi surface. A reliable material result still needs a dense, converged mesh and solver-specific band tracking.
## Density of states

- **DensityOfStatesChannel** stores non-negative total DOS values in states/eV for one spin channel.
- **ProjectedDOSRecord** stores atom index, element, pseudopotential wavefunction index, angular momentum, spin channel, local orbital DOS and (2l+1) angular components.
- **ProjectedDensityOfStatesData** groups atom/orbital records on a shared energy grid, with Fermi level and backend provenance.
- **DensityOfStatesData** stores a strictly increasing energy grid, spin channels, optional Fermi level, projection label, normalization description, and solver metadata.

The normalization must state whether DOS is per cell, atom, formula unit, or another convention. Projected DOS must preserve the projection definition (atom, orbital, spin, or other projector) in metadata/notes. The initial model does not integrate DOS, infer carrier density, or estimate mobility.

## Scientific limitations

- DFT band gaps depend on functional, pseudopotential, basis/cutoff, k-point sampling, smearing, spin treatment, and structural model. Standard semilocal DFT commonly underestimates many semiconductor gaps; the app must report the method rather than present a computed value as an experimental gap.
- A finite k-point path can miss a band extremum. Direct/indirect classification is only as reliable as the underlying sampling and band interpolation.
- A Fermi level alone is a weaker fallback than explicit occupations, particularly for smeared metallic systems. Adapters should supply occupations whenever available.
- SOC, non-collinear magnetism, hybrid functionals, GW, excitonic effects, finite temperature, disorder, defects, and strong correlation require explicit method support and cannot be assumed.
- DOS at the Fermi level can be useful evidence but must not silently override a band-edge assessment; transport classification is separate.
- A band gap does not by itself establish conductivity, mobility, semiconductor quality, or device behavior.

## Current status

Implemented: standard-library records and tests for k-points, spin-resolved bands, occupation arrays, direct/indirect gap screening, total DOS, atom/orbital-resolved PDOS, full regular 3-D reciprocal meshes, periodic trilinear band interpolation, local effective-mass tensors, and marching-tetrahedra Fermi-surface extraction.

Partially implemented: QE BANDS, total DOS, collinear scalar-relativistic atom/orbital PDOS and k-resolved collinear atomic projections; GPAW BANDS, total DOS, atom/orbital PDOS and collinear spin-polarized BANDS. A real GPAW full-zone silicon mesh/interpolation smoke workflow passed. A real PBE/GPAW primitive-fcc Al calculation now also passes full-zone 12×12×12 sampling and marching-tetrahedra Fermi-surface extraction: run [47197987000](https://github.com/benimprojem/MolecularLab/actions/runs/47197987000), artifact 15769719385. GPAW 26.11.0 converged in 9 SCF iterations; Fermi level 6.97296951 eV; bands 2 and 3 cross the Fermi level and yield 4,968 and 576 triangles respectively. This validates a real metallic data path and non-empty surface extraction, not mesh convergence, band-identity tracking or quantitative Fermi-surface topology. Not implemented: fully relativistic j-resolved and non-collinear spinor projections, mesh-density convergence of effective masses/Fermi surfaces, solver-specific band tracking across crossings, optical transitions, or experimental validation.


## Real GPAW silicon full-zone mesh reference (2026-12-07)

The GPAW real-reference bundle from [run 47786991785](https://github.com/benimprojem/MolecularLab/actions/runs/47786991785), artifact 16045126951, includes a symmetry-off 4×4×4 full-zone Si mesh. GPAW 26.11.0/PBE/PW 350 eV converged in 10 SCF iterations; total energy is −10.6019468070 eV/cell and EF 5.6612761101 eV. The mesh reference contains 64 weighted k-points and reciprocal basis metadata. This is a solver/output-ingestion smoke reference, not a dense-mesh convergence result or a band-gap validation.


## Quantum ESPRESSO output ingestion

The QE adapter's parsed BANDS result currently uses the .gnu output produced by bands.x. Its first column is cumulative path distance, not a Cartesian or fractional reciprocal vector; the common KPoint record therefore includes a coordinate-system label. The energies are stored in eV.

The total-DOS parser reads the energy and DOS columns in eV and states/eV. Spin-polarized tables are represented as separate up/down channels. Integrated-DOS columns are ignored because the current common DOS model does not yet carry integrated counts. The parser attaches a Fermi level only when explicitly reported; it does not synthesize a mid-gap reference.


## Projected density of states

The QE PDOS adapter uses `projwfc.x` output files. Each record preserves the one-based atom index, element, pseudopotential wavefunction index, angular momentum (l), spin channel, local DOS and the (2l+1) angular components. Collinear spin-polarized output keeps spin-up and spin-down separate. QE's p and d component ordering is retained as documented; f components are kept as generic angular labels.

The decomposition depends on the pseudopotential atomic wavefunctions and projection procedure. It is not a unique observable assignment of electronic charge to atoms or orbitals. j-resolved relativistic and k-resolved output are not yet supported. See [QE projwfc.x documentation](https://www.quantum-espresso.org/Doc/INPUT_PROJWFC.html).\n\nThe analysis helpers in `molecular_lab.calculations.pdos_analysis` sum projected components by element or atom while retaining angular momentum and spin channels. They also integrate a supplied PDOS curve over an energy window using trapezoidal integration with interpolated boundaries. These are numerical summaries of the supplied projections, not independent physical observables. See [PDOS Aggregation and Energy-Window Analysis](PDOS_ANALYSIS.md).


## Band-edge / PDOS correlation

The `analyze_band_edge_pdos` helper connects a sampled band-gap assessment to element/atom and orbital PDOS integrals in configurable windows below the VBM and above the CBM. It preserves spin and orbital channels. The PDOS energy-axis shift is explicit, and both windows must be covered by the PDOS grid.

This is energy-resolved correlation, not k-resolved band character. It cannot tell which orbital forms a particular band at a particular k-point; that requires k-resolved band-projection output. Compatibility of structures, pseudopotentials, functionals and energy references remains the caller's responsibility.

## K-resolved fat bands

The k-resolved fat-band projection model is documented in [FAT_BANDS.md](FAT_BANDS.md). `qe_projection.py` parses the complex atomic-wavefunction coefficients from `atomic_proj.xml` and joins their one-based projector indices to the atom/orbital state definitions printed by `projwfc.x`. `fatband.py` joins the resulting weights to the matching `BandStructureData` by spin channel, band index, and k-point order. Raw weights are retained without forced normalization. This is separate from energy-resolved PDOS and requires projection and band data from the same saved QE calculation.


## Fermi-surface mesh diagnostics and viewer (2026-12-07)
**Fermi-surface empty-band method validation (2026-12-14):** Requiring all six bands to converge inside the metallic SCF cycle stalled and was abandoned. The corrected workflow converges the ground-state density using occupied bands, then obtains empty states by exact diagonalization of the fixed plane-wave Hamiltonian with `diagonalize_full_hamiltonian(nbands=...)` (commit [d9ba6e7](https://github.com/benimprojem/MolecularLab/commit/d9ba6e7af8d4c51ff845d36b2a5185077580595e)). Real GPAW 26.11.0 validations completed successfully: 20³/24³ at 0.05 eV in [49314101103](https://github.com/benimprojem/MolecularLab/actions/runs/49314101103), and 24³ smearing widths 0.02/0.05/0.10 eV in [49314101045](https://github.com/benimprojem/MolecularLab/actions/runs/49314101045). Each SCF converged in 9 iterations; the fixed-potential exact-diagonalization step completed. At 0.05 eV, 20³: E −3.73605619 eV/cell, EF 7.14743138 eV, band-2/3 areas 24.39418/3.25399 Å⁻²; 24³: E −3.73504780 eV/cell, EF 7.10690564 eV, areas 24.68796/3.50011 Å⁻². The 20³→24³ area changes (+1.20% and +7.56%) and EF shift (−40.526 meV) show that the Fermi surface is not yet mesh-converged. At 24³, the 0.02/0.05/0.10 eV smearing study gives band-3 areas 3.40455/3.50011/3.51198 Å⁻², confirming additional sensitivity. The extraction still uses fixed sorted band indices and lacks overlap-based band tracking; topology/pocket counts are not physically validated. Treat the result as a validated GPAW data path and mesh-dependent visualization, not a converged quantitative Fermi surface. See [GPAW's documented empty-band procedure](https://gpaw.readthedocs.io/tutorialsexercises/electronic/gw/gw.html).


**28³ Al Fermi-surface refinement (2026-12-14):** Real GPAW 26.11.0 run [49335992040](https://github.com/benimprojem/MolecularLab/actions/runs/49335992040), artifact 16785745363, completed with 9-step occupied-band SCF and fixed-potential exact diagonalization. At 0.05 eV the result is E −3.7361756317 eV/cell, EF 7.0968696188 eV, band-2 area 24.84546481 Å⁻² (26,232 triangles), and band-3 area 3.90231834 Å⁻² (5,088 triangles). Compared with 24³, ΔE = −1.128 meV/cell, ΔEF = −10.036 meV, band-2 area +0.64%, band-3 area +11.49%. The mesh remains unconverged, especially for band 3. Periodic topology checks found zero degenerate triangles, exactly two incident faces per unique edge, one band-2 component and 24 band-3 components with Euler characteristic 2 each. These are properties of the discretized, fixed-index surfaces—not proof of physical pocket identity. The one-off push trigger was removed; the workflow is manual-only. Further mesh sweeps are deferred until overlap-based band tracking and GPAW k-point/eigenvalue mapping are resolved.

## GPAW PAW-corrected neighboring-k-point overlaps

GPAW exposes `get_wannier_integrals(spin, k, k1, G_c, nbands)`, which evaluates the neighboring-k-point Bloch overlap matrix and adds the PAW augmentation correction. The correction uses the setup overlap matrices `dO_ii` and projector coefficients. GPAW documents a slow-phase approximation inside augmentation spheres and requires k-point parallelization to be disabled for this routine. See the [GPAW calculator API](https://gpaw.readthedocs.io/devel/paw.html) and [implementation](https://gpaw.readthedocs.io/_modules/gpaw/old/calculator.html).

The new `calculate_gpaw_neighbor_overlap_magnitudes()` adapter in `molecular_lab/calculations/gpaw_overlap.py` delegates to this GPAW routine, derives `G_c = k_target - k_source - reciprocal_shift` from GPAW's IBZ coordinate ordering, validates the returned square finite matrix, and returns absolute overlap magnitudes for the existing one-to-one band matcher. It does not calculate approximate pseudo-only overlaps. Synthetic adapter tests cover the index/shift contract and malformed results. **Real GPAW invocation and full-mesh overlap-graph validation remain open**; do not use the adapter's existence as evidence that Al bands have been tracked or that the Fermi surface has converged.

**Pipeline audit correction (2026-12-07):** The initial smearing matrix's 0.05 eV job completed its calculation but did not upload an artifact: the script intentionally writes the default 0.05 eV result to the unsuffixed `gpaw-al-fermi-mesh-24` directory, whereas the workflow expected a suffixed directory. The upload step used `if-no-files-found: warn`, masking the missing artifact. Fixed in commit [3be3785](https://github.com/benimprojem/MolecularLab/commit/3be3785f4908fa0bfe9702a3cd845a253e54e1dd): artifact path now matches the script and missing output is fatal. The 0.05 eV data itself is available from the corrected 24³ mesh repeat [47788938953](https://github.com/benimprojem/MolecularLab/actions/runs/47788938953); a post-fix matrix rerun is pending.

At fixed 24³, the available 0.02/0.05/0.10 eV results give EF 7.10080491/7.10690564/7.10773955 eV, band-2 area 24.7309/24.6880/24.6826 Å⁻² and band-3 area 3.4046/3.5001/3.5120 Å⁻². This indicates modest smearing sensitivity for band 2 and a larger (~3%) span for band 3. It does not account for the full mesh-density variation. The extraction currently selects fixed band indices from sorted eigenvalues and has no overlap-based band tracking; therefore band-3 component/pocket counts are not physically validated. A follow-up audit must verify GPAW k-point coordinate conventions and the mesh-to-eigenvalue ordering before using these surfaces quantitatively.


The real fcc-Al GPAW mesh series at 8³/12³/16³ passed SCF (9 iterations each), but the sampled Fermi levels oscillated (7.14232/6.97297/7.13662 eV). Band-2 area was 24.3376/25.1193/24.3909 Å⁻²; band-3 area changed 0.6916/0.3182/2.0729 Å⁻². The corrected 20³/24³ workflow [47777569048](https://github.com/benimprojem/MolecularLab/actions/runs/47777569048) passed for both meshes (9 SCF iterations each) and exported triangle JSON artifacts 16042515245 (20³) and 16042035908 (24³).

| Mesh | Total energy (eV/cell) | EF (eV) | Band 2 area (Å⁻²) | Band 3 area (Å⁻²) |
|---:|---:|---:|---:|---:|
| 16³ | −3.74229574 | 7.13662216 | 24.3909 | 2.0729 |
| 20³ | −3.73605619 | 7.14743138 | 24.3942 | 3.2540 |
| 24³ | −3.73504780 | 7.10690564 | 24.6880 | 3.5001 |

From 20³ to 24³, total energy changes by 1.008 meV/cell, EF by −40.526 meV, band-2 area by +0.2938 Å⁻² (about 1.2%), and band-3 area by +0.2461 Å⁻² (about 7.6%). From 16³ to 24³, EF differs by −29.717 meV and band-3 area by +1.4272 Å⁻². The small band-3 sheet continues to change substantially; this series is **not converged**. Increasing only the mesh density has not produced stable EF or topology. A real GPAW smearing sensitivity workflow has now been added: fixed 24³ full-zone Al, Fermi-Dirac widths 0.02/0.05/0.10 eV, run [47788957646](https://github.com/benimprojem/MolecularLab/actions/runs/47788957646). It is running at hand-off; no width trend is claimed until all artifacts are inspected. Compare EF, band-2/3 areas and mesh topology—not triangle count alone.

The Results panel includes a read-only interactive Fermi-surface mesh viewer. Its JSON input format is `molecular-lab-fermi-surface-mesh/v1`, with `bands[].band_index`, triangle coordinates and an optional reciprocal-lattice matrix. The real 20³ and 24³ exports contain 13,512/18,696 band-2 triangles and 1,776/2,832 band-3 triangles respectively; JSON files are about 1.89/3.51 MB. The mesh files are schema-shaped and generated successfully, while current automated viewer tests exercise synthetic meshes; a real-artifact interactive visual inspection is still outstanding. Mesh triangles are a piecewise-linear visualization, not a Wannier/plane-wave interpolant; band indices are not overlap-tracked through crossings or degeneracies.

A periodic topology sanity check was run directly on the downloaded 20³/24³ triangle JSON (fractional vertices quantized and identified modulo 1): both meshes have zero degenerate triangles, and every unique edge has incidence exactly 2 (no boundary or >2-incidence edges). Band 2 forms one connected component in both meshes. Band 3 forms 36 closed components at 20³ but 24 at 24³; each detected component has Euler characteristic 2 in this triangulation. This is a useful structural check on the exported surfaces, but the change in pocket count is further evidence that the small band-3 topology is mesh-sensitive. These are mesh-derived components, not validated physical pocket counts; overlap-based band tracking and dense-grid confirmation remain required.
