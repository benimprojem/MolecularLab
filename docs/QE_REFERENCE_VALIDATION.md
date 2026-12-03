# Real QE reference validation: silicon fat bands

This procedure documents the real-solver validation path beyond synthetic/mocked
tests. The dedicated GitHub Actions workflow installs QE 7.6, validates the pinned
UPF already bundled in the repository and runs the complete smoke pipeline. Passing this smoke test
does not replace cutoff/k-point convergence or independent scientific checks.

## 1. Requirements

- A working Quantum ESPRESSO installation with `pw.x`, `bands.x` and
  `projwfc.x` available on `PATH` (or pass explicit executable paths).
- Python dependencies installed for Molecular Lab, including ASE.
- The bundled silicon **PBE** UPF is available at
  `molecular_lab/materials/data/pseudopotentials/Si.pbe-n-rrkjus_psl.1.0.0.UPF`.
  It is GPL-2.0-or-later; retain its license and provenance if selecting another UPF.
- The exact `ecutwfc` and `ecutrho` recommendations for that pseudopotential.
  Do not copy cutoffs from another UPF, even if the filenames look similar.

## 2. Run the smoke test

From the repository root:

```bash
python examples/qe_silicon_fatbands.py \
  --pseudo molecular_lab/materials/data/pseudopotentials/Si.pbe-n-rrkjus_psl.1.0.0.UPF \
  --pseudo-family "SSSP 1.3.0 / PSlibrary 1.0.0" \
  --pseudo-source "Debian quantum-espresso-data-sssp 1.3.0-3" \
  --ecutwfc-ry 44 \
  --ecutrho-ry 176
```

The example builds the two-atom primitive diamond cell, copies the selected UPF
into the runner's `pseudo/` directory, records its SHA-256 checksum, and runs:

1. SCF with the supplied Monkhorst-Pack mesh;
2. `pw.x` BANDS along a deliberately short fractional-coordinate
   `Γ-X-L-Γ` smoke-test path;
3. `bands.x` for the conventional band output;
4. `projwfc.x` for atomic/orbital projections;
5. the Molecular Lab fat-band parser, plot-data preparation and SVG renderer.

The short path verifies the integration and coordinate hand-off; it is not a
complete publication-quality silicon band path. The default lattice parameter
(5.431 Å) is a starting value, not a claim of a relaxed or converged structure.

## 3. Required evidence to record

For every real run, retain:

- QE version and executable paths;
- UPF source, license, family/release, filename and SHA-256 checksum;
- lattice parameter and cell vectors;
- `ecutwfc`, `ecutrho`, k-point mesh and band-path coordinates;
- full SCF, BANDS, `bands.x` and `projwfc.x` stdout/stderr;
- whether each stage ended normally and the resulting total energy;
- the generated `atomic_proj.xml`, `.gnu` output and SVG.

The runner currently expects the pseudopotential file under `<workdir>/pseudo`
and the saved calculation under `<workdir>/tmp/molecular_lab.save`.

## 4. Convergence and scientific checks (separate from smoke test)

A successful process exit only verifies that the workflow ran. Before treating
the band structure as a scientific result:

- converge `ecutwfc` and `ecutrho` using the selected UPF's recommendations;
- converge the SCF k-point mesh and check total-energy stability;
- verify the lattice parameter against a separately converged relaxation or a
  cited reference;
- use a complete, crystallographically verified silicon high-symmetry path;
- compare the resulting gap and dispersion with an identified reference method,
  while accounting for the known PBE band-gap underestimation;
- inspect projection weights and confirm that atom/orbital labels and state
  counts match the same saved BANDS calculation.

Do not interpret fat-band weights as unique observables: they depend on the
pseudopotential/projector construction. Do not claim experimental agreement
from this smoke test.

## 5. Current adapter detail

`DFTCalculationSettings.charge_density_cutoff` is optional. When supplied, the
QE adapter writes `ecutrho` in Ry after unit conversion and validates that it
is not below `ecutwfc`. The value is not guessed automatically because the
appropriate ratio depends on the selected pseudopotential family.


## 6. Preflight checks before BANDS calculations

Before starting the prerequisite SCF stage, the BANDS runner now checks:

- that the working directory exists;
- that the structure and settings have matching pseudopotential references;
- that each structure element's UPF file exists under `<workdir>/pseudo`;
- that ASE is discoverable;
- that `pw.x` and `bands.x` are resolvable;
- and, when `FAT_BAND_STRUCTURE` is requested, that `projwfc.x` is also resolvable.

If any prerequisite is missing, the workflow returns
`BACKEND_UNAVAILABLE` with a stage-oriented list of problems and does not
start SCF. Plain BANDS requests do not require `projwfc.x`.
This is an environment/file preflight, not a guarantee that the executables
will run successfully or that the pseudopotential is scientifically suitable.


## 7. Reproducible reference input supplied by the project

A real-solver CI workflow is available at `.github/workflows/qe-real-smoke.yml`.
It validates and uses the silicon UPF bundled in the repository as a separately licensed data asset; no pseudopotential download is required.

Pinned reference file:

- Filename: `Si.pbe-n-rrkjus_psl.1.0.0.UPF`
- Source package: Debian `quantum-espresso-data-sssp 1.3.0-3`
- Direct file: https://sources.debian.org/data/main/q/quantum-espresso-data-sssp/1.3.0-3/Si.pbe-n-rrkjus_psl.1.0.0.UPF
- Element / XC / type: Si / PBE / ultrasoft (USPP)
- UPF header suggested minimums: `ecutwfc=44 Ry`, `ecutrho=175 Ry`
- CI smoke-test values: `ecutwfc=44 Ry`, `ecutrho=176 Ry` (rounded upward)
- PSlibrary 1.0.0 license: GPL-2.0-or-later; cite A. Dal Corso, Comput. Mater. Sci. 95, 337 (2014).

The bundled file is identity-pinned by both byte size and SHA-256 in tests and CI.
Verified file identity: 1,299,382 bytes; SHA-256
`ae3aefd0811f9499dbc4a72f1f9ae02ef4fc7f3568bf6f559b68668719c69e2b`.
The same provenance is stored in
`molecular_lab/materials/data/pseudopotentials/si_pbe_sssp_1.3.0.json` and
checked by `tests/test_materials_pseudopotential_manifest.py`. The UPF is bundled in the repository with its GPL-2.0-or-later license text and
third-party notice. The real QE 7.6 workflow validates the local file and runs
without downloading the scientific input. The short 4x4x4 SCF mesh and Γ-X-L-Γ path are deliberately
smoke-test settings, not converged production parameters. The run must still
be followed by cutoff and k-point convergence tests before scientific use.


## 8. Completed real-solver smoke test (initial run 2026-12-02; bundled-input rerun 2026-12-03)

The project completed the real silicon fat-band pipeline with Quantum ESPRESSO
7.6 using the pinned Debian SSSP/PSlibrary Si PBE USPP.

- Initial Actions run: https://github.com/benimprojem/MolecularLab/actions/runs/46956352037
- Bundled offline-input rerun: https://github.com/benimprojem/MolecularLab/actions/runs/47012392281
- Real-data advisory tracking rerun: https://github.com/benimprojem/MolecularLab/actions/runs/47016245206
- Tracking artifact: https://github.com/benimprojem/MolecularLab/actions/runs/47016245206/artifacts/15677765634
- Uploaded artifact: https://github.com/benimprojem/MolecularLab/actions/runs/46956352037/artifacts/15646633349
- Manifest: `calculations/qe-silicon-fatbands/results/run_manifest.json`
- SCF converged in 7 iterations; total energy: `-310.5629559763869 eV`.
- The BANDS, `bands.x`, `projwfc.x`, original-state projection join and
  fat-band SVG stages all completed successfully.
- The workflow records the UPF SHA-256 and complete calculation settings. It also writes `fatband-character-tracking.json`: the latest real run contains 76 advisory track points (19 k-points × 4 bands), of which 22 are flagged ambiguous. These are projection-character assignments, not exact wavefunction-overlap identities.

Two issues were corrected during this validation: the Ubuntu apt-provided
QE 6.7MaX binary crashed in `bands.x`, so CI now installs QE 7.6 from
conda-forge; and the projection parser now treats repeated `wfc` shell
numbers with different magnetic components as valid distinct orbitals.
Fat-band plot coordinates are reconstructed from the exact fractional
`BandPath`.

The smoke run uses 44/176 Ry and a 4x4x4 mesh. These settings are not
converged production settings. Perform separate wavefunction-cutoff,
charge-density-cutoff and k-point convergence series before interpreting
small energy differences or presenting results as scientifically converged.


## 9. Completed cutoff and k-point convergence series (2026-12-02)

The dedicated workflow
`.github/workflows/real-convergence.yml` completed a real QE 7.6 PBE
silicon SCF series using the bundled, SHA-256-pinned Si USPP and fixed 5.431 Å primitive
cell. The workflow no longer downloads the pseudopotential at runtime.

- Initial Actions run: https://github.com/benimprojem/MolecularLab/actions/runs/46957544675
- Bundled-input rerun: https://github.com/benimprojem/MolecularLab/actions/runs/47015920097
- QE artifact: https://github.com/benimprojem/MolecularLab/actions/runs/47015920097/artifacts/15676626124
- Machine-readable report: `calculations/silicon-convergence/qe/convergence_manifest.json`

At 8x8x8, the 44/176, 50/200 and 60/240 Ry cutoff series changed by 0.283
and 0.158 meV/atom between adjacent settings. At 60/240 Ry, the 8, 10, 12
and 16 k-point meshes changed by 1.582, 0.290 and 0.072 meV/atom.

The 8x8x8 mesh is therefore too coarse for the selected 1 meV/atom target.
The 10->12 and 12->16 refinements are both below that threshold; 12x12x12
and 16x16x16 are mutually stable to this tolerance for this fixed-cell test.
The tested cutoff steps are also below 1 meV/atom.

This is a fixed-lattice energy-convergence check, not a lattice relaxation or
a universal recommendation. The 5.431 Å cell remains an input assumption;
other pseudopotentials, materials, structures and target properties require
their own convergence studies.


## Collinear spin-channel reference

The real QE 7.6 silicon workflow now runs both non-spin and collinear
spin-polarized fat-band cases using the bundled Si PBE UPF. The spin run
exercises `nspin=2`, separate `bands.x` `spin_component=1/2` outputs,
spin-resolved `projwfc.x` eigenvalues and atomic-projection joining, and
produces the spin-channel SVG plus advisory tracking JSON.

- Run: https://github.com/benimprojem/MolecularLab/actions/runs/47048486183
- The Si reference is nonmagnetic; it validates channel plumbing, not
  physically split magnetic bands.
- `starting_magnetization` is a per-species QE fraction (range [-1,1]) and is
  stored in the settings snapshot. QE 7.6 `bands.x` rejects constrained
  `tot_magnetization`; constrained spin BANDS remains unsupported.
