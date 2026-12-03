# Fat-Band Data Model

## Purpose

The fat-band layer associates each sampled band eigenstate with atomic
wavefunction projection weights. It is distinct from projected density of
states (PDOS): PDOS is energy-resolved and integrated/broadened over k-points,
whereas fat bands retain the k-point and band indices.

## Quantum ESPRESSO sources

- `atomic_proj.xml` supplies complex projection coefficients produced by
  `projwfc.x`.
- `projwfc.x` standard output supplies the mapping from each atomic
  wavefunction index to its atom, element and angular-momentum metadata.
- `BandStructureData` supplies band energies and the k-point axis from the
  matching `pw.x`/`bands.x` workflow.

The parser supports the newer `EIGENSTATES/PROJS/ATOMIC_WFC` layout and the
legacy `PROJECTIONS/K-POINT.N/(SPIN.N)/ATMWFC.N` layout. Header dimensions
may be XML attributes or child elements. Four spin components (non-collinear
or spinor data) are rejected explicitly until a spinor-aware model exists.

## Projection mathematics

For a complex projection coefficient

\[
c_{n\mathbf{k},a} = \operatorname{Re}(c) + i\operatorname{Im}(c),
\]

the raw projector weight is

\[
w_{n\mathbf{k},a} = |c_{n\mathbf{k},a}|^2
= \operatorname{Re}(c)^2 + \operatorname{Im}(c)^2.
\]

Weights belonging to the same atom and angular-momentum projector are summed
across matching pseudopotential atomic wavefunctions. The parsed records retain
the original real and imaginary parts.

## Index and unit conventions

- k-point indices in Molecular Lab are zero-based.
- Band indices and QE atomic-wavefunction indices are one-based.
- Band energies come from `BandStructureData` and remain in eV.
- Projection weights are dimensionless.
- Atom indices follow QE's one-based atom ordering.
- Spin channels are `total`, `spin_up`, or `spin_down` for the currently
  supported scalar/collinear cases.

## Validation and scientific limits

The parser validates the complete spin × k-point × band × atomic-projector
coefficient grid, unique one-based projector indices, finite complex amplitudes,
and the identity weight = real² + imaginary². The dataset validates a complete
and unique spin × k-point × band state grid, consistent atom/element labels and
unique atom/orbital contribution keys. When the crystal structure is supplied
to the builder, it also checks that QE atom indices cover every input site and
that the element at each index matches the input site ordering. The builder
validates the number of bands, k-points and spin channels. It joins by band index, k-point order and spin label; it does not match by approximate
energy. The caller must ensure that `atomic_proj.xml` and the supplied band
structure originate from the same saved `pw.x` calculation and exactly the
same k-point sequence. The projection XML coefficients alone do not provide
the plotted band-path distance.

Projection weights are not normalized automatically and their sum is not
required to equal one. Completeness depends on the pseudopotential's atomic
projector basis and the projection procedure. The stored `raw_weight` values
preserve the QE-derived quantities; visualization may derive a separate
normalized scale without overwriting them.

This first implementation supports collinear scalar-relativistic projections.
Fully relativistic j-resolved and non-collinear/spinor formats, band
interpolation, and automatic verification of the raw QE k-vector coordinate convention and
exact wavefunction-overlap eigenstate identity at band crossings remains unsupported. The advisory projection-character tracker is described below; it does not claim exact state identity.


## Execution workflow

A BANDS request opts into fat-band output by including
`DFTOutput.FAT_BAND_STRUCTURE` in `requested_outputs`. The QE runner then
executes:

1. SCF with `pw.x`.
2. The structured high-symmetry path with `pw.x` using `calculation='bands'`.
3. `bands.x` to produce the conventional `.gnu` band representation.
4. `projwfc.x` on the same saved BANDS wavefunctions.
5. Read `tmp/molecular_lab.save/atomic_proj.xml` and the state metadata/eigenvalue
   records printed by `projwfc.x`.
6. Build the `FatBandDataset` from the original QE eigenstate sequence.

The standard `band_structure` result is still populated from `bands.x`.
The fat-band energies are deliberately taken from the `projwfc.x` eigenstate
output, not copied from `bands.x` reordered curves. QE's `bands.x` can reorder
states to improve band continuity; raw projection coefficients are indexed by
the original `pw.x` state ordering. Fractional path coordinates are reconstructed
from the exact `BandPath` supplied to `pw.x`; the parser does not assume a unit
convention for the k-vector text printed by `projwfc.x`. Pairing those arrays solely by a reordered
band number can assign an orbital weight to the wrong energy at a crossing.
The two representations are therefore kept distinct until a state-tracking
layer can establish a verified mapping.

The runner now supports collinear spin-polarized BANDS: `bands.x` is run
separately with `spin_component=1` and `spin_component=2`, and the results are
merged as explicit `spin_up` and `spin_down` channels. The atomic-projection
join retains the corresponding spin labels. Synthetic workflow tests cover the
two-output path; a real collinear magnetic reference calculation with
spin-resolved `atomic_proj.xml` is still required. SOC/non-collinear spinor data
and fully relativistic j-resolved projections remain unavailable. A real QE 7.6
silicon fat-band workflow using
the bundled Si PBE UPF passed (Actions run 47016245206). It also exercises the
advisory projection-character tracker on 19 k-points × 4 bands (76 track points);
22 points were flagged ambiguous and are deliberately not presented as proven
state identity.




## Real QE reference and advisory character tracking

The silicon smoke example runs QE 7.6 with the bundled Si PBE UPF and records
both the original fat-band dataset and a separate
`fatband-character-tracking.json` artifact. The tracker assigns adjacent
k-point bands using projection-character similarity, preserves all raw weights,
and records similarity, ambiguity margin and ambiguity flags for every point.
It is advisory only: ambiguous matches remain visible and must be reviewed.

The latest real reference run produced 76 track points over 19 k-points and 4
bands; 22 points were flagged ambiguous. This validates the parser, data
transformation and advisory tracking pipeline against real QE output, not the
physical identity of every band through a crossing.

QE `bands.x` overlap reordering remains an experimental opt-in. Enabling it
in the same low-band-count silicon smoke case caused QE 7.6 to stop with
`bands 1 and 1 are very far away`; it is therefore disabled in the verified
recipe and no silent fallback is performed. Exact wavefunction-overlap
continuity and a deliberately selected real crossing reference remain open.

## Projection output source

QE documents `atomic_proj.xml` as the per-state projection file written by
`projwfc.x`. The `lwrite_overlaps` option adds the atomic-orbital overlap
matrix; it is not required to enable the projection coefficients.
The `kresolveddos` option produces energy-resolved k-point DOS output and is
not required for the per-eigenstate fat-band data model.


## Plot-ready transformation

\`prepare_fatband_plot_data\` converts a \`FatBandDataset\` into grouped
\`FatBandPlotSeries\` records without depending on a plotting library.

Supported grouping levels:

- \`atom_orbital\`: one atom and orbital component per series.
- \`element_orbital\`: sum the same element/orbital over atoms.
- \`element\`: sum all selected orbital contributions for each element.
- \`atom\`: sum all selected orbital contributions for each atom.
- \`orbital\`: sum the selected orbital contribution over atoms.

The transformation supports filters for elements, atom indices, orbital labels,
spin channels and band indices. A minimum raw-weight threshold can suppress
small markers while preserving the original value in the plot record.

Display scaling is explicit:

- \`raw\`: display the unscaled projection weight.
- \`global_max\`: divide all selected display weights by the global maximum.
- \`per_band_max\`: scale each band/spin group independently.

The source dataset is never modified. Each plot point retains both
\`raw_weight\` and \`display_weight\`.

The x-axis is a cumulative reciprocal-space path distance in Å⁻¹. It is
calculated from the fractional k-points, the direct lattice vectors and the
reciprocal lattice (including the 2π convention). High-symmetry labels and
their exact path positions are returned as symmetry ticks. The supplied
\`BandPath\` must match the fat-band k-point sequence exactly.


## SVG rendering

\`render_fatband_svg\` creates a self-contained SVG from \`FatBandPlotData\`
using only the Python standard library. It draws the underlying band curves,
high-symmetry boundaries and labels, and atom/orbital contribution markers.
Marker size follows the selected display-weight scale; each marker's SVG title
retains its raw weight. This provides a renderer-independent file format. The desktop UI uses Qt/PySide6;
`ResultsPanel` displays SVG plots in an interactive `QGraphicsView` with mouse-wheel
zoom, drag-to-pan and explicit zoom/reset controls.

## End-to-end Python example

The following example assumes that `structure` is an existing
`CrystalStructure` and `bands_settings` is a configured
`DFTCalculationSettings` with `task=DFTTask.BANDS` and a structured
fractional-coordinate `band_path`. Its pseudopotential references, cutoffs,
k-point mesh and convergence settings must already be appropriate for the
material and the selected QE installation.

```python
from dataclasses import replace
from pathlib import Path

from molecular_lab.calculations import (
    DFTOutput,
    execute_dft_calculation,
    prepare_fatband_plot_data,
    render_fatband_svg,
)

# Opt in to the per-eigenstate atomic/orbital projection stage.
fatband_settings = replace(
    bands_settings,
    requested_outputs=(DFTOutput.FAT_BAND_STRUCTURE,),
)

working_directory = Path("calculations/silicon-bands")
working_directory.mkdir(parents=True, exist_ok=True)

result = execute_dft_calculation(
    backend="qe",
    structure=structure,
    settings=fatband_settings,
    working_directory=working_directory,
    executable="pw.x",
    bands_executable="bands.x",
    projwfc_executable="projwfc.x",
)

if not result.succeeded:
    raise RuntimeError(f"QE BANDS workflow failed: {result.message}")

if result.fat_band_structure is None:
    raise RuntimeError("QE completed without returning fat-band data")

plot_data = prepare_fatband_plot_data(
    result.fat_band_structure,
    band_path=fatband_settings.band_path,
    lattice_vectors_angstrom=structure.lattice_vectors_angstrom,
    group_by="element_orbital",
    normalization="global_max",
)

svg_text = render_fatband_svg(
    plot_data,
    title=f"{structure.structure_id} — Fat bands",
    width=1280,
    height=800,
)

output_path = Path("results/silicon-fat-bands.svg")
output_path.parent.mkdir(parents=True, exist_ok=True)
output_path.write_text(svg_text, encoding="utf-8")
print(f"Saved: {output_path}")
```

The example deliberately reuses the exact `BandPath` from the BANDS settings
and the input structure's direct lattice vectors. Do not substitute a different
path, a relaxed cell from another calculation, or lattice parameters in a
different unit. The QE working directory must already contain the required
pseudopotential files in the configured `pseudo_dir` (the current runner uses
`./pseudo`) and the QE executables must be available to the process.

For a less busy plot, change `group_by` to `"element"`, `"atom"` or
`"orbital"`; use `elements`, `atom_indices`, `orbital_labels`,
`spin_channels` or `band_indices` to filter the plot data. Available
normalization modes are `"raw"`, `"global_max"` and `"per_band_max"`.
These affect marker display values only; the dataset's raw projection weights
remain unchanged.

This is an API usage example, not a validated silicon input deck. Select and
converge the actual pseudopotentials, cutoffs and k-point sampling for the
material before interpreting the resulting band structure scientifically.


## Real QE smoke-test example

A runnable silicon diamond-primitive-cell example is available at
`examples/qe_silicon_fatbands.py`. It requires a user-supplied PBE UPF,
the exact cutoffs recommended for that file, and installed `pw.x`,
`bands.x` and `projwfc.x` executables. See
[`docs/QE_REFERENCE_VALIDATION.md`](QE_REFERENCE_VALIDATION.md) for
environment requirements, invocation, evidence capture and the separate
convergence checklist. The example is a workflow smoke test, not a converged
reference band structure.

`DFTCalculationSettings.charge_density_cutoff` can optionally specify QE
`ecutrho`; when supplied, it is converted to Ry and emitted in the QE
`SYSTEM` card. The adapter validates that it is not below
`energy_cutoff`. The application deliberately does not guess a default ratio:
use the recommendation for the selected pseudopotential.


## Projection-weight diagnostics

`build_fatband_dataset()` automatically attaches the resulting advisory records to `FatBandDataset.projection_warnings`. Callers can also run `diagnose_fatband_projection_weights()` directly with custom thresholds. It reports states with effectively zero total projected weight and totals or individual atom/orbital contributions above caller-selected advisory thresholds. Defaults are 1e-12 for the zero threshold and 1.0 for the high thresholds. These are review flags, not universal physical bounds: projector sets may be incomplete or non-orthogonal, and raw values are never normalized or modified by the diagnostic.


## Raw k-point identity check

For fat-band requests, Molecular Lab parses the raw `k =` vectors printed by
both `pw.x` BANDS and `projwfc.x`. It requires equal vector counts and
component-wise agreement in the same order (default tolerance `5.1e-5` in QE's
printed coordinate representation) before joining projected weights to
eigenstate energies.

This is deliberately a same-representation comparison: both QE stages expose
the internal k-point list used by the calculation. The workflow does not guess
a coordinate unit, convert rounded log values into fractional coordinates, or
treat this cross-stage check as independent proof that the input path was
scientifically appropriate. The requested path sample count is checked
separately against the conventional `.gnu` output.


## Advisory band-character continuity

`track_fatband_character(dataset)` provides a separate, non-destructive
character-continuity view for sampled bands. It builds normalized vectors from
the atom/orbital projection weights at each state, then uses a one-to-one
maximum-similarity assignment between adjacent k-points, independently for
each spin channel. Each result maps a track (anchored to the first k-point's
band index) back to the original `source_band_index`, with a similarity score,
an ambiguity margin and an `ambiguous` flag.

This is a **projection-character heuristic**, not exact wavefunction-overlap
tracking. States with indistinguishable orbital fingerprints, very weak
projections or low similarity are flagged rather than silently treated as
certain. The matching normalizes temporary comparison vectors only; raw
projection weights, original band indices and energies in `FatBandDataset`
are not modified. The current implementation follows the supplied ordered
k-point path as one sequence and does not infer separate disconnected path
segments.

For physically rigorous eigenstate continuity, the next level is to obtain
adjacent-k wavefunction overlaps from QE (including the appropriate overlap
metric for the pseudopotential type). Projection-character tracks must not be
used as a substitute for those overlaps.


## Optional QE overlap-based band ordering

QE's `bands.x` can reorder bands using neighboring-k wavefunction overlaps.
Molecular Lab exposes this as the opt-in setting
`DFTCalculationSettings.qe_band_overlap_tracking=True`. The default is
`False`; when enabled, the adapter writes `lsym=.false.` and
`no_overlap=.false.` to the `bands.x` input. QE documents this ordering
algorithm as useful for following bands through crossings, but also cautions
that its regrouping algorithm may not work in every circumstance.

For fat bands, `projwfc.x` still reports projections in the original
`pw.x` eigenstate order. Molecular Lab therefore matches each original
eigenstate to the overlap-reordered `bands.x` state by energy at the same
k-point and spin, requiring exactly one match within `1e-4 eV`. Projection
weights are attached to the matched reordered band. Exact or near-degenerate
states may not have a unique energy-based mapping; in that case the workflow
fails instead of guessing. The ordinary overlap-ordered band structure does
not require this projection mapping and remains available without fat-band
output. If a requested fat-band join is rejected as ambiguous, the execution
result still retains the successfully parsed conventional band structure.

This option is a continuity aid, not a proof of eigenstate identity. The
energy-based bridge is deliberately conservative and cannot disambiguate
degenerate states. No real QE solver calculation has yet validated this
workflow; tests use synthetic QE output fixtures.


### Collinear spin workflow boundary

QE 7.6 `bands.x` refuses calculations with constrained total magnetization
(`tot_magnetization`). The common BANDS runner therefore rejects an explicit
`total_magnetization` constraint for spin-polarized BANDS rather than allowing
the solver to fail midway. If a spin-polarized BANDS request omits smearing,
the runner uses Fermi-Dirac smearing with a 0.02 eV width to avoid QE's
fixed-occupation LSDA constraint; the effective input must be recorded in the
run manifest.

`DFTCalculationSettings.total_magnetization` is an optional integer, is
persisted in settings snapshots, and is passed to QE for supported non-BANDS
tasks. QE fixed-occupation spin-polarized input defaults to
`tot_magnetization=0` when no explicit value is given. The settings model now exposes per-species `starting_magnetization` fractions
(QE's dimensionless initial spin fraction, range [-1, 1]) and persists them in
JSON snapshots. At least one nonzero fraction is required for unconstrained
spin-polarized smearing. The real silicon spin smoke uses a small initial Si
fraction and is an end-to-end spin-channel pipeline test, not a validated
magnetic spin-splitting reference.


### Real collinear spin-channel reference

QE 7.6 successfully completed the silicon spin-polarized pipeline using the
bundled Si PBE UPF: SCF, separate spin-component band outputs, projwfc
eigenvalue/projection join, fat-band SVG and advisory tracking artifacts.
The silicon reference is nonmagnetic; it validates spin-up/down channel
plumbing but not magnetic spin splitting.

- CI run: https://github.com/benimprojem/MolecularLab/actions/runs/47048486183
- Artifact: `qe-silicon-real-run` (contains `calculations/qe-silicon-spin-fatbands/results/`)
