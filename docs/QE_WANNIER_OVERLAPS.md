# QE / Wannier90 Bloch-State Overlaps

This document records the first parser foundation for direct neighboring-k
Bloch-state overlaps. It does not yet run `wannier90.x` or
`pw2wannier90.x`, generate `.nnkp` files, or perform band tracking.

## Why the MMN file matters

QE's `pw2wannier90.x` interface writes the complex overlap matrices
`M_mn(k,b) = <u_m(k) | u_n(k+b)>` to a Wannier90 `.mmn` file. These are
neighboring-k Bloch-state overlaps, not the atomic-projector overlap matrices
written by `projwfc.x lwrite_overlaps`.

The MMN format starts with a comment and three dimensions:

- number of bands
- number of k-points
- number of neighbor blocks per k-point

Each block has five integers: source k-point, neighbor k-point and the three
reciprocal-lattice components of the G-vector shift. It is followed by
`num_bands * num_bands` real/imaginary pairs. The first matrix index varies
fastest in the file.

## Current parser API

`parse_wannier_mmn(text)` parses in-memory MMN text.
`read_wannier_mmn(path)` reads a file and parses it.

```python
from molecular_lab.calculations import read_wannier_mmn

overlaps = read_wannier_mmn("silicon.mmn")
for block in overlaps.neighbors(0):
    # Python indices are zero-based.
    # matrix[m][n] = <u_m(k) | u_n(k+b)>
    print(block.neighbor_kpoint_index, block.reciprocal_shift)
    print(block.matrix)
```

The parser retains the original block order and reciprocal G shifts, validates
all dimensions and indices, rejects truncated/non-finite matrices, and stores
complex entries in row-major Python form with bra-band index `m` as the row
and ket-band index `n` as the column.

## Remaining work

1. Prepare a real full-regular-mesh QE NSCF save whose saved k-point list
   contains the requested path samples. An arbitrary BANDS-only path is not
   accepted by the currently inspected standalone QE interface.
2. Supply physically meaningful explicit projection records (or add a
   separately validated SCDM/atomic-projection mode), write `.nnkp`, and run
   `pw2wannier90.x` against that same save.
3. Verify the emitted real/reciprocal lattice checks, k-point order, neighbor
   G shifts, and MMN block identity against the generated graph.
4. Implement overlap-based band assignment from the complex matrices.
5. Treat exact/near-degenerate bands as subspaces; do not invent a unique
   eigenstate identity where the overlap matrix only determines a subspace.
6. Validate ultrasoft and PAW pseudopotential behavior against the installed
   QE version before advertising support.

No real QE or Wannier90 overlap calculation has yet been run. Current tests
use synthetic MMN fixtures.

## QE interface constraint: arbitrary BANDS paths

The current QE pw2wannier90.x source has an important limitation for this
use case. In its standalone path it calls find_mp_grid() unconditionally.
That routine infers three mesh dimensions from unique fractional coordinates
and rejects the input if their product does not equal the number of saved
k-points. A generic high-symmetry K_POINTS crystal_b path is not a regular
three-dimensional Monkhorst-Pack mesh, so it cannot be assumed to work as
direct input to pw2wannier90.x.

Wannier90's explicit nnkpts feature does allow a non-regular k-point list
when generating .nnkp with postproc_setup = .true. However, this does
not remove QE's separate regular-mesh inference. Consequently, a manually
generated path-only .nnkp is not yet a validated solution for ordinary QE.

The viable next investigation is to use a regular QE NSCF mesh containing all
requested path samples, build the required neighbor links on that mesh, and
extract the path-relevant MMN blocks. This is feasible only when the path is
commensurate with a reasonably sized mesh. Otherwise, a version-specific QE
patch or another direct wavefunction-overlap backend is needed.

No .nnkp path generator or end-to-end overlap execution is implemented yet.
The MMN parser remains a format-level foundation tested with synthetic files;
no real QE/Wannier90 calculation has been run.

## Regular-mesh path compatibility preflight

The parser module now also exports
`map_path_kpoints_to_regular_mesh(mesh_kpoints, path_kpoints, tolerance=1e-8)`.
It is a preflight helper for the regular-NSCF-mesh route:

- verifies that the supplied saved k-points form a complete Cartesian product
  of three fractional reciprocal-coordinate levels;
- treats coordinates differing by an integer reciprocal-lattice vector as
  equivalent;
- maps each requested path point to exactly one saved mesh index;
- rejects incomplete meshes, duplicate reciprocal-equivalent points, and
  path points absent from the mesh.

The returned tuple contains zero-based indices in the original saved-mesh
ordering. It does not generate a QE mesh, read QE XML, create .nnkp files, or
run pw2wannier90.x. The caller must supply the actual saved k-point order;
this is important because the MMN block indices refer to that order.

Example:

```python
from molecular_lab.calculations import map_path_kpoints_to_regular_mesh

path_indices = map_path_kpoints_to_regular_mesh(
    saved_mesh_kpoints,
    requested_band_path_kpoints,
    tolerance=1e-8,
)
```

Synthetic tests cover reciprocal-boundary equivalence, a complete 2x2x1
mesh, incomplete Cartesian products, missing path points, duplicate points,
and invalid tolerances. This preflight narrows the next implementation step
but is not yet an end-to-end overlap workflow.

## Fixed six-neighbor graph for a regular mesh

The module now exports
`build_regular_mesh_neighbor_links(mesh_kpoints, tolerance=1e-8)`
and the immutable `QEKPointNeighbor` record.

For every saved mesh point, the helper emits six directed links in this order:
`+x, -x, +y, -y, +z, -z`. It preserves the caller's original k-point order.
A link records source and target indices, its signed axis direction, and the
integer reciprocal shift G using:

`k_source + direction / mesh_size = k_target + G`

This explicitly represents Brillouin-zone boundary crossings. A dimension
containing only one coordinate level still contributes its +G and -G
self-links, so every point has the same six-neighbor count. The helper rejects
coordinate levels that are not uniformly spaced around the reciprocal torus.

Input coordinates must already be fractional reciprocal coordinates. Do not
feed raw `ks_energies/k_point` XML values into this function until their QE
coordinate convention has been converted and verified. A full regular mesh
must also be saved; symmetry-reduced irreducible meshes are not accepted.

This helper creates an in-memory neighbor graph only. It does not yet serialize
a Wannier90 `.nnkp` file or invoke `pw2wannier90.x`.

### CI result for the six-neighbor graph

The graph implementation and public exports pass both CI environments:
- RDKit enabled: **339 passed, 1 skipped**.
- Without RDKit: **334 passed, 6 skipped**.
- Run: https://github.com/benimprojem/MolecularLab/actions/runs/46783312820

A singleton reciprocal axis is treated as one full-period step (gap 1.0),
which yields the expected distinct +G and -G self-links. The graph is
therefore covered for one-point, two-point and nontrivial axis dimensions.

## Serializing the regular-mesh neighbor block

The module now exports `render_wannier_nnkpts_block(neighbor_links, number_of_kpoints=...)`.
It serializes the in-memory graph as the Wannier90 `begin nnkpts` / `end nnkpts`
block, converting Python's zero-based indices to the one-based indices used by
the file format.

The renderer checks source/target index bounds, duplicate links, and the
fixed positive neighbor count required for every source k-point. It emits the
neighbor count once, followed by source index, target index, and the three
integer reciprocal-shift components for each directed link.

Example:

```python
from molecular_lab.calculations import (
    build_regular_mesh_neighbor_links,
    render_wannier_nnkpts_block,
)

links = build_regular_mesh_neighbor_links(saved_fractional_kpoints)
nnkpts = render_wannier_nnkpts_block(
    links,
    number_of_kpoints=len(saved_fractional_kpoints),
)
```

This returns only the `nnkpts` block, not a complete `.nnkp` file. Required
lattice, k-point, projection, and excluded-band blocks still need to be
assembled from verified QE/Wannier90 inputs. The zero-projection strategy
must not be assumed valid until the installed QE interface is tested.

## Converting QE Cartesian k-point coordinates

The current QE source path was checked to avoid treating the values stored in
`band_structure/ks_energies/k_point` as crystal coordinates by assumption.
The XML band-structure initializer writes the internal `xk(:,ik)` values
directly into each `ks_energies/k_point` record. QE's input documentation
defines the Cartesian `tpiba` convention in units of `2 pi / alat`, while
`crystal` coordinates are fractions of reciprocal-lattice vectors.

The module therefore exports
`qe_kpoints_2pi_over_alat_to_crystal(kpoints, direct_lattice_vectors_bohr, alat_bohr=...)`.
For direct lattice vectors stored as Cartesian rows (a_1,a_2,a_3), it applies:

`f_j = dot(a_j, k_cartesian_2pi_over_alat) / alat_bohr`

This also handles non-orthogonal cells. The helper rejects non-finite values,
non-positive `alat`, malformed vectors, and singular direct lattices.

The caller must supply the direct lattice vectors and `alat` from the same QE
save directory and in Bohr. The helper does not parse QE XML yet; keeping the
unit-bearing conversion explicit avoids silently interpreting raw QE
Cartesian values as fractional coordinates.

Reference: QE `INPUT_PW.html`, K_POINTS documentation:
https://www.quantum-espresso.org/Doc/INPUT_PW.html

### CI result for QE reciprocal-coordinate conversion

- RDKit enabled: **345 passed, 1 skipped**.
- Without RDKit: **340 passed, 6 skipped**.
- Run: https://github.com/benimprojem/MolecularLab/actions/runs/46783683234


## Reading the QE saved k-point order from XML

The module now exports `parse_qe_data_file_schema(text)` and
`read_qe_data_file_schema(path)`, returning an immutable
`QESavedKPointData` record. The parser reads:

- `output/atomic_structure/@alat` and `output/atomic_structure/cell/a1..a3`;
- `output/band_structure/nks`;
- each ordered `output/band_structure/ks_energies/k_point` record and its
  optional `weight` attribute.

The current QE writer stores `alat` and the direct cell vectors in Bohr.
It stores the internal `xk(:,ik)) vector directly in each `k_point` record;
these values use QE's Cartesian (2\pi/alat) convention, not fractional
crystal coordinates. The parser preserves these raw values and converts them
using the lattice and `alat` from the same XML document. XML namespaces are
handled by matching local element names.

The parser validates the declared `nks` count against the number of
`ks_energies` records, checks lattice and coordinate dimensions, and rejects
malformed, non-finite, or singular data. It preserves the exact saved
k-point ordering and does not sort or wrap coordinates.

Current source references checked for this contract:

- QE `PW/src/pw_init_qexsd_input.f90`: constructs `a1..a3) in Bohr and
  supplies `alat` to the atomic-structure writer.
- QE `Modules/qexsd_init.f90`: writes `xk(:,ik)) into each `k_point`.
- QE `Modules/qes_write_module.f90`: serializes `alat), `cell/a1..a3),
  and the `k_point` text/weight attribute.
- QE input documentation distinguishes Cartesian `tpiba) coordinates in
  (2\pi/alat) units from fractional `crystal) coordinates:
  https://www.quantum-espresso.org/Doc/INPUT_PW.html

Tests use small synthetic XML documents with and without namespaces. They
validate ordering, unit conversion, D exponents, missing fields, malformed
XML, k-point count mismatches, and singular cells. This parser is not yet
validated against a real QE save directory; a version-specific fixture or
real QE run remains necessary.


## Mapping band-path points from parsed QE XML

The QE XML parser can now be passed directly to the regular-mesh path mapper
through `map_qe_saved_kpoints_to_regular_mesh(saved_kpoints, path_kpoints)`.
The helper uses `QESavedKPointData.crystal_kpoints`, which were converted from
QE's Cartesian 2*pi/alat values using the lattice and `alat` parsed from the
same XML file. It returns zero-based indices in the exact `ks_energies` order;
it does not sort, wrap, or renumber the saved list.

The six-neighbor graph is built from that same ordered coordinate sequence:

```python
from molecular_lab.calculations import (
    build_regular_mesh_neighbor_links,
    map_qe_saved_kpoints_to_regular_mesh,
    read_qe_data_file_schema,
)

saved = read_qe_data_file_schema("prefix.save/data-file-schema.xml")
path_indices = map_qe_saved_kpoints_to_regular_mesh(saved, band_path_kpoints)
neighbor_links = build_regular_mesh_neighbor_links(saved.crystal_kpoints)
```

Both `path_indices` and each link's source/target indices refer to the same
original QE XML ordering. This integration is covered by a synthetic XML
fixture with deliberately non-lexicographic k-point order. It does not imply
that a real QE save directory or `pw2wannier90.x` overlap calculation has
already been tested. The saved list must still be a complete full regular
mesh, not a symmetry-reduced irreducible mesh.

## Extracting path-required neighbor edges

`extract_path_neighbor_links(path_indices, neighbor_links, directions=None)` selects
one exact directed `QEKPointNeighbor` record for each consecutive pair in a
sampled path. It returns the records in path order and retains the reciprocal
G shifts, so a later MMN lookup can match the full
(source index, target index, G) identity.

A segment must be one nearest-neighbor step in the six-link mesh graph. The
optional `directions` argument supplies one signed axis direction per segment.
It is important on a two-point periodic axis: + and - steps can connect the
same pair of indices but carry different reciprocal shifts. If the direction
is not supplied and more than one edge matches, the helper fails as ambiguous
instead of choosing an arbitrary G vector.

This deliberately does not interpolate sparse high-symmetry vertices or
invent an axis-aligned route for a diagonal segment. Supply the actual sampled
mesh points, including intermediate steps, and their signed directions.
Tests cover ordered extraction, reciprocal-boundary G preservation, ambiguous
two-point axes, sparse/diagonal rejection, and invalid direction hints.
## Selecting path overlap matrices from MMN

`extract_path_overlap_blocks(overlap_data, path_neighbor_links)` selects the
complex MMN blocks corresponding to the directed path edges and returns them
in path order. Matching uses all three identifiers: source index, target
index, and reciprocal G shift. Matching only source/target indices would be
incorrect on a two-point periodic axis, where + and - directions can share
the same pair but represent different reciprocal images.

The selector rejects missing edges and out-of-range indices. It does not
reorder bands or calculate a band assignment; it only returns the exact
complex matrices already parsed from MMN. Synthetic tests cover both
directions on a two-point axis and missing-edge rejection.

## Complete `.nnkp` rendering from parsed QE XML

`render_wannier_nnkp(saved_kpoints, neighbor_links, projections,`
`exclude_bands=())` now renders the scalar-spin `.nnkp` structure consumed
by the QE interface: `real_lattice`, `recip_lattice`, `kpoints`,
`projections`, `nnkpts`, and `exclude_bands`.

QE XML lattice vectors are converted from Bohr to Angstrom. The reciprocal
lattice is computed as `2*pi*A^-T` and written in inverse Angstrom. The
fractional k-point list is emitted in the exact saved XML order, without
sorting. The caller must supply explicit `QEWannierProjection` records;
centres, angular/radial indices, axes and positive `zona` are validated.
No orbital choice is guessed by the renderer.

The current implementation intentionally handles explicit scalar-spin
projections. Non-collinear `spinor_projections` and automatic/SCDM/atomic
projection modes are not synthesized here. A complete file format render
does not prove compatibility with every QE release; the installed
`pw2wannier90.x` must still be exercised against a matching NSCF save.

`write_wannier_nnkp(path, saved_kpoints, neighbor_links, projections,`
`exclude_bands=())` writes the rendered payload as UTF-8 text and returns
the destination `Path`. The write helper uses the same validation as the
in-memory renderer.


## Maximum-overlap band assignment prototype

`assign_bands_by_overlap(block)` computes a global one-to-one assignment
from source bands to target bands by maximizing the sum of squared overlap
magnitudes `|M_mn|^2). It uses a pure-Python Hungarian algorithm, so SciPy
is not required. The result includes the source-to-target permutation, each
selected overlap magnitude, and the total squared-overlap score.

This is a local edge assignment for isolated, non-degenerate bands. It does
not establish a unique physical identity within exact or near-degenerate
subspaces; those must be compared as groups using subspace overlap/singular
values in a later stage. Synthetic tests include a case where greedy row-wise
selection is suboptimal and a complex-valued three-band permutation.


## Band tracking API status

The scalar-spin prototype now exposes:

- `assign_bands_by_overlap(block)`: global one-to-one matching for isolated
  bands on one directed edge.
- `track_bands_along_path(blocks, initial_bands=None)`: composes edge
  permutations along a connected path and optionally tracks a selected set
  of initial bands.
- `group_degenerate_bands(energies_ev, tolerance_ev=...)`: forms energy
  groups whose full spread does not exceed the supplied eV tolerance.
- `compare_band_subspaces(block, source_bands, target_bands)`: returns
  principal-overlap singular values for two selected band subspaces.

The subspace comparison uses a dependency-free symmetric Jacobi eigensolver
on the complex overlap Gram matrix. Singular values quantify subspace
similarity; they do not establish a unique correspondence between individual
eigenvectors in a degenerate group. Automatic one-to-one matching of changing group partitions is deliberately
not attempted: a degenerate group may split or merge. The path analysis
reports all relevant group-to-group subspace comparisons so that this
ambiguity remains explicit. Real QE, ultrasoft/PAW and spinor validation
remain outstanding.


### Degeneracy-aware path analysis

`analyze_degenerate_band_path(overlap_blocks, energies_by_kpoint_ev,
tolerance_ev=...)` groups the eigenvalues independently at every sampled path
point and compares source/target subspaces across each directed edge.

- Energies are supplied in eV, with one row per path point and one value per
  band.
- A group is bounded by its full energy spread; adjacent chaining cannot
  silently create a group wider than the requested tolerance.
- If either side of a group pair is degenerate, the API reports the principal
  overlap singular values for that pair.
- A degenerate group may split into several isolated bands or several bands
  may merge into one degenerate group. The API reports all relevant pairwise
  comparisons and does not force a one-to-one group mapping.
- Isolated-to-isolated band identities can still be propagated separately
  with `track_bands_along_path()`.

This is a synthetic-data-tested analysis layer. It does not remove the need
for real QE/Wannier90 interface validation or scientific convergence checks.


## MMN-to-mesh graph validation

`validate_mmn_neighbor_graph(overlap_data, expected_links)` verifies that
the directed neighbor graph stored in a parsed `.mmn` file matches the
expected QE regular-mesh graph. Matching uses the complete identity
`(source k-point, target k-point, reciprocal G shift)`; it does not rely on
block ordering or neighbor ordinal. It rejects missing edges, unexpected
edges, duplicate expected links, out-of-range indices and graph sizes that
do not match the MMN dimensions.

This closes an important synthetic interface check between the graph used to
render `.nnkp` and the graph read back from `.mmn`. It does not replace
execution through the installed `pw2wannier90.x`; that remains WOV-12.


## Wannier90 eigenvalue (.eig) input

The official `.eig` record format is three columns: one-based band index,
one-based k-point ordinal in the `.win` k-point list, and the Kohn-Sham
eigenvalue in eV. The parser is intentionally independent of line ordering:
it reconstructs a rectangular table indexed as
`energies_by_kpoint_ev[kpoint][band]`, using zero-based Python indices.

- `parse_wannier_eig(text)` parses text and requires exactly one record for
  every band/k-point pair.
- `read_wannier_eig(path)` reads the file as UTF-8 and parses it.
- `QEBandEigenvalueData.path_energies(kpoint_indices)` selects energy rows
  for an ordered sequence of zero-based mesh indices. Repeated k-points in
  a path are retained in the requested order.

Duplicate, missing, non-finite, malformed and non-positive one-based indices
are rejected. Energies are kept in eV, matching the documented file format.
This parser enables the existing degeneracy-aware path analysis to consume
actual `.eig` data once a matching QE/Wannier90 run exists; it does not
constitute a real-calculation validation.


## Cross-file EIG/MMN compatibility

`validate_wannier_dataset_compatibility(eigenvalues, overlaps)` checks
that parsed `.eig` and `.mmn` datasets declare the same number of bands
and k-points before any path analysis. A mismatch raises a descriptive
`QEWannierParseError` with both observed dimensions. This is a structural
same-dataset guard; it cannot prove that two files came from the same
calculation if their dimensions happen to match.


## Integrated path analysis from parsed files

`analyze_degenerate_band_path_from_data(eigenvalues, overlaps, path_neighbor_links, tolerance_ev=...)` is the high-level entry point for the current scalar-spin synthetic workflow. It:

1. checks that parsed `.eig` and `.mmn` datasets have matching band and k-point dimensions;
2. selects exact directed MMN blocks using source, target and reciprocal G shift for every requested path edge;
3. derives matching energy rows from the `.eig` table using the same ordered zero-based path indices; and
4. runs the existing degeneracy-aware subspace analysis.

This removes the need for callers to manually coordinate MMN block order and EIG energy-row order. It still cannot prove that same-sized files came from the same QE save or that the external QE/Wannier90 interface produced them; WOV-12/WOV-13 remain required for that.


## Wannier90 projection matrix (.amn) input

The official `.amn` format starts with a comment line and a dimensions line
containing `num_bands num_kpts num_wann`. Each subsequent record contains
five fields: one-based band index, one-based Wannier projection index,
one-based k-point ordinal, and the real and imaginary parts of
$A_{mn}(k)$. Official format references:
https://wannier90.readthedocs.io/en/latest/user_guide/wannier90/postproc/
https://wannier90.readthedocs.io/en/stable/user_guide/wannier90/files/

The parser exposes:

- `parse_wannier_amn(text)` and `read_wannier_amn(path)`;
- immutable `QEWannierProjectionData`;
- `projections_by_kpoint[k][band][wannier]` as a complex tensor using
  zero-based Python indices.

Records may arrive in any order; the parser reconstructs the full rectangular
tensor and rejects duplicate, missing, out-of-range, malformed or non-finite
records. This is a format-level parser validated with synthetic fixtures,
not a claim that a real QE `pw2wannier90.x` run has been completed.


## Three-file dataset compatibility

`validate_wannier_dataset_compatibility(eigenvalues, overlaps, projections=None)`
now accepts the parsed `.amn` tensor as an optional third input. When
provided, it verifies that `.amn` agrees with `.eig` and `.mmn` on band
and k-point counts, and checks that the number of Wannier projections does
not exceed the number of bands. This is a structural dimension check only;
it cannot establish common file provenance or validate the physical quality
of the chosen projections.


## Explicit `.nnkp` projection definitions versus `.amn`

`validate_wannier_projection_definitions(projections, projection_data)` checks that the number of explicit `QEWannierProjection` records used to render `.nnkp` equals the `num_wann` dimension stored in parsed `.amn`. It rejects empty/invalid projection definitions and reports both observed counts when they differ. This checks count consistency only; it does not claim that the selected centres and angular channels are physically optimal.


## WOV-22: validating Wannier input k-point order against QE XML

`validate_wannier_kpoint_order(saved_kpoints, wannier_kpoints, tolerance=1e-8)`
checks the Wannier input k-point sequence against
`QESavedKPointData.crystal_kpoints` from the same QE XML document.

Both sequences must use fractional reciprocal (crystal) coordinates. The
validator requires the same number of points and compares each point at the
same one-based position; it does not sort, renumber or silently repair a
different order. Coordinate differences up to the specified tolerance are
accepted, and coordinates differing by an integer reciprocal-lattice vector
are considered equivalent. The tolerance must be finite and in (0, 0.5).

A mismatch reports the first offending position, the expected QE coordinate
and the supplied Wannier coordinate. This is an input consistency check,
not evidence that a real QE/Wannier90 calculation has run. Synthetic tests
cover reordered and missing points, coordinate tolerance and periodic
equivalence.


### WOV-22 CI result

Both CI environments passed on
https://github.com/benimprojem/MolecularLab/actions/runs/46817022377:
- RDKit enabled: **408 passed, 1 skipped**.
- Without RDKit: **403 passed, 6 skipped**.


## WOV-23: read k-points directly from Wannier90 .win

`parse_wannier_win_kpoints(text)` extracts the explicit ordered fractional
coordinate list between `begin kpoints` and `end kpoints`.
`read_wannier_win_kpoints(path)` reads a UTF-8 `.win` file and returns the
same tuple of coordinates.

The parser keeps the original record order, accepts blank lines, `#`
comments and Fortran D-exponent numbers, and requires exactly three finite
coordinates per record. It rejects absent or repeated blocks, reversed
markers, empty lists and malformed rows.

To check the parsed list against QE XML, pass the result to
`validate_wannier_kpoint_order(saved_xml, read_wannier_win_kpoints(win_path))`.
The parser itself does not claim that the input came from a completed
Wannier90 run.


### WOV-23 CI result

Both CI environments passed on
https://github.com/benimprojem/MolecularLab/actions/runs/46817201152:
- RDKit enabled: **414 passed, 1 skipped**.
- Without RDKit: **409 passed, 6 skipped**.


## WOV-24: direct .win-to-QE order check

`validate_wannier_win_kpoint_order(saved_kpoints, win_text, tolerance=1e-8)`
is the direct integration entry point. It parses the explicit `.win`
kpoints block with `parse_wannier_win_kpoints()`, then delegates to
`validate_wannier_kpoint_order()` for exact ordinal and periodic
coordinate comparison. This keeps the strict comparison logic in one
place and gives callers a single validation step from raw `.win` text.


### WOV-24 CI result

Both CI environments passed on
https://github.com/benimprojem/MolecularLab/actions/runs/46817334075:
- RDKit enabled: **416 passed, 1 skipped**.
- Without RDKit: **411 passed, 6 skipped**.


## WOV-25: render Wannier .win k-points from QE XML

`render_wannier_win_kpoints(saved_kpoints)` produces an explicit
`begin kpoints/end kpoints` block directly from
`QESavedKPointData.crystal_kpoints`. It retains the exact QE XML ordering
and formats each coordinate with 16 significant digits to support a
parse-and-validate round-trip.

The renderer requires the parsed QE XML record; it does not accept an
unverified coordinate list or sort points. The rendered block can be checked
with `parse_wannier_win_kpoints()` and
`validate_wannier_kpoint_order()`.


### WOV-25 CI result

Both CI environments passed on
https://github.com/benimprojem/MolecularLab/actions/runs/46817462855:
- RDKit enabled: **418 passed, 1 skipped**.
- Without RDKit: **413 passed, 6 skipped**.


## WOV-26: validate the .nnkp mesh graph against QE XML

`validate_qe_neighbor_links(saved_kpoints, neighbor_links, tolerance=1e-8)`
rebuilds the expected regular six-neighbor graph from the QE XML
`crystal_kpoints` and compares it with the supplied graph. The edge identity
includes source index, target index, reciprocal G shift and signed axis
direction. Link serialization order is irrelevant.

The validator reports missing and unexpected edges and rejects duplicates.
Use it before rendering `.nnkp` when the neighbor graph was assembled or
modified outside `build_regular_mesh_neighbor_links()`. This is a structural
mesh check and does not substitute for running `pw2wannier90.x`.


### WOV-26 CI result

Both CI environments passed on
https://github.com/benimprojem/MolecularLab/actions/runs/46817638826:
- RDKit enabled: **421 passed, 1 skipped**.
- Without RDKit: **416 passed, 6 skipped**.


## WOV-12 / WOV-13 closure boundary

WOV-12 is closed for the code/API milestone based on synthetic end-to-end acceptance tests across QE XML k-point ordering, `.win` generation and validation, `.nnkp` graph checks, synthetic `.mmn` graph round-trip, `.amn`/`.eig`/`.mmn` dimension compatibility and path analysis.

WOV-13 is closed as an external validation gate only. This repository has not claimed a real QE/Wannier90 crystal calculation, real pseudopotential provenance, captured executable versions or a convergence study. Those can be performed later as optional scientific evidence without blocking ongoing implementation.

Latest graph/interface CI: https://github.com/benimprojem/MolecularLab/actions/runs/46817638826 (421 passed, 1 skipped with RDKit; 416 passed, 6 skipped without RDKit).
