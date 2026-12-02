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

1. Generate a minimal `.nnkp` for an explicit two/three-point BANDS path,
   including the required projection block and directed neighbor links.
2. Run `pw2wannier90.x` against the same saved QE calculation and verify
   that the emitted `.mmn` block order matches the requested path graph.
3. Implement overlap-based band assignment from the complex matrices.
4. Treat exact/near-degenerate bands as subspaces; do not invent a unique
   eigenstate identity where the overlap matrix only determines a subspace.
5. Validate ultrasoft and PAW pseudopotential behavior against the installed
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
