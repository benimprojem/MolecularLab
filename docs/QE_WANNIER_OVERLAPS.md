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