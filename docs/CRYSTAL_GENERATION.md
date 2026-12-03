# Crystal Supercells and Point Defects

Molecular Lab now provides deterministic geometry construction for diagonal
supercells and explicit materialization of point-defect annotations. These
operations validate structure records; they do not predict defect formation
energies, relaxed geometries, charge compensation or thermodynamic stability.

## Supercells

`make_supercell(structure, repeats=(nx, ny, nz))`:

- requires three positive integer repeats;
- repeats periodic axes only;
- scales each lattice row by its corresponding repeat;
- replicates sites with stable IDs of the form `site_id@i,j,k`;
- converts replicated fractional coordinates into the new cell;
- scales a known cell total charge by the number of repeated cells;
- clears the space-group label because symmetry is not re-determined.

A structure with pending defect annotations is rejected. This prevents a single
point defect from being silently replicated into every primitive cell. Build
the pristine supercell first, then define the intended defect relative to a
site ID in that supercell.

## Defect materialization

`apply_crystal_defects(structure, defects=None)` materializes the supplied
defects, or the annotations stored on the structure:

| Defect | Materialized operation |
|---|---|
| vacancy | remove the referenced host site |
| substitution | replace the host species while preserving site identity |
| antisite | replace the host species with the declared antisite species |
| interstitial | add a new site at the declared fractional coordinates |

If every defect charge state and the original cell charge are known, the
resulting total charge is updated by their sum. If any required charge is
unknown, the result total charge is set to unknown rather than guessed.
Substitution clears oxidation-state and magnetic-moment metadata because those
values may not remain valid for the new species. The result clears pending
defect annotations and records the applied operations in its notes.

## Example

```python
from molecular_lab.structures import (
    CrystalDefect, DefectKind, apply_crystal_defects, make_supercell,
)

supercell = make_supercell(pristine_crystal, (3, 3, 3))
vacancy = CrystalDefect(
    defect_id="vac-si-0",
    kind=DefectKind.VACANCY,
    host_site_id="Si1@0,0,0",
    charge_state=0,
)
defective = apply_crystal_defects(supercell, (vacancy,))
```

## Scientific limits

- Only diagonal integer supercells are currently supported; arbitrary integer
  supercell matrices and symmetry-reduced cell transformations are not.
- Defect coordinates are supplied by the caller; no automatic site search or
  defect enumeration is performed.
- Structural validation checks IDs, finite coordinates, occupancies, lattice
  volume and defect references. It does not establish chemical plausibility.
- No geometry relaxation, charge-state correction, defect formation-energy
  calculation, chemical-potential treatment or finite-size correction is
  performed by these functions.
- A materialized structure can be passed to an external solver only after the
  user supplies suitable pseudopotentials/setups and independently validated
  calculation settings.
