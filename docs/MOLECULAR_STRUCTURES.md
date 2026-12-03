# Finite Molecular Structure Model

## Scope

This model represents a finite molecule with explicit atoms, Cartesian coordinates and optional explicit bonds. It is backend-neutral and does not run geometry optimization, infer connectivity or certify chemical validity.

## Records

- `MolecularAtom`: stable `atom_id`, element symbol, Cartesian coordinates in angstrom, optional formal charge and label.
- `MolecularBond`: two atom IDs, positive bond order and optional aromatic flag.
- `MolecularStructure`: stable structure ID, ordered atoms and bonds, optional net charge, spin multiplicity, source and notes.

Atom order is preserved as supplied. Bond endpoints reference atom IDs, not array positions. Duplicate atom IDs, unknown bond endpoints, self-bonds and duplicate undirected edges are rejected. Coordinates must be finite.

## JSON format

The persistence identifier is `molecular-lab-molecule/v1`. Use
`molecular_lab.structures.io.write_molecular_structure` and
`read_molecular_structure`. The generic `read_structure` dispatches both
molecular and crystal formats.

Example:

```json
{
  "format": "molecular-lab-molecule/v1",
  "structure_id": "water",
  "atoms": [
    {"atom_id": "O1", "element": "O", "cartesian_coordinates_angstrom": [0, 0, 0]},
    {"atom_id": "H1", "element": "H", "cartesian_coordinates_angstrom": [0.96, 0, 0]},
    {"atom_id": "H2", "element": "H", "cartesian_coordinates_angstrom": [-0.24, 0.93, 0]}
  ],
  "bonds": [
    {"atom_id_1": "O1", "atom_id_2": "H1", "order": 1.0},
    {"atom_id_1": "O1", "atom_id_2": "H2", "order": 1.0}
  ],
  "net_charge": 0,
  "spin_multiplicity": 1
}
```

The example coordinates are illustrative, not an optimized geometry.

## Limitations

No bond perception, stereochemistry, isotope model, implicit/explicit solvent, periodic boundary conditions, molecular graph sanitization or coordinate optimization is performed. Missing bonds remain missing rather than being guessed.


## Optional 3D conformer generation

Install the optional RDKit dependency, then call
`molecular_lab.structures.generate_conformers(structure, ...)`. The routine
uses ETKDGv3 to embed a requested set of conformers, prunes near-duplicates
by RMS threshold, and minimizes each conformer with MMFF94s (preferred by
`force_field="auto"`), MMFF94 or UFF when parameters are available.

```python
from molecular_lab.structures import generate_conformers, read_molecular_structure

molecule = read_molecular_structure("molecule.json")
conformers = generate_conformers(
    molecule,
    num_conformers=20,
    random_seed=2026,
    force_field="auto",
    max_iterations=500,
    add_hydrogens=True,
    num_threads=1,
)
lowest = conformers[0]  # sorted by force-field energy
print(lowest.energy_kcal_mol, lowest.force_field, lowest.converged)
```

Each `MolecularConformer` includes a generated `MolecularStructure`, method,
force-field name, energy in **kcal/mol**, convergence flag, seed, iteration
limit and RDKit version. The input structure is not mutated. The returned
energies are classical force-field values and must not be interpreted as
quantum-chemical energies or experimental thermodynamic quantities.

Current limits are explicit: closed-shell singlets only; per-atom formal
charges must sum to the declared net charge; supported bond orders are
single/double/triple and aromatic; unsupported valence/force-field parameter
sets fail rather than being guessed. This is conformer generation and
classical minimization, not a validated quantum-chemistry geometry
optimization, solvent treatment, transition-state search or molecular
dynamics workflow. RDKit is optional, and the API raises
`RDKitUnavailableError` when it is not installed.
