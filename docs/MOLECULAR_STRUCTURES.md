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
