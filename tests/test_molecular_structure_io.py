"""Finite molecular domain record validation and versioned JSON persistence."""
import pytest
from molecular_lab.structures.molecule import MolecularAtom,MolecularBond,MolecularStructure
from molecular_lab.structures.io import molecule_structure_from_dict,molecule_structure_to_dict,read_molecular_structure,read_structure,write_molecular_structure

def sample():
    return MolecularStructure("water",(
        MolecularAtom("O1","O",(0.,0.,0.),formal_charge=0),
        MolecularAtom("H1","H",(0.96,0.,0.)),
        MolecularAtom("H2","H",(-0.24,0.93,0.)),
    ),(MolecularBond("O1","H1"),MolecularBond("O1","H2")),net_charge=0,spin_multiplicity=1,source="synthetic test")

def test_molecule_roundtrip_preserves_atom_and_bond_order():
    original=sample()
    restored=molecule_structure_from_dict(molecule_structure_to_dict(original))
    assert restored==original
    assert [a.atom_id for a in restored.atoms]==["O1","H1","H2"]

def test_molecule_file_roundtrip_and_format_dispatch(tmp_path):
    original=sample()
    path=write_molecular_structure(original,tmp_path/"water.json")
    assert read_molecular_structure(path)==original
    assert read_structure(path)==original

def test_rejects_unknown_bond_atoms_duplicate_edges_and_nonfinite_coords():
    with pytest.raises(ValueError,match="unknown atom"):
        MolecularStructure("bad",(MolecularAtom("A","C",(0.,0.,0.)),),(MolecularBond("A","B"),))
    with pytest.raises(ValueError,match="duplicate bond"):
        MolecularStructure("bad",(MolecularAtom("A","C",(0.,0.,0.)),MolecularAtom("B","C",(1.,0.,0.))),(MolecularBond("A","B"),MolecularBond("B","A")))
    with pytest.raises(ValueError,match="finite"):
        MolecularAtom("A","C",(float("nan"),0.,0.))
