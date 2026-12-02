"""Unit tests for crystal-to-renderer coordinate and cell conversion."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "ui" / "src"))
from math import isclose
from molecular_lab.structures.crystal import CrystalSite, CrystalStructure
from molecular_lab_ui.structure_adapter import crystal_cell_parameters, crystal_to_render_atoms

def test_cartesian_render_adapter_preserves_site_order_and_angstrom():
    structure = CrystalStructure(
        "cell", ((2.,0.,0.),(0.,3.,0.),(0.,0.,4.)),
        (CrystalSite("O-2","O",(.5,.5,.5)), CrystalSite("Si-1","Si",(0.,0.,0.))),
    )
    atoms = crystal_to_render_atoms(structure)
    assert [a.label for a in atoms] == ["O-2","Si-1"]
    assert [a.element for a in atoms] == ["O","Si"]
    assert (atoms[0].x_angstrom,atoms[0].y_angstrom,atoms[0].z_angstrom) == (1.,1.5,2.)

def test_orthogonal_cell_parameters_are_degrees_and_angstrom():
    structure = CrystalStructure("cell", ((2.,0.,0.),(0.,3.,0.),(0.,0.,4.)), (CrystalSite("C","C",(0.,0.,0.)),))
    a,b,c,alpha,beta,gamma = crystal_cell_parameters(structure)
    assert (a,b,c) == (2.,3.,4.)
    assert all(isclose(x,90.,abs_tol=1e-10) for x in (alpha,beta,gamma))

def test_molecular_render_adapter_preserves_order_and_coordinates():
    from molecular_lab.structures.molecule import MolecularAtom,MolecularStructure
    from molecular_lab_ui.structure_adapter import molecule_to_render_atoms
    structure=MolecularStructure("mol",(MolecularAtom("O1","O",(0.,0.,0.)),MolecularAtom("H2","H",(0.,0.9,0.))))
    atoms=molecule_to_render_atoms(structure)
    assert [a.label for a in atoms]==["O1","H2"]
    assert [a.element for a in atoms]==["O","H"]
    assert (atoms[1].x_angstrom,atoms[1].y_angstrom,atoms[1].z_angstrom)==(0.,0.9,0.)
