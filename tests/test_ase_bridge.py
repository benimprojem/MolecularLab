import pytest

from molecular_lab.calculations.ase_bridge import (
    ASEUnavailableError, ASEUnsupportedStructureError, ase_availability,
    to_ase_atoms,
)
from molecular_lab.structures.crystal import (
    CrystalDefect, CrystalSite, CrystalStructure, DefectKind,
)
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


def make_crystal(**kwargs):
    values = dict(
        structure_id="Si",
        lattice_vectors_angstrom=((5.43, 0, 0), (0, 5.43, 0), (0, 0, 5.43)),
        sites=(
            CrystalSite("Si1", "Si", (0, 0, 0), magnetic_moment_mu_b=0.5),
            CrystalSite("Si2", "Si", (0.25, 0.25, 0.25)),
        ),
    )
    values.update(kwargs)
    return CrystalStructure(**values)


def test_ase_availability_returns_boolean_and_reason():
    available, reason = ase_availability()
    assert isinstance(available, bool)
    assert isinstance(reason, str)
    if available:
        assert reason == ""
    else:
        assert "ase" in reason.lower()


def test_rejects_non_crystal_input():
    with pytest.raises(TypeError):
        to_ase_atoms(object())


def test_partial_occupancy_is_not_silently_discarded():
    structure = make_crystal(sites=(
        CrystalSite("Si1", "Si", (0, 0, 0), occupancy=0.5),
    ))
    with pytest.raises(ASEUnsupportedStructureError, match="partial occupancies"):
        to_ase_atoms(structure)


def test_defect_annotations_are_not_silently_discarded():
    structure = make_crystal(defects=(
        CrystalDefect("vac1", DefectKind.VACANCY, host_site_id="Si1"),
    ))
    with pytest.raises(ASEUnsupportedStructureError, match="defect annotations"):
        to_ase_atoms(structure)


def test_conversion_when_ase_is_installed():
    pytest.importorskip("ase")
    atoms = to_ase_atoms(make_crystal())
    assert atoms.get_chemical_symbols() == ["Si", "Si"]
    assert atoms.get_pbc().tolist() == [True, True, True]
    assert atoms.info["structure_id"] == "Si"
    assert atoms.info["site_ids"] == ["Si1", "Si2"]
    assert atoms.get_initial_magnetic_moments().tolist() == [0.5, 0.0]
    assert atoms.get_scaled_positions(wrap=False)[1].tolist() == pytest.approx(
        [0.25, 0.25, 0.25]
    )


def test_missing_ase_is_reported_explicitly(monkeypatch):
    import molecular_lab.calculations.ase_bridge as bridge

    monkeypatch.setattr(bridge, "ase_availability", lambda: (
        False, "Optional dependency 'ase' is not installed"
    ))
    with pytest.raises(ASEUnavailableError, match="not installed"):
        bridge.to_ase_atoms(make_crystal())


def make_water():
    return MolecularStructure(
        structure_id="water",
        atoms=(
            MolecularAtom("O1", "O", (0.0, 0.0, 0.0), formal_charge=0),
            MolecularAtom("H1", "H", (0.96, 0.0, 0.0), formal_charge=0),
            MolecularAtom("H2", "H", (-0.24, 0.93, 0.0), formal_charge=0),
        ),
        bonds=(MolecularBond("O1", "H1"), MolecularBond("O1", "H2")),
        net_charge=0,
        spin_multiplicity=1,
        source="test",
    )


def test_conversion_of_finite_molecule_when_ase_is_installed():
    pytest.importorskip("ase")
    atoms = to_ase_atoms(make_water())
    assert atoms.get_chemical_symbols() == ["O", "H", "H"]
    assert atoms.get_positions()[1].tolist() == pytest.approx([0.96, 0.0, 0.0])
    assert atoms.get_pbc().tolist() == [False, False, False]
    assert atoms.info["structure_id"] == "water"
    assert atoms.info["atom_ids"] == ["O1", "H1", "H2"]
    assert atoms.info["bonds"][0]["order"] == 1.0
    assert atoms.info["net_charge"] == 0
    assert atoms.info["spin_multiplicity"] == 1


def test_molecular_conversion_reports_missing_ase(monkeypatch):
    import molecular_lab.calculations.ase_bridge as bridge

    monkeypatch.setattr(bridge, "ase_availability", lambda: (
        False, "Optional dependency 'ase' is not installed"
    ))
    with pytest.raises(ASEUnavailableError, match="not installed"):
        bridge.to_ase_atoms(make_water())
