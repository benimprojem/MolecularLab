import pytest

from molecular_lab.calculations import quantum_espresso as qe
from molecular_lab.calculations.dft_settings import EnergyCutoff, EnergyUnit, PseudopotentialReference
from molecular_lab.calculations.quantum_espresso import (
    MolecularQESettings, QuantumEspressoInputError, prepare_qe_molecular_input,
)
from molecular_lab.structures.molecule import MolecularAtom, MolecularBond, MolecularStructure


def molecule(elements=("H", "H"), positions=None, charge=0, multiplicity=1):
    if positions is None:
        positions = tuple((0.0, 0.0, index * 0.74) for index in range(len(elements)))
    atoms = tuple(
        MolecularAtom(f"A{index}", element, positions[index])
        for index, element in enumerate(elements)
    )
    bonds = (MolecularBond("A0", "A1"),) if len(atoms) == 2 else ()
    return MolecularStructure(
        structure_id="qe-molecule-test", atoms=atoms, bonds=bonds,
        net_charge=charge, spin_multiplicity=multiplicity,
    )


def pseudo(element):
    return PseudopotentialReference(
        element=element, file_name=f"{element}.UPF", family="PBE",
        source="test source", valence_electrons=1,
    )


def settings(elements=("H",), **overrides):
    values = dict(
        exchange_correlation="PBE",
        energy_cutoff=EnergyCutoff(60, EnergyUnit.RYDBERG),
        pseudopotentials={element: pseudo(element) for element in elements},
    )
    values.update(overrides)
    return MolecularQESettings(**values)


@pytest.fixture(autouse=True)
def fake_atomic_masses(monkeypatch):
    monkeypatch.setattr(qe, "_qe_molecular_atomic_mass", lambda element: {
        "H": 1.008, "O": 15.999,
    }[element])


def test_neutral_singlet_molecule_uses_cubic_vacuum_gamma_and_mt():
    prepared = prepare_qe_molecular_input(molecule(), settings())
    deck = prepared.input_text
    assert "calculation = 'scf'" in deck
    assert "assume_isolated = 'mt'" in deck
    assert "occupations = 'fixed'" in deck
    assert "tot_charge = 0" in deck
    assert "nspin = 2" not in deck
    assert "K_POINTS gamma" in deck
    assert "CELL_PARAMETERS angstrom" in deck
    assert "16.74 0 0" in deck
    assert "H.UPF" in deck
    assert prepared.required_pseudopotentials == ("H.UPF",)


def test_open_shell_and_charge_map_to_collinear_spin_and_charge():
    prepared = prepare_qe_molecular_input(
        molecule(("H",), positions=((0.0, 0.0, 0.0),), charge=0, multiplicity=2),
        settings(),
    )
    assert "nspin = 2" in prepared.input_text
    assert "tot_magnetization = 1" in prepared.input_text

    charged = prepare_qe_molecular_input(
        molecule(("H", "H"), positions=((0.0, 0.0, 0.0), (0.0, 0.0, 0.74)), charge=1, multiplicity=2),
        settings(),
    )
    assert "tot_charge = 1" in charged.input_text


def test_triplet_oxygen_uses_two_unpaired_electrons():
    prepared = prepare_qe_molecular_input(
        molecule(("O", "O"), positions=((0, 0, 0), (0, 0, 1.2)), multiplicity=3),
        settings(("O",)),
    )
    assert "nspin = 2" in prepared.input_text
    assert "tot_magnetization = 2" in prepared.input_text


def test_relax_maps_force_and_energy_tolerances_and_step_limit():
    prepared = prepare_qe_molecular_input(
        molecule(), settings(
            task="relax", max_ionic_steps=77,
            force_tolerance_ev_per_angstrom=0.03,
        ),
    )
    assert "calculation = 'relax'" in prepared.input_text
    assert "tprnfor = .true." in prepared.input_text
    assert "forc_conv_thr =" in prepared.input_text
    assert "etot_conv_thr =" in prepared.input_text
    assert "nstep = 77" in prepared.input_text
    assert "ion_dynamics = 'bfgs'" in prepared.input_text


def test_rejects_incompatible_spin_and_missing_pseudopotential():
    with pytest.raises(QuantumEspressoInputError, match="incompatible"):
        prepare_qe_molecular_input(
            molecule(multiplicity=2), settings(),
        )
    with pytest.raises(QuantumEspressoInputError, match="missing pseudopotentials"):
        prepare_qe_molecular_input(molecule(), settings(("O",)))


def test_requires_explicit_charge_and_multiplicity():
    with pytest.raises(QuantumEspressoInputError, match="must be explicit"):
        prepare_qe_molecular_input(
            molecule(charge=None), settings(),
        )
    with pytest.raises(QuantumEspressoInputError, match="must be explicit"):
        prepare_qe_molecular_input(
            molecule(multiplicity=None), settings(),
        )


def test_molecular_qe_settings_reject_invalid_bounds_and_modes():
    with pytest.raises(QuantumEspressoInputError, match="task"):
        settings(task="bands")
    with pytest.raises(QuantumEspressoInputError, match="vacuum_angstrom"):
        settings(vacuum_angstrom=0)
    with pytest.raises(QuantumEspressoInputError, match="max_ionic_steps"):
        settings(max_ionic_steps=0)
    with pytest.raises(QuantumEspressoInputError, match="charge_density_cutoff"):
        settings(
            energy_cutoff=EnergyCutoff(60, EnergyUnit.RYDBERG),
            charge_density_cutoff=EnergyCutoff(30, EnergyUnit.RYDBERG),
        )


def test_rejects_unsafe_prefix_and_paths():
    with pytest.raises(QuantumEspressoInputError, match="prefix"):
        prepare_qe_molecular_input(molecule(), settings(), prefix="bad prefix")
    with pytest.raises(QuantumEspressoInputError, match="outdir"):
        prepare_qe_molecular_input(molecule(), settings(), outdir="./tmp\n")
