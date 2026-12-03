"""Tests for finite-molecule DFT settings and spin-state validation."""
import pytest

from molecular_lab.calculations.molecular_dft import (
    MolecularDFTInputError,
    MolecularDFTSettings,
    MolecularOrbitalChannel,
    molecular_spin_setup,
)
from molecular_lab.structures.molecule import MolecularAtom, MolecularStructure


def _molecule(elements, charge=0, multiplicity=1):
    return MolecularStructure(
        structure_id="test-molecule",
        atoms=tuple(
            MolecularAtom(str(index), element, (float(index), 0.0, 0.0))
            for index, element in enumerate(elements)
        ),
        net_charge=charge,
        spin_multiplicity=multiplicity,
    )


def test_closed_shell_molecule_has_spin_paired_initial_state():
    spinpol, moments = molecular_spin_setup(_molecule(("H", "H")))
    assert spinpol is False
    assert moments == (0.0, 0.0)


def test_open_shell_molecule_gets_explicit_total_initial_moment():
    spinpol, moments = molecular_spin_setup(_molecule(("H",), multiplicity=2))
    assert spinpol is True
    assert moments == (1.0,)


@pytest.mark.parametrize("elements, charge, multiplicity", [
    (("H", "H"), 0, 2),
    (("H",), 0, 1),
    (("H", "H"), 2, 1),
])
def test_rejects_incompatible_electron_count_and_multiplicity(elements, charge, multiplicity):
    with pytest.raises(MolecularDFTInputError, match="incompatible"):
        molecular_spin_setup(_molecule(elements, charge, multiplicity))


def test_rejects_unspecified_charge_or_multiplicity():
    with pytest.raises(MolecularDFTInputError, match="must be explicit"):
        molecular_spin_setup(_molecule(("H",), charge=None))
    with pytest.raises(MolecularDFTInputError, match="must be explicit"):
        molecular_spin_setup(_molecule(("H",), multiplicity=None))


def test_molecular_dft_settings_have_bounded_initial_scope():
    settings = MolecularDFTSettings(task="relax", basis="dzp", vacuum_angstrom=6.0)
    assert settings.task == "relax"
    assert settings.mode == "lcao"
    with pytest.raises(MolecularDFTInputError, match="LCAO"):
        MolecularDFTSettings(mode="pw")
    with pytest.raises(MolecularDFTInputError, match="positive"):
        MolecularDFTSettings(max_optimizer_steps=0)



def test_molecular_orbital_channel_validates_spin_resolved_levels():
    channel = MolecularOrbitalChannel(
        spin_channel="alpha", energies_ev=(-12.0, -0.4, 1.2),
        occupations=(1.0, 1.0, 0.0), maximum_occupation=1.0,
    )
    assert channel.energies_ev == (-12.0, -0.4, 1.2)
    assert channel.occupations == (1.0, 1.0, 0.0)
    with pytest.raises(ValueError, match="matching non-empty"):
        MolecularOrbitalChannel("alpha", (-1.0,), (), 1.0)
    with pytest.raises(ValueError, match="within the allowed range"):
        MolecularOrbitalChannel("alpha", (-1.0,), (2.0,), 1.0)
    with pytest.raises(ValueError, match="finite"):
        MolecularOrbitalChannel("alpha", (float("nan"),), (0.0,), 1.0)
