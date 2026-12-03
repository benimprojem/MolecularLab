"""Optional RDKit conformer generation contracts."""
from dataclasses import replace
from math import isfinite

import pytest

pytest.importorskip("rdkit")

from molecular_lab.structures import (
    MolecularAtom,
    MolecularBond,
    MolecularStructure,
    generate_conformers,
    ConformerGenerationError,
)


def water():
    return MolecularStructure(
        structure_id="water-test",
        atoms=(
            MolecularAtom("O", "O", (0.0, 0.0, 0.0)),
            MolecularAtom("H1", "H", (0.96, 0.0, 0.0)),
            MolecularAtom("H2", "H", (-0.24, 0.93, 0.0)),
        ),
        bonds=(
            MolecularBond("O", "H1"),
            MolecularBond("O", "H2"),
        ),
        net_charge=0,
        spin_multiplicity=1,
    )


def test_generate_conformers_returns_sorted_finite_forcefield_results():
    source = water()
    conformers = generate_conformers(
        source, num_conformers=3, random_seed=73, num_threads=1
    )
    assert conformers
    assert [item.energy_kcal_mol for item in conformers] == sorted(
        item.energy_kcal_mol for item in conformers
    )
    for item in conformers:
        assert item.structure.structure_id == item.conformer_id
        assert item.method.startswith("ETKDGv3")
        assert item.force_field in {"MMFF94s", "UFF"}
        assert isfinite(item.energy_kcal_mol)
        assert len(item.structure.atoms) >= len(source.atoms)
        assert all(
            isfinite(value)
            for atom in item.structure.atoms
            for value in atom.cartesian_coordinates_angstrom
        )
        assert any("kcal/mol" in note for note in item.structure.notes)


def test_generation_is_seeded_and_does_not_mutate_input():
    source = water()
    before = source
    first = generate_conformers(
        source, num_conformers=2, random_seed=91, num_threads=1
    )
    second = generate_conformers(
        source, num_conformers=2, random_seed=91, num_threads=1
    )
    assert source is before
    assert source.atoms[0].cartesian_coordinates_angstrom == (0.0, 0.0, 0.0)
    assert [x.energy_kcal_mol for x in first] == pytest.approx(
        [x.energy_kcal_mol for x in second], abs=1e-8
    )
    first_coordinates = [value for atom in first[0].structure.atoms for value in atom.cartesian_coordinates_angstrom]
    second_coordinates = [value for atom in second[0].structure.atoms for value in atom.cartesian_coordinates_angstrom]
    assert first_coordinates == pytest.approx(second_coordinates, abs=1e-7)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"num_conformers": 0},
        {"random_seed": -1},
        {"max_iterations": 0},
        {"force_field": "unknown"},
        {"prune_rms_threshold": -0.1},
    ],
)
def test_invalid_generation_options_are_rejected(kwargs):
    with pytest.raises(ValueError):
        generate_conformers(water(), **kwargs)


def test_non_singlet_and_charge_mismatch_are_explicitly_rejected():
    with pytest.raises(ConformerGenerationError, match="closed-shell singlets"):
        generate_conformers(replace(water(), spin_multiplicity=2))
    with pytest.raises(ConformerGenerationError, match="net_charge"):
        generate_conformers(replace(water(), net_charge=1))


def test_unsupported_bond_order_is_rejected_without_guessing():
    source = water()
    bad = replace(source, bonds=(replace(source.bonds[0], order=2.5), source.bonds[1]))
    with pytest.raises(ConformerGenerationError, match="unsupported force-field bond order"):
        generate_conformers(bad)
