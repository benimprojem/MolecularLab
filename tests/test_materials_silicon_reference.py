"""Regression tests for the bundled silicon reference structure."""
import pytest

from molecular_lab.materials.silicon import build_silicon
from molecular_lab.structures.io import read_crystal_structure


def test_bundled_silicon_structure_has_expected_primitive_cell():
    structure = build_silicon()
    assert structure.structure_id == "silicon-diamond-primitive"
    assert structure.space_group == "Fd-3m (No. 227)"
    assert len(structure.sites) == 2
    assert [site.element for site in structure.sites] == ["Si", "Si"]
    assert structure.lattice_vectors_angstrom == (
        (0.0, 2.7155, 2.7155),
        (2.7155, 0.0, 2.7155),
        (2.7155, 2.7155, 0.0),
    )
    assert "IUCr" in structure.source


def test_silicon_builder_scales_shared_structure_not_basis():
    base = build_silicon()
    scaled = build_silicon(5.5)
    ratio = 5.5 / 5.431
    for base_row, scaled_row in zip(
        base.lattice_vectors_angstrom, scaled.lattice_vectors_angstrom
    ):
        assert scaled_row == pytest.approx(tuple(value * ratio for value in base_row))
    assert [site.fractional_coordinates for site in scaled.sites] == [
        site.fractional_coordinates for site in base.sites
    ]


def test_silicon_builder_rejects_invalid_lattice_parameter():
    for value in (0, -1, float("nan"), float("inf"), True):
        with pytest.raises(ValueError, match="positive finite"):
            build_silicon(value)
