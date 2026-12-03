import importlib.util
from pathlib import Path

import pytest

from molecular_lab.calculations.fatband import (
    FatBandContribution, FatBandDataset, FatBandPoint,
)
from molecular_lab.materials.electronic_structure import KPoint


EXAMPLE_PATH = (
    Path(__file__).resolve().parents[1]
    / "examples"
    / "qe_silicon_fatbands.py"
)
SPEC = importlib.util.spec_from_file_location("qe_silicon_fatbands_example", EXAMPLE_PATH)
assert SPEC is not None and SPEC.loader is not None
EXAMPLE = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(EXAMPLE)


def test_silicon_smoke_test_example_builds_primitive_diamond_cell():
    lattice_parameter = 5.431
    structure = EXAMPLE.build_silicon(lattice_parameter)

    assert structure.structure_id == "silicon-diamond-primitive"
    assert structure.composition_by_site == {"Si": 2.0}
    assert len(structure.sites) == 2
    assert structure.sites[0].fractional_coordinates == (0.0, 0.0, 0.0)
    assert structure.sites[1].fractional_coordinates == (0.25, 0.25, 0.25)
    assert structure.cell_volume_angstrom3 == pytest.approx(lattice_parameter**3 / 4.0)


def test_silicon_smoke_test_path_has_expected_fractional_vertices_and_sample_count():
    path = EXAMPLE.build_silicon_band_path(12)

    assert path.coordinate_system == "crystal"
    assert path.sample_count == 37
    assert [point.label for point in path.points] == ["Γ", "X", "L", "Γ"]
    assert [point.coordinates for point in path.points] == [
        (0.0, 0.0, 0.0),
        (0.5, 0.0, 0.5),
        (0.5, 0.5, 0.5),
        (0.0, 0.0, 0.0),
    ]


@pytest.mark.parametrize("invalid", [0, -1, 1.5, True])
def test_silicon_smoke_test_path_rejects_invalid_subdivisions(invalid):
    with pytest.raises(ValueError, match="positive integer"):
        EXAMPLE.build_silicon_band_path(invalid)



def test_silicon_example_serializes_advisory_character_tracks():
    points = []
    for kpoint_index, atom_index in enumerate((1, 2)):
        points.extend((
            FatBandPoint(
                kpoint_index=kpoint_index, band_index=1, spin_channel="total",
                energy_ev=-1.0 + kpoint_index,
                contributions=(FatBandContribution(
                    atom_index=atom_index, element="Si", angular_momentum=0,
                    magnetic_number=0, total_angular_momentum=None,
                    orbital_label="s", source_wavefunction_indices=(1,),
                    raw_weight=1.0,
                ),),
            ),
            FatBandPoint(
                kpoint_index=kpoint_index, band_index=2, spin_channel="total",
                energy_ev=1.0 + kpoint_index,
                contributions=(FatBandContribution(
                    atom_index=3 - atom_index, element="Si", angular_momentum=1,
                    magnetic_number=0, total_angular_momentum=None,
                    orbital_label="p", source_wavefunction_indices=(2,),
                    raw_weight=1.0,
                ),),
            ),
        ))
    dataset = FatBandDataset(
        kpoints=(
            KPoint((0.0, 0.0, 0.0), 1.0, "fractional"),
            KPoint((0.5, 0.0, 0.0), 1.0, "fractional"),
        ),
        spin_channels=("total",), number_of_bands=2, points=tuple(points),
    )
    payload = EXAMPLE.build_character_tracking_payload(dataset)
    assert payload["format"] == "molecular-lab-fatband-character-tracking/v1"
    assert payload["advisory_only"] is True
    assert payload["point_count"] == 4
    assert payload["number_of_kpoints"] == 2
    assert payload["number_of_bands"] == 2
    assert len(payload["points"]) == 4
    assert "not wavefunction-overlap" in " ".join(payload["limitations"])
