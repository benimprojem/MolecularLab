import pytest

from molecular_lab.calculations.fatband import build_band_index_mapping_by_energy
from molecular_lab.materials.electronic_structure import (
    BandChannelData, BandStructureData, KPoint,
)


def band_data(energies):
    return BandStructureData(
        kpoints=(
            KPoint((0.0, 0.0, 0.0), 1.0),
            KPoint((0.5, 0.0, 0.0), 1.0),
        ),
        channels=(BandChannelData("total", energies),),
        backend="quantum_espresso",
    )


def test_energy_mapping_recovers_overlap_reordered_band_indices():
    original = band_data((
        (-1.0, -0.8),
        (1.0, 1.2),
    ))
    reordered = band_data((
        (-1.0, 1.2),
        (1.0, -0.8),
    ))

    mapping = build_band_index_mapping_by_energy(original, reordered)

    assert mapping[(0, "total", 1)] == 1
    assert mapping[(0, "total", 2)] == 2
    assert mapping[(1, "total", 1)] == 2
    assert mapping[(1, "total", 2)] == 1


def test_energy_mapping_rejects_degenerate_or_near_degenerate_states():
    original = band_data((
        (-1.0, -1.0),
        (-0.99995, 1.0),
    ))
    reordered = band_data((
        (-1.0, -1.0),
        (-0.99995, 1.0),
    ))

    with pytest.raises(ValueError, match="Ambiguous QE overlap band-index mapping"):
        build_band_index_mapping_by_energy(original, reordered)


def test_energy_mapping_rejects_nonmatching_spectra():
    original = band_data(((-1.0, -0.8), (1.0, 1.2)))
    reordered = band_data(((-1.0, -0.7), (1.0, 1.2)))

    with pytest.raises(ValueError, match="Ambiguous QE overlap band-index mapping"):
        build_band_index_mapping_by_energy(original, reordered)
