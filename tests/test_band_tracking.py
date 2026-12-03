import pytest

from molecular_lab.calculations.band_tracking import track_fatband_character
from molecular_lab.calculations.fatband import (
    FatBandContribution, FatBandDataset, FatBandPoint,
)
from molecular_lab.materials.electronic_structure import KPoint


def make_dataset(characters, *, bands=None):
    """characters[k][band] is a tuple of (atom, angular momentum, weight)."""
    number_of_kpoints = len(characters)
    number_of_bands = len(characters[0])
    points = []
    for kpoint_index, states in enumerate(characters):
        for band_index, contributions in enumerate(states, start=1):
            records = tuple(
                FatBandContribution(
                    atom_index=atom,
                    element="Si",
                    angular_momentum=angular,
                    magnetic_number=0,
                    total_angular_momentum=None,
                    orbital_label="s" if angular == 0 else "p",
                    source_wavefunction_indices=(angular + 1,),
                    raw_weight=weight,
                )
                for atom, angular, weight in contributions
            )
            points.append(FatBandPoint(
                kpoint_index=kpoint_index,
                band_index=band_index,
                spin_channel="total",
                energy_ev=float(kpoint_index + band_index),
                contributions=records,
            ))
    return FatBandDataset(
        kpoints=tuple(
            KPoint((index / max(1, number_of_kpoints - 1), 0.0, 0.0), 1.0, "fractional")
            for index in range(number_of_kpoints)
        ),
        spin_channels=("total",),
        number_of_bands=number_of_bands,
        points=tuple(points),
    )


def test_character_tracking_follows_orbital_character_through_energy_order_swap():
    dataset = make_dataset((
        (
            ((1, 0, 1.0),),
            ((2, 1, 1.0),),
        ),
        (
            ((2, 1, 1.0),),
            ((1, 0, 1.0),),
        ),
    ))

    result = track_fatband_character(dataset)
    track_one = next(
        item for item in result.points
        if item.track_index == 1 and item.kpoint_index == 1
    )
    track_two = next(
        item for item in result.points
        if item.track_index == 2 and item.kpoint_index == 1
    )

    assert track_one.source_band_index == 2
    assert track_two.source_band_index == 1
    assert track_one.similarity == pytest.approx(1.0)
    assert track_two.similarity == pytest.approx(1.0)
    assert not track_one.ambiguous
    assert not track_two.ambiguous
    # Tracking is advisory and does not rewrite the source eigenstate indices.
    assert dataset.points[2].band_index == 1
    assert dataset.points[2].energy_ev == pytest.approx(2.0)


def test_identical_character_fingerprints_are_flagged_as_ambiguous():
    same = ((1, 0, 1.0),)
    dataset = make_dataset(((same, same), (same, same)))

    result = track_fatband_character(dataset)

    assert len(result.ambiguous_points) == 2
    assert all(item.ambiguity_margin == pytest.approx(0.0)
               for item in result.ambiguous_points)
    assert all(item.ambiguous for item in result.ambiguous_points)


def test_zero_projection_character_is_not_reported_as_confident():
    dataset = make_dataset((
        ((), ()),
        ((), ()),
    ))

    result = track_fatband_character(dataset)

    assert len(result.ambiguous_points) == 4
    assert all(item.similarity == 0.0 for item in result.points)


@pytest.mark.parametrize(
    "kwargs",
    [
        {"minimum_similarity": -0.1},
        {"minimum_similarity": 1.1},
        {"minimum_similarity": True},
        {"minimum_ambiguity_margin": float("nan")},
    ],
)
def test_character_tracking_rejects_invalid_thresholds(kwargs):
    dataset = make_dataset(((((1, 0, 1.0),),),))
    with pytest.raises(ValueError, match="must be finite"):
        track_fatband_character(dataset, **kwargs)


from molecular_lab.calculations.band_tracking import match_bands_by_wavefunction_overlap


def test_wavefunction_overlap_assignment_tracks_eigenstates_through_crossing():
    # Energy-ordered bands swap at the crossing, but overlap identifies the
    # same states: source 1 -> target 2 and source 2 -> target 1.
    matches = match_bands_by_wavefunction_overlap(((0.03, 0.97), (0.96, 0.04)))
    assert [item.target_band_index for item in matches] == [2, 1]
    assert all(item.overlap >= 0.96 for item in matches)
    assert all(not item.ambiguous for item in matches)


def test_wavefunction_overlap_degenerate_assignment_is_flagged():
    matches = match_bands_by_wavefunction_overlap(((0.7, 0.7), (0.7, 0.7)))
    assert all(item.ambiguous for item in matches)
    assert all(item.ambiguity_margin == pytest.approx(0.0) for item in matches)


@pytest.mark.parametrize("matrix", [(), ((0.5, 0.2),), ((1.2,),), ((float("nan"),),)])
def test_wavefunction_overlap_rejects_invalid_matrices(matrix):
    with pytest.raises(ValueError):
        match_bands_by_wavefunction_overlap(matrix)
