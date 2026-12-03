"""Advisory continuity tracking for atom/orbital character in fat bands.

This is not exact wavefunction-overlap tracking. It matches normalized
atom/orbital projection-weight fingerprints between adjacent k-points and
keeps the original eigenstate band indices and energies untouched.
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt

from molecular_lab.calculations.fatband import FatBandDataset, FatBandPoint


@dataclass(frozen=True, slots=True)
class FatBandCharacterTrackPoint:
    """One character track's match to an original eigenstate at one k-point."""

    track_index: int
    kpoint_index: int
    spin_channel: str
    source_band_index: int
    similarity: float
    ambiguity_margin: float
    ambiguous: bool

    def __post_init__(self) -> None:
        if (
            isinstance(self.track_index, bool) or not isinstance(self.track_index, int)
            or self.track_index < 1
            or isinstance(self.kpoint_index, bool) or not isinstance(self.kpoint_index, int)
            or self.kpoint_index < 0
            or isinstance(self.source_band_index, bool)
            or not isinstance(self.source_band_index, int) or self.source_band_index < 1
        ):
            raise ValueError("character-track indices are invalid")
        if not isinstance(self.spin_channel, str) or not self.spin_channel.strip():
            raise ValueError("spin_channel cannot be empty")
        if not isfinite(self.similarity) or not 0.0 <= self.similarity <= 1.0:
            raise ValueError("similarity must be finite and between zero and one")
        if not isfinite(self.ambiguity_margin) or not -1.0 <= self.ambiguity_margin <= 1.0:
            raise ValueError("ambiguity_margin must be finite and between minus one and one")
        if not isinstance(self.ambiguous, bool):
            raise ValueError("ambiguous must be boolean")


@dataclass(frozen=True, slots=True)
class FatBandCharacterTracking:
    """Projection-character tracks; source FatBandDataset is never modified."""

    points: tuple[FatBandCharacterTrackPoint, ...]
    notes: tuple[str, ...]

    def __post_init__(self) -> None:
        points = tuple(self.points)
        keys = [
            (item.track_index, item.kpoint_index, item.spin_channel)
            for item in points
        ]
        if len(keys) != len(set(keys)):
            raise ValueError("character tracking contains duplicate track/k-point records")
        if any(not isinstance(item, FatBandCharacterTrackPoint) for item in points):
            raise ValueError("points must contain FatBandCharacterTrackPoint records")
        object.__setattr__(self, "points", points)
        object.__setattr__(self, "notes", tuple(self.notes))

    @property
    def ambiguous_points(self) -> tuple[FatBandCharacterTrackPoint, ...]:
        return tuple(item for item in self.points if item.ambiguous)


def _character_vector(point: FatBandPoint) -> dict[tuple, float] | None:
    """Build a normalized non-negative atom/orbital fingerprint."""
    values: dict[tuple, float] = {}
    for item in point.contributions:
        key = (
            item.atom_index,
            item.angular_momentum,
            item.magnetic_number,
            item.total_angular_momentum,
        )
        values[key] = values.get(key, 0.0) + item.raw_weight
    norm = sqrt(sum(value * value for value in values.values()))
    if norm <= 1e-15:
        return None
    return {key: value / norm for key, value in values.items()}


def _cosine_similarity(
    left: dict[tuple, float] | None,
    right: dict[tuple, float] | None,
) -> float:
    if left is None or right is None:
        return 0.0
    return min(1.0, max(0.0, sum(value * right.get(key, 0.0) for key, value in left.items())))


def _maximum_weight_assignment(scores: list[list[float]]) -> list[int]:
    """Return the maximum-weight square assignment using the Hungarian method.

    The returned list maps each row to one unique column. Runtime is O(n^3).
    """
    size = len(scores)
    if size == 0 or any(len(row) != size for row in scores):
        raise ValueError("assignment score matrix must be non-empty and square")

    # Standard 1-indexed shortest augmenting path formulation for min-cost
    # assignment. Cosine similarity is converted to cost without changing the
    # maximum-similarity solution.
    costs = [[1.0 - value for value in row] for row in scores]
    u = [0.0] * (size + 1)
    v = [0.0] * (size + 1)
    p = [0] * (size + 1)
    way = [0] * (size + 1)

    for row in range(1, size + 1):
        p[0] = row
        column0 = 0
        minimum = [float("inf")] * (size + 1)
        used = [False] * (size + 1)
        while True:
            used[column0] = True
            row0 = p[column0]
            delta = float("inf")
            column1 = 0
            for column in range(1, size + 1):
                if used[column]:
                    continue
                current = costs[row0 - 1][column - 1] - u[row0] - v[column]
                if current < minimum[column]:
                    minimum[column] = current
                    way[column] = column0
                if minimum[column] < delta:
                    delta = minimum[column]
                    column1 = column
            for column in range(size + 1):
                if used[column]:
                    u[p[column]] += delta
                    v[column] -= delta
                else:
                    minimum[column] -= delta
            column0 = column1
            if p[column0] == 0:
                break
        while True:
            column1 = way[column0]
            p[column0] = p[column1]
            column0 = column1
            if column0 == 0:
                break

    assignment = [-1] * size
    for column in range(1, size + 1):
        assignment[p[column] - 1] = column - 1
    return assignment


def track_fatband_character(
    dataset: FatBandDataset,
    *,
    minimum_similarity: float = 0.5,
    minimum_ambiguity_margin: float = 0.05,
) -> FatBandCharacterTracking:
    """Match orbital-character fingerprints between adjacent sampled k-points.

    A track is anchored to a source band index at the first k-point. At each
    next k-point a one-to-one maximum-similarity assignment is made separately
    for each spin channel. Similarity is cosine similarity between normalized
    atom/orbital raw-weight vectors. Low similarity or a small local/global
    assignment margin is flagged as ambiguous.

    Thresholds are advisory heuristics. This function does not calculate
    wavefunction overlaps and must not be presented as exact eigenstate
    identity tracking. The original dataset, band indices and energies are
    never changed.
    """
    if not isinstance(dataset, FatBandDataset):
        raise TypeError("dataset must be a FatBandDataset")
    for name, value in (
        ("minimum_similarity", minimum_similarity),
        ("minimum_ambiguity_margin", minimum_ambiguity_margin),
    ):
        if (
            isinstance(value, bool) or not isinstance(value, (int, float))
            or not isfinite(value) or not 0.0 <= value <= 1.0
        ):
            raise ValueError(f"{name} must be finite and between zero and one")

    states = {
        (point.kpoint_index, point.spin_channel, point.band_index): point
        for point in dataset.points
    }
    vectors = {
        key: _character_vector(point)
        for key, point in states.items()
    }
    tracked: list[FatBandCharacterTrackPoint] = []

    for spin in dataset.spin_channels:
        band_to_track = {band: band for band in range(1, dataset.number_of_bands + 1)}
        for band in range(1, dataset.number_of_bands + 1):
            vector = vectors[(0, spin, band)]
            has_character = vector is not None
            tracked.append(FatBandCharacterTrackPoint(
                track_index=band,
                kpoint_index=0,
                spin_channel=spin,
                source_band_index=band,
                similarity=1.0 if has_character else 0.0,
                ambiguity_margin=1.0 if has_character else 0.0,
                ambiguous=not has_character,
            ))

        for kpoint_index in range(1, len(dataset.kpoints)):
            track_ids = sorted(band_to_track)
            previous_bands = [band_to_track[track] for track in track_ids]
            current_bands = list(range(1, dataset.number_of_bands + 1))
            scores = [
                [
                    _cosine_similarity(
                        vectors[(kpoint_index - 1, spin, previous_band)],
                        vectors[(kpoint_index, spin, current_band)],
                    )
                    for current_band in current_bands
                ]
                for previous_band in previous_bands
            ]
            assignment = _maximum_weight_assignment(scores)
            next_band_to_track: dict[int, int] = {}

            for row, column in enumerate(assignment):
                track_id = track_ids[row]
                source_band = current_bands[column]
                score = scores[row][column]
                alternatives = [
                    scores[row][other] for other in range(len(current_bands))
                    if other != column
                ] + [
                    scores[other][column] for other in range(len(previous_bands))
                    if other != row
                ]
                margin = score - max(alternatives) if alternatives else 1.0
                ambiguous = (
                    score < minimum_similarity
                    or margin < minimum_ambiguity_margin
                )
                tracked.append(FatBandCharacterTrackPoint(
                    track_index=track_id,
                    kpoint_index=kpoint_index,
                    spin_channel=spin,
                    source_band_index=source_band,
                    similarity=score,
                    ambiguity_margin=margin,
                    ambiguous=ambiguous,
                ))
                next_band_to_track[track_id] = source_band

            band_to_track = next_band_to_track

    tracked.sort(key=lambda item: (
        item.spin_channel, item.track_index, item.kpoint_index,
    ))
    return FatBandCharacterTracking(
        points=tuple(tracked),
        notes=(
            "Tracks follow atom/orbital projection-character fingerprints, not exact wavefunction overlaps.",
            "Similarity vectors are normalized for matching only; raw FatBandDataset weights are unchanged.",
            "Ambiguous matches are retained and flagged; inspect them rather than treating track labels as proven state identity.",
            "Tracks follow the supplied ordered k-point path and do not infer disconnected path-segment boundaries.",
        ),
    )


@dataclass(frozen=True, slots=True)
class WavefunctionOverlapMatch:
    """One adjacent-k-point band match from supplied wavefunction overlaps."""

    source_band_index: int
    target_band_index: int
    overlap: float
    ambiguity_margin: float
    ambiguous: bool


def match_bands_by_wavefunction_overlap(
    overlap_matrix: list[list[float]] | tuple[tuple[float, ...], ...],
    *,
    minimum_overlap: float = 0.5,
    minimum_ambiguity_margin: float = 0.05,
) -> tuple[WavefunctionOverlapMatch, ...]:
    """Match bands using absolute wavefunction overlaps between adjacent k-points.

    Matrix rows are source bands and columns are target bands, both in
    1-based eigenstate order. Entries are absolute normalized overlaps in
    [0, 1]. The assignment is globally one-to-one; energies are not used.
    This consumes overlap data supplied by a solver or reference fixture and
    does not itself calculate Bloch-wave overlaps.
    """
    for name, value in (("minimum_overlap", minimum_overlap),
                        ("minimum_ambiguity_margin", minimum_ambiguity_margin)):
        if (isinstance(value, bool) or not isinstance(value, (int, float))
                or not isfinite(value) or not 0.0 <= value <= 1.0):
            raise ValueError(f"{name} must be finite and between zero and one")
    matrix = [list(row) for row in overlap_matrix]
    size = len(matrix)
    if size == 0 or any(len(row) != size for row in matrix):
        raise ValueError("overlap matrix must be non-empty and square")
    for row in matrix:
        for value in row:
            if (isinstance(value, bool) or not isinstance(value, (int, float))
                    or not isfinite(value) or not 0.0 <= value <= 1.0):
                raise ValueError("overlap entries must be finite and between zero and one")
    assignment = _maximum_weight_assignment(matrix)
    result = []
    for source, target in enumerate(assignment):
        score = float(matrix[source][target])
        alternatives = [matrix[source][column] for column in range(size) if column != target]
        alternatives += [matrix[row][target] for row in range(size) if row != source]
        margin = score - max(alternatives) if alternatives else 1.0
        result.append(WavefunctionOverlapMatch(
            source_band_index=source + 1,
            target_band_index=target + 1,
            overlap=score,
            ambiguity_margin=margin,
            ambiguous=(score < minimum_overlap or margin < minimum_ambiguity_margin),
        ))
    return tuple(result)
