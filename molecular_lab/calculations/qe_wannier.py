"""Parsers for QE/Wannier90 Bloch-state overlap files."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from pathlib import Path
import xml.etree.ElementTree as ET
from typing import Sequence


class QEWannierParseError(ValueError):
    """Raised when a Wannier90 overlap file is malformed or inconsistent."""


@dataclass(frozen=True, slots=True)
class QEBlochOverlapBlock:
    """Overlap matrix from one k-point to one listed neighboring k-point.

    Matrix rows are the bra-band index m and columns are the ket-band index n:
    matrix[m][n] = <u_m(k) | u_n(k+b)>.
    K-point indices are normalized to zero-based Python indices. The reciprocal
    shift is retained exactly as the three integer G components in the MMN file.
    """

    kpoint_index: int
    neighbor_kpoint_index: int
    reciprocal_shift: tuple[int, int, int]
    neighbor_ordinal: int
    matrix: tuple[tuple[complex, ...], ...]

    def __post_init__(self) -> None:
        for name, value in (
            ("kpoint_index", self.kpoint_index),
            ("neighbor_kpoint_index", self.neighbor_kpoint_index),
            ("neighbor_ordinal", self.neighbor_ordinal),
        ):
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise ValueError(f"{name} must be a non-negative integer")
        shift = tuple(self.reciprocal_shift)
        if len(shift) != 3 or any(
            isinstance(value, bool) or not isinstance(value, int) for value in shift
        ):
            raise ValueError("reciprocal_shift must contain three integers")
        matrix = tuple(tuple(row) for row in self.matrix)
        if not matrix or any(len(row) != len(matrix) for row in matrix):
            raise ValueError("overlap matrix must be non-empty and square")
        if any(
            not isinstance(value, complex)
            or not isfinite(value.real) or not isfinite(value.imag)
            for row in matrix for value in row
        ):
            raise ValueError("overlap matrix entries must be finite complex values")
        object.__setattr__(self, "reciprocal_shift", shift)
        object.__setattr__(self, "matrix", matrix)

    @property
    def number_of_bands(self) -> int:
        return len(self.matrix)


@dataclass(frozen=True, slots=True)
class QEBlochOverlapData:
    """Complete MMN overlap data with one or more neighbor blocks per k-point."""

    number_of_bands: int
    number_of_kpoints: int
    neighbors_per_kpoint: int
    blocks: tuple[QEBlochOverlapBlock, ...]
    comment: str = ""

    def __post_init__(self) -> None:
        for name, value in (
            ("number_of_bands", self.number_of_bands),
            ("number_of_kpoints", self.number_of_kpoints),
            ("neighbors_per_kpoint", self.neighbors_per_kpoint),
        ):
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        blocks = tuple(self.blocks)
        expected_count = self.number_of_kpoints * self.neighbors_per_kpoint
        if len(blocks) != expected_count:
            raise ValueError(
                f"MMN contains {len(blocks)} overlap blocks; expected {expected_count}"
            )
        observed = set()
        per_kpoint = [0] * self.number_of_kpoints
        for block in blocks:
            if not isinstance(block, QEBlochOverlapBlock):
                raise ValueError("blocks must contain QEBlochOverlapBlock records")
            if (
                block.kpoint_index >= self.number_of_kpoints
                or block.neighbor_kpoint_index >= self.number_of_kpoints
            ):
                raise ValueError("MMN block references a k-point outside the declared range")
            if block.number_of_bands != self.number_of_bands:
                raise ValueError("MMN block matrix dimension differs from number_of_bands")
            key = (
                block.kpoint_index, block.neighbor_kpoint_index,
                block.reciprocal_shift,
            )
            if key in observed:
                raise ValueError("MMN contains a duplicate k-point neighbor block")
            observed.add(key)
            per_kpoint[block.kpoint_index] += 1
        if any(count != self.neighbors_per_kpoint for count in per_kpoint):
            raise ValueError("MMN does not contain the declared neighbor count for every k-point")
        object.__setattr__(self, "blocks", blocks)

    def neighbors(self, kpoint_index: int) -> tuple[QEBlochOverlapBlock, ...]:
        """Return neighbor blocks in their original MMN file order."""
        if (
            isinstance(kpoint_index, bool) or not isinstance(kpoint_index, int)
            or not 0 <= kpoint_index < self.number_of_kpoints
        ):
            raise IndexError("kpoint_index is outside the MMN k-point range")
        return tuple(
            block for block in self.blocks if block.kpoint_index == kpoint_index
        )



class QEWannierMeshError(ValueError):
    """Raised when a saved k-point set cannot support regular-mesh overlap export."""


def _fractional_kpoint(value: Sequence[float], description: str) -> tuple[float, float, float]:
    try:
        coordinate_count = len(value)
    except TypeError as exc:
        raise QEWannierMeshError(
            f"{description} must contain three fractional coordinates"
        ) from exc
    if isinstance(value, (str, bytes)) or coordinate_count != 3:
        raise QEWannierMeshError(f"{description} must contain three fractional coordinates")
    if any(isinstance(item, bool) for item in value):
        raise QEWannierMeshError(f"{description} coordinates must be finite numbers")
    try:
        point = tuple(float(item) for item in value)
    except (TypeError, ValueError) as exc:
        raise QEWannierMeshError(f"{description} coordinates must be finite numbers") from exc
    if any(not isfinite(item) for item in point):
        raise QEWannierMeshError(f"{description} coordinates must be finite numbers")
    return point


def _periodic_coordinate_distance(left: float, right: float) -> float:
    return abs((left - right + 0.5) % 1.0 - 0.5)


def map_path_kpoints_to_regular_mesh(
    mesh_kpoints: Sequence[Sequence[float]],
    path_kpoints: Sequence[Sequence[float]],
    *,
    tolerance: float = 1e-8,
) -> tuple[int, ...]:
    """Map path points to a complete regular reciprocal-space mesh.

    Coordinates are fractional reciprocal coordinates. Reciprocal-lattice
    translations are treated as equivalent (for example, -0.5 and +0.5).
    The mesh must be the complete Cartesian product of its three coordinate
    levels, matching the regular-mesh assumption made by QE pw2wannier90.x.
    Returned indices refer to the original mesh_kpoints order.
    """
    if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)):
        raise QEWannierMeshError("tolerance must be a finite positive number below 0.5")
    tolerance = float(tolerance)
    if not isfinite(tolerance) or not 0.0 < tolerance < 0.5:
        raise QEWannierMeshError("tolerance must be a finite positive number below 0.5")
    if len(mesh_kpoints) == 0:
        raise QEWannierMeshError("mesh_kpoints cannot be empty")
    if len(path_kpoints) == 0:
        raise QEWannierMeshError("path_kpoints cannot be empty")

    mesh = tuple(
        _fractional_kpoint(point, f"mesh k-point {index}")
        for index, point in enumerate(mesh_kpoints)
    )
    path = tuple(
        _fractional_kpoint(point, f"path k-point {index}")
        for index, point in enumerate(path_kpoints)
    )

    levels: list[list[float]] = [[], [], []]
    for point in mesh:
        for axis, coordinate in enumerate(point):
            wrapped = coordinate % 1.0
            if _periodic_coordinate_distance(wrapped, 0.0) <= tolerance:
                wrapped = 0.0
            if not any(
                _periodic_coordinate_distance(wrapped, existing) <= tolerance
                for existing in levels[axis]
            ):
                levels[axis].append(wrapped)
    for axis_levels in levels:
        axis_levels.sort()

    mesh_slots: dict[tuple[int, int, int], int] = {}
    for mesh_index, point in enumerate(mesh):
        slot = []
        for axis, coordinate in enumerate(point):
            wrapped = coordinate % 1.0
            distances = [
                _periodic_coordinate_distance(wrapped, level)
                for level in levels[axis]
            ]
            nearest = min(range(len(distances)), key=distances.__getitem__)
            if distances[nearest] > tolerance:
                raise QEWannierMeshError(
                    "mesh coordinates could not be assigned to unique grid levels"
                )
            slot.append(nearest)
        key = tuple(slot)
        if key in mesh_slots:
            raise QEWannierMeshError(
                "mesh contains duplicate k-points modulo reciprocal-lattice translations"
            )
        mesh_slots[key] = mesh_index

    expected_size = len(levels[0]) * len(levels[1]) * len(levels[2])
    if len(mesh) != expected_size or len(mesh_slots) != expected_size:
        shape = tuple(len(axis_levels) for axis_levels in levels)
        raise QEWannierMeshError(
            f"saved k-points do not form a complete regular mesh; inferred shape is {shape}"
        )

    mapping = []
    for path_index, point in enumerate(path):
        matches = []
        for mesh_index, mesh_point in enumerate(mesh):
            if all(
                _periodic_coordinate_distance(path_coordinate, mesh_coordinate) <= tolerance
                for path_coordinate, mesh_coordinate in zip(point, mesh_point)
            ):
                matches.append(mesh_index)
        if not matches:
            raise QEWannierMeshError(
                f"path k-point {path_index} is not present on the regular mesh within tolerance"
            )
        if len(matches) != 1:
            raise QEWannierMeshError(
                f"path k-point {path_index} matches multiple saved mesh points"
            )
        mapping.append(matches[0])
    return tuple(mapping)


@dataclass(frozen=True, slots=True)
class QEWannierProjection:
    """One explicit scalar Wannier90 projection record.

    The centre is fractional in direct-lattice coordinates. Axes are Cartesian
    unit vectors and zona is in inverse Angstrom, matching .nnkp.
    """

    centre: tuple[float, float, float]
    angular_momentum: int
    magnetic_quantum_number: int
    radial_index: int
    z_axis: tuple[float, float, float] = (0.0, 0.0, 1.0)
    x_axis: tuple[float, float, float] = (1.0, 0.0, 0.0)
    zona_per_angstrom: float = 2.0

    def __post_init__(self) -> None:
        for name in ("centre", "z_axis", "x_axis"):
            values = tuple(float(value) for value in getattr(self, name))
            if len(values) != 3 or any(not isfinite(value) for value in values):
                raise ValueError(f"{name} must contain three finite values")
            object.__setattr__(self, name, values)
        for name in ("angular_momentum", "magnetic_quantum_number", "radial_index"):
            value = getattr(self, name)
            if isinstance(value, bool) or not isinstance(value, int):
                raise ValueError(f"{name} must be an integer")
        if self.radial_index < 1:
            raise ValueError("radial_index must be positive")
        zona = float(self.zona_per_angstrom)
        if not isfinite(zona) or zona <= 0.0:
            raise ValueError("zona_per_angstrom must be finite and positive")
        object.__setattr__(self, "zona_per_angstrom", zona)
        z_norm = sum(value * value for value in self.z_axis) ** 0.5
        x_norm = sum(value * value for value in self.x_axis) ** 0.5
        if z_norm <= 1e-12 or x_norm <= 1e-12:
            raise ValueError("projection axes must be non-zero")
        cosine = sum(a * b for a, b in zip(self.z_axis, self.x_axis)) / (z_norm * x_norm)
        if abs(cosine) > 1e-8:
            raise ValueError("projection x_axis must be orthogonal to z_axis")


@dataclass(frozen=True, slots=True)
class QEKPointNeighbor:
    """One directed nearest-neighbor link in a regular reciprocal-space mesh.

    The reciprocal shift G follows the convention
    k_source + direction / mesh_size = k_target + G.
    """

    source_kpoint_index: int
    neighbor_kpoint_index: int
    reciprocal_shift: tuple[int, int, int]
    direction: tuple[int, int, int]

    def __post_init__(self) -> None:
        for name, value in (
            ("source_kpoint_index", self.source_kpoint_index),
            ("neighbor_kpoint_index", self.neighbor_kpoint_index),
        ):
            if isinstance(value, bool) or not isinstance(value, int) or value < 0:
                raise ValueError(f"{name} must be a non-negative integer")
        shift = tuple(self.reciprocal_shift)
        direction = tuple(self.direction)
        if len(shift) != 3 or any(
            isinstance(value, bool) or not isinstance(value, int) for value in shift
        ):
            raise ValueError("reciprocal_shift must contain three integers")
        if len(direction) != 3 or sum(abs(value) for value in direction) != 1:
            raise ValueError("direction must be one signed Cartesian axis step")
        object.__setattr__(self, "reciprocal_shift", shift)
        object.__setattr__(self, "direction", direction)


def build_regular_mesh_neighbor_links(
    mesh_kpoints: Sequence[Sequence[float]],
    *,
    tolerance: float = 1e-8,
) -> tuple[QEKPointNeighbor, ...]:
    """Build six directed nearest-neighbor links per point on a full regular mesh.

    Input coordinates must be fractional reciprocal coordinates. The input
    order is preserved in all returned indices. Each point receives + and -
    links along all three reciprocal axes; boundary crossings carry the
    corresponding integer reciprocal-lattice shift. Even a one-point axis
    retains its +G and -G self-links, keeping the neighbor count fixed at six.
    """
    # Reuse the strict mesh validation, including reciprocal-equivalent
    # duplicate detection and tolerance validation.
    map_path_kpoints_to_regular_mesh(mesh_kpoints, mesh_kpoints, tolerance=tolerance)
    mesh = tuple(
        _fractional_kpoint(point, f"mesh k-point {index}")
        for index, point in enumerate(mesh_kpoints)
    )
    levels: list[list[float]] = [[], [], []]
    for point in mesh:
        for axis, coordinate in enumerate(point):
            wrapped = coordinate % 1.0
            if _periodic_coordinate_distance(wrapped, 0.0) <= tolerance:
                wrapped = 0.0
            if not any(
                _periodic_coordinate_distance(wrapped, existing) <= tolerance
                for existing in levels[axis]
            ):
                levels[axis].append(wrapped)
    for axis_levels in levels:
        axis_levels.sort()
        count = len(axis_levels)
        gaps = (
            [1.0] if count == 1 else [
                ((axis_levels[(index + 1) % count] - axis_levels[index]) % 1.0)
                for index in range(count)
            ]
        )
        expected_gap = 1.0 / count
        if any(abs(gap - expected_gap) > tolerance for gap in gaps):
            raise QEWannierMeshError(
                "mesh coordinate levels are not uniformly spaced on the reciprocal torus"
            )

    slots: dict[tuple[int, int, int], int] = {}
    source_slots: list[tuple[int, int, int]] = []
    for mesh_index, point in enumerate(mesh):
        slot = []
        for axis, coordinate in enumerate(point):
            wrapped = coordinate % 1.0
            distances = [
                _periodic_coordinate_distance(wrapped, level)
                for level in levels[axis]
            ]
            nearest = min(range(len(distances)), key=distances.__getitem__)
            if distances[nearest] > tolerance:
                raise QEWannierMeshError("mesh point does not match an inferred grid level")
            slot.append(nearest)
        key = tuple(slot)
        if key in slots:
            raise QEWannierMeshError(
                "mesh contains duplicate k-points modulo reciprocal-lattice translations"
            )
        slots[key] = mesh_index
        source_slots.append(key)

    links: list[QEKPointNeighbor] = []
    for source_index, source_point in enumerate(mesh):
        source_slot = source_slots[source_index]
        for axis in range(3):
            step = 1.0 / len(levels[axis])
            for sign in (1, -1):
                target_slot = list(source_slot)
                target_slot[axis] = (
                    target_slot[axis] + sign
                ) % len(levels[axis])
                target_key = tuple(target_slot)
                target_index = slots[target_key]
                target_point = mesh[target_index]
                shift = [0, 0, 0]
                raw_shift = source_point[axis] + sign * step - target_point[axis]
                nearest_shift = round(raw_shift)
                if abs(raw_shift - nearest_shift) > tolerance:
                    raise QEWannierMeshError(
                        "neighbor coordinates do not differ by a mesh step plus an integer shift"
                    )
                shift[axis] = int(nearest_shift)
                direction = [0, 0, 0]
                direction[axis] = sign
                links.append(QEKPointNeighbor(
                    source_kpoint_index=source_index,
                    neighbor_kpoint_index=target_index,
                    reciprocal_shift=tuple(shift),
                    direction=tuple(direction),
                ))
    return tuple(links)



def validate_qe_neighbor_links(
    saved_kpoints: QESavedKPointData,
    neighbor_links: Sequence[QEKPointNeighbor],
    *,
    tolerance: float = 1e-8,
) -> None:
    """Check a neighbor graph against the regular mesh in the QE saved XML."""
    if not isinstance(saved_kpoints, QESavedKPointData):
        raise TypeError("saved_kpoints must be QESavedKPointData from the QE XML parser")
    if isinstance(neighbor_links, (str, bytes)) or not neighbor_links:
        raise QEWannierMeshError("neighbor_links cannot be empty")
    if any(not isinstance(link, QEKPointNeighbor) for link in neighbor_links):
        raise QEWannierMeshError("neighbor_links must contain QEKPointNeighbor records")

    expected_links = build_regular_mesh_neighbor_links(
        saved_kpoints.crystal_kpoints, tolerance=tolerance
    )
    def identity(link: QEKPointNeighbor):
        return (
            link.source_kpoint_index,
            link.neighbor_kpoint_index,
            link.reciprocal_shift,
            link.direction,
        )
    expected = {identity(link) for link in expected_links}
    observed = {identity(link) for link in neighbor_links}
    if len(observed) != len(neighbor_links):
        raise QEWannierMeshError("neighbor graph contains duplicate links")
    missing = expected - observed
    extra = observed - expected
    if missing or extra:
        first_missing = sorted(missing)[:1]
        first_extra = sorted(extra)[:1]
        raise QEWannierMeshError(
            "neighbor graph does not match QE XML k-point mesh: "
            f"{len(missing)} missing and {len(extra)} unexpected links; "
            f"first missing={first_missing}, first unexpected={first_extra}"
        )


def extract_path_neighbor_links(
    path_indices: Sequence[int],
    neighbor_links: Sequence[QEKPointNeighbor],
    *,
    directions: Sequence[Sequence[int]] | None = None,
) -> tuple[QEKPointNeighbor, ...]:
    """Select the exact directed mesh edge for each consecutive path sample.

    Every consecutive pair must be one nearest-neighbor mesh step. Optional
    signed axis directions disambiguate two-point periodic axes, where + and -
    steps can share the same source and target indices but have different G
    shifts. Sparse path vertices and diagonal jumps are rejected; callers must
    provide the intermediate mesh samples rather than inventing a route.
    """
    if isinstance(path_indices, (str, bytes)):
        raise QEWannierMeshError("path_indices must be a sequence of mesh indices")
    indices = tuple(path_indices)
    if not indices:
        raise QEWannierMeshError("path_indices cannot be empty")
    if any(
        isinstance(index, bool) or not isinstance(index, int) or index < 0
        for index in indices
    ):
        raise QEWannierMeshError("path_indices must contain non-negative integers")
    if isinstance(neighbor_links, (str, bytes)) or not neighbor_links:
        raise QEWannierMeshError("neighbor_links cannot be empty")
    if any(not isinstance(link, QEKPointNeighbor) for link in neighbor_links):
        raise QEWannierMeshError("neighbor_links must contain QEKPointNeighbor records")

    direction_hints = None
    if directions is not None:
        if isinstance(directions, (str, bytes)):
            raise QEWannierMeshError("directions must contain one direction per path segment")
        direction_hints = tuple(tuple(direction) for direction in directions)
        if len(direction_hints) != len(indices) - 1:
            raise QEWannierMeshError(
                "directions must contain one direction per path segment"
            )
        for direction in direction_hints:
            if (
                len(direction) != 3
                or any(isinstance(value, bool) or not isinstance(value, int) for value in direction)
                or sum(abs(value) for value in direction) != 1
            ):
                raise QEWannierMeshError(
                    "each path direction must be one signed Cartesian axis step"
                )

    by_pair: dict[tuple[int, int], list[QEKPointNeighbor]] = {}
    for link in neighbor_links:
        by_pair.setdefault(
            (link.source_kpoint_index, link.neighbor_kpoint_index), []
        ).append(link)

    selected = []
    for segment_index, (source, target) in enumerate(zip(indices, indices[1:])):
        candidates = by_pair.get((source, target), [])
        if direction_hints is not None:
            candidates = [
                link for link in candidates
                if link.direction == direction_hints[segment_index]
            ]
        if not candidates:
            raise QEWannierMeshError(
                f"path segment {segment_index} ({source} -> {target}) is not "
                "a matching directed nearest-neighbor mesh link"
            )
        if len(candidates) != 1:
            raise QEWannierMeshError(
                f"path segment {segment_index} ({source} -> {target}) is ambiguous; "
                "supply its signed axis direction"
            )
        selected.append(candidates[0])
    return tuple(selected)

def validate_mmn_neighbor_graph(
    overlap_data: QEBlochOverlapData,
    expected_links: Sequence[QEKPointNeighbor],
) -> None:
    """Require an MMN file's directed neighbor graph to match the expected mesh.

    The comparison includes source index, target index and reciprocal G shift.
    It intentionally ignores file ordering and neighbor ordinal: the graph
    identity is physical, while MMN block order is preserved by the parser.
    Raises QEWannierMeshError with a concise missing/unexpected-edge report.
    """
    if not isinstance(overlap_data, QEBlochOverlapData):
        raise QEWannierMeshError("overlap_data must be QEBlochOverlapData")
    if isinstance(expected_links, (str, bytes)) or not expected_links:
        raise QEWannierMeshError("expected_links cannot be empty")
    if any(not isinstance(link, QEKPointNeighbor) for link in expected_links):
        raise QEWannierMeshError("expected_links must contain QEKPointNeighbor records")

    def identity(source: int, target: int, shift: tuple[int, int, int]):
        return source, target, shift

    expected = [identity(
        link.source_kpoint_index,
        link.neighbor_kpoint_index,
        link.reciprocal_shift,
    ) for link in expected_links]
    actual = [identity(
        block.kpoint_index,
        block.neighbor_kpoint_index,
        block.reciprocal_shift,
    ) for block in overlap_data.blocks]

    if len(set(expected)) != len(expected):
        raise QEWannierMeshError("expected neighbor graph contains duplicate directed links")
    if len(expected) != overlap_data.number_of_kpoints * overlap_data.neighbors_per_kpoint:
        raise QEWannierMeshError(
            "expected neighbor graph size does not match MMN dimensions"
        )
    if any(source >= overlap_data.number_of_kpoints or target >= overlap_data.number_of_kpoints
           for source, target, _ in expected):
        raise QEWannierMeshError("expected neighbor graph references an out-of-range k-point")

    expected_set, actual_set = set(expected), set(actual)
    missing = sorted(expected_set - actual_set)
    unexpected = sorted(actual_set - expected_set)
    if missing or unexpected:
        details = []
        if missing:
            details.append(f"missing MMN edges: {missing[:3]}")
        if unexpected:
            details.append(f"unexpected MMN edges: {unexpected[:3]}")
        raise QEWannierMeshError("MMN neighbor graph does not match expected mesh; " + "; ".join(details))


def extract_path_overlap_blocks(
    overlap_data: QEBlochOverlapData,
    path_neighbor_links: Sequence[QEKPointNeighbor],
) -> tuple[QEBlochOverlapBlock, ...]:
    """Select MMN overlap blocks matching directed path edges, in path order.

    Matching uses the complete (source, target, reciprocal G) identity.
    This matters on periodic meshes where the same pair of k-point indices
    can be connected by distinct directed edges with different G shifts.
    """
    if not isinstance(overlap_data, QEBlochOverlapData):
        raise QEWannierMeshError("overlap_data must be QEBlochOverlapData")
    if isinstance(path_neighbor_links, (str, bytes)) or not path_neighbor_links:
        raise QEWannierMeshError("path_neighbor_links cannot be empty")
    if any(
        not isinstance(link, QEKPointNeighbor) for link in path_neighbor_links
    ):
        raise QEWannierMeshError(
            "path_neighbor_links must contain QEKPointNeighbor records"
        )

    blocks_by_edge = {
        (block.kpoint_index, block.neighbor_kpoint_index, block.reciprocal_shift): block
        for block in overlap_data.blocks
    }
    selected = []
    for path_position, link in enumerate(path_neighbor_links):
        if (
            link.source_kpoint_index >= overlap_data.number_of_kpoints
            or link.neighbor_kpoint_index >= overlap_data.number_of_kpoints
        ):
            raise QEWannierMeshError(
                f"path edge {path_position} references a k-point outside the MMN data"
            )
        key = (
            link.source_kpoint_index,
            link.neighbor_kpoint_index,
            link.reciprocal_shift,
        )
        block = blocks_by_edge.get(key)
        if block is None:
            raise QEWannierMeshError(
                f"MMN data is missing path edge {path_position} "
                f"(source={key[0]}, target={key[1]}, G={key[2]})"
            )
        selected.append(block)
    return tuple(selected)

def render_wannier_nnkpts_block(
    neighbor_links: Sequence[QEKPointNeighbor],
    *,
    number_of_kpoints: int,
) -> str:
    """Render a validated Wannier90 .nnkp nnkpts block.

    K-point indices in QEKPointNeighbor are zero-based; the emitted Wannier90
    block uses one-based indices. All source k-points must have the same
    positive number of neighbors, as required by the .nnkp format.
    """
    if (
        isinstance(number_of_kpoints, bool)
        or not isinstance(number_of_kpoints, int)
        or number_of_kpoints < 1
    ):
        raise QEWannierMeshError("number_of_kpoints must be a positive integer")
    if not neighbor_links:
        raise QEWannierMeshError("neighbor_links cannot be empty")
    if any(not isinstance(link, QEKPointNeighbor) for link in neighbor_links):
        raise QEWannierMeshError("neighbor_links must contain QEKPointNeighbor records")

    grouped: list[list[QEKPointNeighbor]] = [
        [] for _ in range(number_of_kpoints)
    ]
    seen: set[tuple[int, int, tuple[int, int, int]]] = set()
    for link in neighbor_links:
        if link.source_kpoint_index >= number_of_kpoints:
            raise QEWannierMeshError("neighbor source index is outside the k-point list")
        if link.neighbor_kpoint_index >= number_of_kpoints:
            raise QEWannierMeshError("neighbor target index is outside the k-point list")
        key = (
            link.source_kpoint_index,
            link.neighbor_kpoint_index,
            link.reciprocal_shift,
        )
        if key in seen:
            raise QEWannierMeshError("neighbor graph contains a duplicate link")
        seen.add(key)
        grouped[link.source_kpoint_index].append(link)

    counts = {len(group) for group in grouped}
    if 0 in counts or len(counts) != 1:
        raise QEWannierMeshError(
            "every k-point must have the same positive number of neighbors"
        )
    neighbors_per_kpoint = counts.pop()
    lines = ["begin nnkpts", str(neighbors_per_kpoint)]
    for source_index, group in enumerate(grouped):
        for link in group:
            gx, gy, gz = link.reciprocal_shift
            lines.append(
                f"{source_index + 1} {link.neighbor_kpoint_index + 1} "
                f"{gx} {gy} {gz}"
            )
    lines.append("end nnkpts")
    return "\n".join(lines)


def _reciprocal_lattice_rows_angstrom(
    direct_lattice_rows_bohr: Sequence[Sequence[float]],
) -> tuple[tuple[float, float, float], ...]:
    """Return reciprocal lattice rows (2*pi*A^-T) in inverse Angstrom."""
    bohr_angstrom = 0.529177210903
    rows = tuple(tuple(float(value) * bohr_angstrom for value in row)
                 for row in direct_lattice_rows_bohr)
    if len(rows) != 3 or any(len(row) != 3 for row in rows):
        raise QEWannierMeshError("direct lattice must contain three 3-vectors")
    a, b, c = rows
    det = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    if not isfinite(det) or abs(det) <= 1e-14:
        raise QEWannierMeshError("direct lattice must be nonsingular")
    inverse = (
        ((b[1]*c[2]-b[2]*c[1])/det, (a[2]*c[1]-a[1]*c[2])/det, (a[1]*b[2]-a[2]*b[1])/det),
        ((b[2]*c[0]-b[0]*c[2])/det, (a[0]*c[2]-a[2]*c[0])/det, (a[2]*b[0]-a[0]*b[2])/det),
        ((b[0]*c[1]-b[1]*c[0])/det, (a[1]*c[0]-a[0]*c[1])/det, (a[0]*b[1]-a[1]*b[0])/det),
    )
    twopi = 2.0 * 3.141592653589793
    return tuple(tuple(twopi * inverse[j][i] for j in range(3)) for i in range(3))


def render_wannier_nnkp(
    saved_kpoints: QESavedKPointData,
    neighbor_links: Sequence[QEKPointNeighbor],
    projections: Sequence[QEWannierProjection],
    *,
    exclude_bands: Sequence[int] = (),
) -> str:
    """Render a complete scalar-spin .nnkp payload for a saved QE full mesh.

    The QE XML order is retained verbatim for kpoints and all link indices.
    Explicit projections are required: the caller must choose physically
    meaningful centres/orbitals rather than receiving guessed defaults.
    """
    if not isinstance(saved_kpoints, QESavedKPointData):
        raise QEWannierMeshError("saved_kpoints must be QESavedKPointData")
    if len(saved_kpoints.crystal_kpoints) != saved_kpoints.number_of_kpoints:
        raise QEWannierMeshError("saved QE k-point count is inconsistent")
    expected_links = build_regular_mesh_neighbor_links(saved_kpoints.crystal_kpoints)
    if tuple(neighbor_links) != expected_links:
        raise QEWannierMeshError(
            "neighbor_links must be the regular-mesh graph built from this saved QE k-point order"
        )
    if isinstance(projections, (str, bytes)) or not projections:
        raise QEWannierMeshError("at least one explicit Wannier projection is required")
    if any(not isinstance(item, QEWannierProjection) for item in projections):
        raise QEWannierMeshError("projections must contain QEWannierProjection records")
    excluded = tuple(exclude_bands)
    if any(isinstance(value, bool) or not isinstance(value, int) or value < 1 for value in excluded):
        raise QEWannierMeshError("exclude_bands must contain positive one-based integers")
    if len(set(excluded)) != len(excluded):
        raise QEWannierMeshError("exclude_bands cannot contain duplicates")
    real = tuple(tuple(value * 0.529177210903 for value in row)
                 for row in saved_kpoints.direct_lattice_vectors_bohr)
    recip = _reciprocal_lattice_rows_angstrom(saved_kpoints.direct_lattice_vectors_bohr)
    nnkpts = render_wannier_nnkpts_block(
        neighbor_links, number_of_kpoints=saved_kpoints.number_of_kpoints
    )
    lines = [
        "Generated by MolecularLab; QE saved k-point order preserved",
        "calc_only_A : F",
        "begin real_lattice",
    ]
    lines.extend("  " + "  ".join(f"{value:.12f}" for value in row) for row in real)
    lines.extend(("end real_lattice", "begin recip_lattice"))
    lines.extend("  " + "  ".join(f"{value:.12f}" for value in row) for row in recip)
    lines.extend(("end recip_lattice", "begin kpoints", str(saved_kpoints.number_of_kpoints)))
    lines.extend("  " + "  ".join(f"{value:.12f}" for value in point)
                 for point in saved_kpoints.crystal_kpoints)
    lines.extend(("end kpoints", "begin projections", str(len(projections))))
    for projection in projections:
        centre = "  ".join(f"{value:.8f}" for value in projection.centre)
        lines.append(
            f"{centre}  {projection.angular_momentum}  "
            f"{projection.magnetic_quantum_number}  {projection.radial_index}"
        )
        axes = (*projection.z_axis, *projection.x_axis, projection.zona_per_angstrom)
        lines.append("  " + "  ".join(f"{value:.8f}" for value in axes))
    lines.extend(("end projections", nnkpts, "begin exclude_bands", str(len(excluded))))
    lines.extend(str(value) for value in excluded)
    lines.append("end exclude_bands")
    return "\n".join(lines) + "\n"


def write_wannier_nnkp(
    path: str | Path,
    saved_kpoints: QESavedKPointData,
    neighbor_links: Sequence[QEKPointNeighbor],
    projections: Sequence[QEWannierProjection],
    *,
    exclude_bands: Sequence[int] = (),
) -> Path:
    """Render and write a complete scalar-spin .nnkp file."""
    output_path = Path(path)
    content = render_wannier_nnkp(
        saved_kpoints, neighbor_links, projections, exclude_bands=exclude_bands
    )
    output_path.write_text(content, encoding="utf-8", newline="\n")
    return output_path


def qe_kpoints_2pi_over_alat_to_crystal(
    kpoints: Sequence[Sequence[float]],
    direct_lattice_vectors_bohr: Sequence[Sequence[float]],
    *,
    alat_bohr: float,
) -> tuple[tuple[float, float, float], ...]:
    """Convert QE Cartesian k-points (2*pi/alat units) to crystal coordinates.

    The three direct-lattice vectors are rows in Cartesian Bohr coordinates.
    For each k vector x expressed in units of 2*pi/alat, the returned
    fractional reciprocal coordinates are f_j = dot(a_j, x) / alat.
    """
    if isinstance(alat_bohr, bool) or not isinstance(alat_bohr, (int, float)):
        raise QEWannierMeshError("alat_bohr must be a finite positive number")
    alat = float(alat_bohr)
    if not isfinite(alat) or alat <= 0.0:
        raise QEWannierMeshError("alat_bohr must be a finite positive number")
    if len(direct_lattice_vectors_bohr) != 3:
        raise QEWannierMeshError("direct_lattice_vectors_bohr must contain three vectors")
    lattice = tuple(
        _fractional_kpoint(vector, f"direct lattice vector {index}")
        for index, vector in enumerate(direct_lattice_vectors_bohr)
    )
    a1, a2, a3 = lattice
    determinant = (
        a1[0] * (a2[1] * a3[2] - a2[2] * a3[1])
        - a1[1] * (a2[0] * a3[2] - a2[2] * a3[0])
        + a1[2] * (a2[0] * a3[1] - a2[1] * a3[0])
    )
    if not isfinite(determinant) or abs(determinant) <= 1e-14:
        raise QEWannierMeshError("direct lattice vectors must form a nonsingular cell")
    converted = []
    for index, point in enumerate(kpoints):
        cartesian = _fractional_kpoint(
            point, f"QE Cartesian k-point {index}"
        )
        converted.append(tuple(
            sum(lattice[axis][component] * cartesian[component] for component in range(3))
            / alat
            for axis in range(3)
        ))
    return tuple(converted)

def _float_token(value: str) -> float:
    return float(value.replace("D", "E").replace("d", "e"))


@dataclass(frozen=True, slots=True)
class QEBandOverlapAssignment:
    """Maximum-overlap one-to-one band mapping for one directed k-point edge."""

    source_to_target: tuple[int, ...]
    overlap_magnitudes: tuple[float, ...]
    total_squared_overlap: float

    def __post_init__(self) -> None:
        mapping = tuple(self.source_to_target)
        magnitudes = tuple(float(value) for value in self.overlap_magnitudes)
        if not mapping or len(mapping) != len(magnitudes):
            raise ValueError("band mapping and overlap magnitudes must have equal non-zero lengths")
        if set(mapping) != set(range(len(mapping))):
            raise ValueError("source_to_target must be a permutation of target band indices")
        if any(not isfinite(value) or value < 0.0 for value in magnitudes):
            raise ValueError("overlap magnitudes must be finite and non-negative")
        total = float(self.total_squared_overlap)
        if not isfinite(total) or total < 0.0:
            raise ValueError("total_squared_overlap must be finite and non-negative")
        object.__setattr__(self, "source_to_target", mapping)
        object.__setattr__(self, "overlap_magnitudes", magnitudes)
        object.__setattr__(self, "total_squared_overlap", total)


def _maximum_weight_assignment(weights: Sequence[Sequence[float]]) -> tuple[int, ...]:
    """Hungarian assignment maximizing a finite square weight matrix."""
    size = len(weights)
    if size < 1 or any(len(row) != size for row in weights):
        raise QEWannierMeshError("overlap assignment requires a non-empty square matrix")
    maximum = max(value for row in weights for value in row)
    costs = [[maximum - value for value in row] for row in weights]
    u = [0.0] * (size + 1)
    v = [0.0] * (size + 1)
    p = [0] * (size + 1)
    way = [0] * (size + 1)
    for i in range(1, size + 1):
        p[0] = i
        min_values = [float("inf")] * (size + 1)
        used = [False] * (size + 1)
        j0 = 0
        while True:
            used[j0] = True
            i0 = p[j0]
            delta = float("inf")
            j1 = 0
            for j in range(1, size + 1):
                if used[j]:
                    continue
                current = costs[i0 - 1][j - 1] - u[i0] - v[j]
                if current < min_values[j]:
                    min_values[j] = current
                    way[j] = j0
                if min_values[j] < delta:
                    delta = min_values[j]
                    j1 = j
            for j in range(size + 1):
                if used[j]:
                    u[p[j]] += delta
                    v[j] -= delta
                else:
                    min_values[j] -= delta
            j0 = j1
            if p[j0] == 0:
                break
        while True:
            j1 = way[j0]
            p[j0] = p[j1]
            j0 = j1
            if j0 == 0:
                break
    assignment = [0] * size
    for target in range(1, size + 1):
        assignment[p[target] - 1] = target - 1
    return tuple(assignment)


def assign_bands_by_overlap(
    overlap_block: QEBlochOverlapBlock,
) -> QEBandOverlapAssignment:
    """Find the global one-to-one band mapping maximizing summed |M_mn|^2.

    The returned mapping is source-band index -> target-band index. This
    deterministic assignment is intended for isolated, non-degenerate bands;
    it does not identify unique states inside degenerate subspaces.
    """
    if not isinstance(overlap_block, QEBlochOverlapBlock):
        raise QEWannierMeshError("overlap_block must be QEBlochOverlapBlock")
    magnitudes = tuple(
        tuple(abs(value) for value in row) for row in overlap_block.matrix
    )
    weights = tuple(
        tuple(value * value for value in row) for row in magnitudes
    )
    mapping = _maximum_weight_assignment(weights)
    scores = tuple(magnitudes[source][target] for source, target in enumerate(mapping))
    total = sum(weights[source][target] for source, target in enumerate(mapping))
    return QEBandOverlapAssignment(mapping, scores, total)


@dataclass(frozen=True, slots=True)
class QEBandPathTracking:
    """Band-index propagation across an ordered sequence of k-point edges."""

    kpoint_indices: tuple[int, ...]
    bands_by_kpoint: tuple[tuple[int, ...], ...]
    edge_assignments: tuple[QEBandOverlapAssignment, ...]

    def __post_init__(self) -> None:
        kpoints = tuple(self.kpoint_indices)
        bands = tuple(tuple(row) for row in self.bands_by_kpoint)
        assignments = tuple(self.edge_assignments)
        if len(kpoints) < 2 or len(bands) != len(kpoints):
            raise ValueError("path tracking requires matching records for at least two k-points")
        if len(assignments) != len(kpoints) - 1:
            raise ValueError("one edge assignment is required between each pair of k-points")
        if any(isinstance(index, bool) or not isinstance(index, int) or index < 0
               for index in kpoints):
            raise ValueError("k-point indices must be non-negative integers")
        selected_count = len(bands[0])
        if selected_count < 1 or any(len(row) != selected_count for row in bands):
            raise ValueError("each path point must contain the same non-zero number of tracked bands")
        if any(
            isinstance(index, bool) or not isinstance(index, int) or index < 0
            for row in bands for index in row
        ):
            raise ValueError("tracked band indices must be non-negative integers")
        if any(not isinstance(item, QEBandOverlapAssignment) for item in assignments):
            raise ValueError("edge_assignments must contain QEBandOverlapAssignment records")
        for edge_index, assignment in enumerate(assignments):
            if any(index >= len(assignment.source_to_target) for index in bands[edge_index]):
                raise ValueError("tracked source band is outside an edge assignment")
            if bands[edge_index + 1] != tuple(
                assignment.source_to_target[index] for index in bands[edge_index]
            ):
                raise ValueError("tracked bands do not match composed edge assignments")
        object.__setattr__(self, "kpoint_indices", kpoints)
        object.__setattr__(self, "bands_by_kpoint", bands)
        object.__setattr__(self, "edge_assignments", assignments)


def track_bands_along_path(
    overlap_blocks: Sequence[QEBlochOverlapBlock],
    *,
    initial_bands: Sequence[int] | None = None,
) -> QEBandPathTracking:
    """Compose maximum-overlap edge permutations along a connected k-path.

    Each block must represent the next directed edge in path order. The
    returned bands_by_kpoint rows follow the selected initial band identities
    through every edge. By default all bands are tracked; initial_bands may
    select a unique subset of zero-based starting band indices.
    """
    if isinstance(overlap_blocks, (str, bytes)) or not overlap_blocks:
        raise QEWannierMeshError("overlap_blocks cannot be empty")
    blocks = tuple(overlap_blocks)
    if any(not isinstance(block, QEBlochOverlapBlock) for block in blocks):
        raise QEWannierMeshError("overlap_blocks must contain QEBlochOverlapBlock records")
    number_of_bands = blocks[0].number_of_bands
    for edge_index, block in enumerate(blocks):
        if block.number_of_bands != number_of_bands:
            raise QEWannierMeshError(
                f"overlap matrix dimensions differ at path edge {edge_index}"
            )
        if edge_index and blocks[edge_index - 1].neighbor_kpoint_index != block.kpoint_index:
            raise QEWannierMeshError(
                f"path edges are disconnected between edge {edge_index - 1} and {edge_index}"
            )

    if initial_bands is None:
        tracked = tuple(range(number_of_bands))
    else:
        if isinstance(initial_bands, (str, bytes)):
            raise QEWannierMeshError("initial_bands must contain unique zero-based band indices")
        tracked = tuple(initial_bands)
        if not tracked:
            raise QEWannierMeshError("initial_bands cannot be empty")
        if any(
            isinstance(index, bool) or not isinstance(index, int)
            or index < 0 or index >= number_of_bands
            for index in tracked
        ):
            raise QEWannierMeshError("initial_bands contains an out-of-range band index")
        if len(set(tracked)) != len(tracked):
            raise QEWannierMeshError("initial_bands must not contain duplicates")

    kpoint_indices = [blocks[0].kpoint_index]
    bands_by_kpoint = [tracked]
    assignments = []
    current = tracked
    for block in blocks:
        assignment = assign_bands_by_overlap(block)
        current = tuple(assignment.source_to_target[index] for index in current)
        assignments.append(assignment)
        bands_by_kpoint.append(current)
        kpoint_indices.append(block.neighbor_kpoint_index)

    return QEBandPathTracking(
        tuple(kpoint_indices), tuple(bands_by_kpoint), tuple(assignments)
    )


@dataclass(frozen=True, slots=True)
class QEBandSubspaceOverlap:
    """Principal-overlap singular values for two selected band subspaces."""

    source_bands: tuple[int, ...]
    target_bands: tuple[int, ...]
    singular_values: tuple[float, ...]
    total_squared_overlap: float

    def __post_init__(self) -> None:
        source = tuple(self.source_bands)
        target = tuple(self.target_bands)
        values = tuple(float(value) for value in self.singular_values)
        if not source or not target or len(values) != min(len(source), len(target)):
            raise ValueError("subspace bands and singular-value dimensions are inconsistent")
        if len(set(source)) != len(source) or len(set(target)) != len(target):
            raise ValueError("subspace band indices must be unique")
        if any(index < 0 for index in source + target):
            raise ValueError("subspace band indices must be non-negative")
        if any(not isfinite(value) or value < 0.0 for value in values):
            raise ValueError("singular values must be finite and non-negative")
        total = float(self.total_squared_overlap)
        if not isfinite(total) or total < 0.0:
            raise ValueError("total_squared_overlap must be finite and non-negative")
        object.__setattr__(self, "source_bands", source)
        object.__setattr__(self, "target_bands", target)
        object.__setattr__(self, "singular_values", values)
        object.__setattr__(self, "total_squared_overlap", total)


def group_degenerate_bands(
    energies_ev: Sequence[float],
    *,
    tolerance_ev: float,
) -> tuple[tuple[int, ...], ...]:
    """Group bands whose energy spread is within tolerance, preserving indices.

    Each group is formed against its lowest-energy member (not by transitive
    adjacent chaining), so a group never spans more than tolerance_ev.
    Energies are in eV and returned band indices are zero-based.
    """
    if isinstance(tolerance_ev, bool) or not isinstance(tolerance_ev, (int, float)):
        raise QEWannierMeshError("tolerance_ev must be a finite non-negative number")
    tolerance = float(tolerance_ev)
    if not isfinite(tolerance) or tolerance < 0.0:
        raise QEWannierMeshError("tolerance_ev must be a finite non-negative number")
    if isinstance(energies_ev, (str, bytes)) or not energies_ev:
        raise QEWannierMeshError("energies_ev cannot be empty")
    energies = tuple(energies_ev)
    if any(
        isinstance(value, bool) or not isinstance(value, (int, float))
        or not isfinite(float(value))
        for value in energies
    ):
        raise QEWannierMeshError("band energies must be finite numbers")
    ordered = sorted(range(len(energies)), key=lambda index: (float(energies[index]), index))
    groups = []
    current = []
    group_minimum = None
    for band_index in ordered:
        energy = float(energies[band_index])
        if group_minimum is None or energy - group_minimum <= tolerance:
            current.append(band_index)
            if group_minimum is None:
                group_minimum = energy
        else:
            groups.append(tuple(current))
            current = [band_index]
            group_minimum = energy
    if current:
        groups.append(tuple(current))
    return tuple(groups)


def _symmetric_eigenvalues_jacobi(matrix: Sequence[Sequence[float]]) -> tuple[float, ...]:
    """Eigenvalues of a real symmetric matrix using Jacobi rotations."""
    size = len(matrix)
    values = [[float(value) for value in row] for row in matrix]
    if size == 1:
        return (values[0][0],)
    for _ in range(100 * size * size):
        p, q = 0, 1
        largest = 0.0
        for row in range(size):
            for column in range(row + 1, size):
                candidate = abs(values[row][column])
                if candidate > largest:
                    largest = candidate
                    p, q = row, column
        scale = max(1.0, max(abs(values[i][i]) for i in range(size)))
        if largest <= 1e-14 * scale:
            break
        apq = values[p][q]
        tau = (values[q][q] - values[p][p]) / (2.0 * apq)
        sign = 1.0 if tau >= 0.0 else -1.0
        tangent = sign / (abs(tau) + (1.0 + tau * tau) ** 0.5)
        cosine = 1.0 / (1.0 + tangent * tangent) ** 0.5
        sine = tangent * cosine
        app, aqq = values[p][p], values[q][q]
        values[p][p] = app - tangent * apq
        values[q][q] = aqq + tangent * apq
        values[p][q] = values[q][p] = 0.0
        for index in range(size):
            if index in (p, q):
                continue
            aip, aiq = values[index][p], values[index][q]
            values[index][p] = values[p][index] = cosine * aip - sine * aiq
            values[index][q] = values[q][index] = sine * aip + cosine * aiq
    return tuple(sorted(values[index][index] for index in range(size)))


def _complex_matrix_singular_values(
    matrix: Sequence[Sequence[complex]],
) -> tuple[float, ...]:
    """Compute singular values without adding a NumPy/SciPy dependency."""
    row_count = len(matrix)
    column_count = len(matrix[0])
    gram = [
        [
            sum(matrix[row][left].conjugate() * matrix[row][right]
                for row in range(row_count))
            for right in range(column_count)
        ]
        for left in range(column_count)
    ]
    # Real symmetric representation of a complex Hermitian matrix. Every
    # Hermitian eigenvalue occurs twice in this 2n x 2n representation.
    size = 2 * column_count
    real_form = [[0.0] * size for _ in range(size)]
    for row in range(column_count):
        for column in range(column_count):
            value = gram[row][column]
            real_form[row][column] = value.real
            real_form[row][column_count + column] = -value.imag
            real_form[column_count + row][column] = value.imag
            real_form[column_count + row][column_count + column] = value.real
    eigenvalues = _symmetric_eigenvalues_jacobi(real_form)
    paired = [
        max(0.0, (eigenvalues[2 * index] + eigenvalues[2 * index + 1]) / 2.0)
        for index in range(column_count)
    ]
    singular = sorted((value ** 0.5 for value in paired), reverse=True)
    return tuple(singular[:min(row_count, column_count)])


def compare_band_subspaces(
    overlap_block: QEBlochOverlapBlock,
    source_bands: Sequence[int],
    target_bands: Sequence[int],
) -> QEBandSubspaceOverlap:
    """Compare two band groups through principal-overlap singular values.

    This reports subspace similarity only. It deliberately does not choose a
    one-to-one identity mapping within either group, including degenerate
    groups where individual eigenvectors are not uniquely defined.
    """
    if not isinstance(overlap_block, QEBlochOverlapBlock):
        raise QEWannierMeshError("overlap_block must be QEBlochOverlapBlock")
    groups = []
    for name, indices in (("source_bands", source_bands), ("target_bands", target_bands)):
        if isinstance(indices, (str, bytes)) or not indices:
            raise QEWannierMeshError(f"{name} cannot be empty")
        selected = tuple(indices)
        if any(
            isinstance(index, bool) or not isinstance(index, int)
            or index < 0 or index >= overlap_block.number_of_bands
            for index in selected
        ):
            raise QEWannierMeshError(f"{name} contains an out-of-range band index")
        if len(set(selected)) != len(selected):
            raise QEWannierMeshError(f"{name} must not contain duplicate indices")
        groups.append(selected)
    source, target = groups
    submatrix = tuple(
        tuple(overlap_block.matrix[row][column] for column in target)
        for row in source
    )
    singular_values = _complex_matrix_singular_values(submatrix)
    return QEBandSubspaceOverlap(
        source, target, singular_values,
        sum(value * value for value in singular_values),
    )


@dataclass(frozen=True, slots=True)
class QEDegenerateBandPathAnalysis:
    """Energy groups and pairwise subspace comparisons along a sampled path."""

    kpoint_indices: tuple[int, ...]
    energy_groups_by_kpoint: tuple[tuple[tuple[int, ...], ...], ...]
    edge_subspace_comparisons: tuple[tuple[QEBandSubspaceOverlap, ...], ...]

    def __post_init__(self) -> None:
        kpoints = tuple(self.kpoint_indices)
        groups = tuple(tuple(tuple(group) for group in point) for point in self.energy_groups_by_kpoint)
        comparisons = tuple(tuple(edge) for edge in self.edge_subspace_comparisons)
        if len(kpoints) < 2 or len(groups) != len(kpoints):
            raise ValueError("degenerate path analysis requires at least two matching k-points")
        if len(comparisons) != len(kpoints) - 1:
            raise ValueError("one subspace-comparison set is required per path edge")
        if any(not group for point in groups for group in point):
            raise ValueError("energy groups cannot be empty")
        if any(
            not isinstance(item, QEBandSubspaceOverlap)
            for edge in comparisons for item in edge
        ):
            raise ValueError("edge comparisons must contain QEBandSubspaceOverlap records")
        object.__setattr__(self, "kpoint_indices", kpoints)
        object.__setattr__(self, "energy_groups_by_kpoint", groups)
        object.__setattr__(self, "edge_subspace_comparisons", comparisons)


def analyze_degenerate_band_path(
    overlap_blocks: Sequence[QEBlochOverlapBlock],
    energies_by_kpoint_ev: Sequence[Sequence[float]],
    *,
    tolerance_ev: float,
) -> QEDegenerateBandPathAnalysis:
    """Analyze degeneracy groups and subspace continuity along a connected path.

    For every edge, all group pairs involving at least one multi-band group
    are compared by principal-overlap singular values. This intentionally
    allows one group to relate to multiple groups when a degeneracy splits,
    or multiple groups to relate to one when they merge. It does not impose a
    one-to-one group assignment. Isolated-to-isolated matching remains the
    responsibility of track_bands_along_path().
    """
    if isinstance(overlap_blocks, (str, bytes)) or not overlap_blocks:
        raise QEWannierMeshError("overlap_blocks cannot be empty")
    blocks = tuple(overlap_blocks)
    if any(not isinstance(block, QEBlochOverlapBlock) for block in blocks):
        raise QEWannierMeshError("overlap_blocks must contain QEBlochOverlapBlock records")
    if isinstance(energies_by_kpoint_ev, (str, bytes)):
        raise QEWannierMeshError("energies_by_kpoint_ev must contain one energy row per path point")
    energies = tuple(tuple(row) for row in energies_by_kpoint_ev)
    if len(energies) != len(blocks) + 1:
        raise QEWannierMeshError("energy rows must match the path k-point count")
    band_count = blocks[0].number_of_bands
    for edge_index, block in enumerate(blocks):
        if block.number_of_bands != band_count:
            raise QEWannierMeshError(f"overlap matrix dimensions differ at path edge {edge_index}")
        if edge_index and blocks[edge_index - 1].neighbor_kpoint_index != block.kpoint_index:
            raise QEWannierMeshError(f"path edges are disconnected at edge {edge_index}")
        if len(energies[edge_index]) != band_count or len(energies[edge_index + 1]) != band_count:
            raise QEWannierMeshError("each path energy row must match the overlap band dimension")

    groups = tuple(
        group_degenerate_bands(row, tolerance_ev=tolerance_ev)
        for row in energies
    )
    comparisons_by_edge = []
    for edge_index, block in enumerate(blocks):
        edge_comparisons = []
        for source_group in groups[edge_index]:
            for target_group in groups[edge_index + 1]:
                if len(source_group) > 1 or len(target_group) > 1:
                    edge_comparisons.append(
                        compare_band_subspaces(block, source_group, target_group)
                    )
        comparisons_by_edge.append(tuple(edge_comparisons))

    return QEDegenerateBandPathAnalysis(
        (blocks[0].kpoint_index,) + tuple(block.neighbor_kpoint_index for block in blocks),
        groups,
        tuple(comparisons_by_edge),
    )


@dataclass(frozen=True, slots=True)
class QEBandEigenvalueData:
    """Complete Wannier90 .eig eigenvalue table in eV.

    energies_by_kpoint_ev is indexed [zero-based k-point][zero-based band].
    """

    number_of_bands: int
    number_of_kpoints: int
    energies_by_kpoint_ev: tuple[tuple[float, ...], ...]

    def __post_init__(self) -> None:
        for name, value in (("number_of_bands", self.number_of_bands),
                            ("number_of_kpoints", self.number_of_kpoints)):
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        rows = tuple(tuple(float(value) for value in row)
                     for row in self.energies_by_kpoint_ev)
        if len(rows) != self.number_of_kpoints or any(
            len(row) != self.number_of_bands for row in rows
        ):
            raise ValueError("eigenvalue table dimensions do not match its declared shape")
        if any(not isfinite(value) for row in rows for value in row):
            raise ValueError("eigenvalues must be finite")
        object.__setattr__(self, "energies_by_kpoint_ev", rows)

    def path_energies(self, kpoint_indices: Sequence[int]) -> tuple[tuple[float, ...], ...]:
        """Return eigenvalue rows for an ordered zero-based k-point path."""
        if isinstance(kpoint_indices, (str, bytes)) or not kpoint_indices:
            raise QEWannierParseError("kpoint_indices cannot be empty")
        indices = tuple(kpoint_indices)
        if any(isinstance(index, bool) or not isinstance(index, int)
               or index < 0 or index >= self.number_of_kpoints for index in indices):
            raise QEWannierParseError("path contains an out-of-range k-point index")
        return tuple(self.energies_by_kpoint_ev[index] for index in indices)



def parse_wannier_win_kpoints(text: str) -> tuple[tuple[float, float, float], ...]:
    """Parse the explicit fractional k-point list from a Wannier90 .win block."""
    if not isinstance(text, str):
        raise TypeError("Wannier .win input must be text")
    lines = text.splitlines()
    begin_indices = [
        index for index, line in enumerate(lines)
        if line.strip().lower() == "begin kpoints"
    ]
    end_indices = [
        index for index, line in enumerate(lines)
        if line.strip().lower() == "end kpoints"
    ]
    if len(begin_indices) != 1 or len(end_indices) != 1:
        raise QEWannierParseError(
            "Wannier .win must contain exactly one begin kpoints/end kpoints block"
        )
    begin, end = begin_indices[0], end_indices[0]
    if end <= begin:
        raise QEWannierParseError("Wannier .win kpoints block has invalid begin/end order")

    points = []
    for line_number, line in enumerate(lines[begin + 1:end], start=begin + 2):
        record = line.split("#", 1)[0].strip()
        if not record:
            continue
        tokens = record.split()
        if len(tokens) != 3:
            raise QEWannierParseError(
                f"Wannier .win kpoints line {line_number} must contain exactly three coordinates"
            )
        try:
            point = tuple(_float_token(token) for token in tokens)
        except ValueError as exc:
            raise QEWannierParseError(
                f"Wannier .win kpoints line {line_number} contains a non-numeric coordinate"
            ) from exc
        if any(not isfinite(value) for value in point):
            raise QEWannierParseError(
                f"Wannier .win kpoints line {line_number} coordinates must be finite"
            )
        points.append(point)
    if not points:
        raise QEWannierParseError("Wannier .win kpoints block cannot be empty")
    return tuple(points)


def read_wannier_win_kpoints(path: str | Path) -> tuple[tuple[float, float, float], ...]:
    """Read an explicit kpoints block from a Wannier90 .win file."""
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError as exc:
        raise QEWannierParseError(f"Could not read Wannier .win file {path}: {exc}") from exc
    return parse_wannier_win_kpoints(text)


def parse_wannier_eig(text: str) -> QEBandEigenvalueData:
    """Parse .eig records: 1-based band index, 1-based k-point index, energy eV."""
    if not isinstance(text, str):
        raise TypeError("EIG input must be text")
    records = []
    max_band = max_kpoint = 0
    for line_number, line in enumerate(text.splitlines(), start=1):
        if not line.strip():
            continue
        fields = line.split()
        if len(fields) != 3:
            raise QEWannierParseError(
                f"EIG line {line_number} must contain band index, k-point index and energy"
            )
        try:
            band_index, kpoint_index = int(fields[0]), int(fields[1])
            energy = _float_token(fields[2])
        except ValueError as exc:
            raise QEWannierParseError(
                f"EIG line {line_number} contains an invalid numeric field"
            ) from exc
        if band_index < 1 or kpoint_index < 1:
            raise QEWannierParseError(
                f"EIG line {line_number} indices must be positive and one-based"
            )
        if not isfinite(energy):
            raise QEWannierParseError(f"EIG line {line_number} energy must be finite")
        records.append((band_index, kpoint_index, energy, line_number))
        max_band = max(max_band, band_index)
        max_kpoint = max(max_kpoint, kpoint_index)
    if not records:
        raise QEWannierParseError("EIG file contains no eigenvalue records")

    table = [[None] * max_band for _ in range(max_kpoint)]
    for band_index, kpoint_index, energy, line_number in records:
        if table[kpoint_index - 1][band_index - 1] is not None:
            raise QEWannierParseError(
                f"EIG line {line_number} duplicates band {band_index}, k-point {kpoint_index}"
            )
        table[kpoint_index - 1][band_index - 1] = energy
    missing = [
        (band + 1, kpoint + 1)
        for kpoint, row in enumerate(table)
        for band, value in enumerate(row) if value is None
    ]
    if missing:
        raise QEWannierParseError(
            f"EIG file is incomplete; missing band/k-point records {missing[:5]}"
        )
    try:
        return QEBandEigenvalueData(
            max_band, max_kpoint,
            tuple(tuple(float(value) for value in row) for row in table),
        )
    except ValueError as exc:
        raise QEWannierParseError(str(exc)) from exc


def read_wannier_eig(path: str | Path) -> QEBandEigenvalueData:
    """Read and parse a Wannier90 .eig file."""
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError as exc:
        raise QEWannierParseError(f"Could not read EIG file {path}: {exc}") from exc
    return parse_wannier_eig(text)


@dataclass(frozen=True, slots=True)
class QEWannierProjectionData:
    """Complete Wannier90 .amn projection tensor in complex form.

    projections_by_kpoint_ev[k][band][wannier] stores A_mn(k).
    Indices are zero-based in memory; source .amn indices are one-based.
    """

    number_of_bands: int
    number_of_kpoints: int
    number_of_wannier_functions: int
    projections_by_kpoint: tuple[tuple[tuple[complex, ...], ...], ...]
    comment: str = ""

    def __post_init__(self) -> None:
        for name, value in (
            ("number_of_bands", self.number_of_bands),
            ("number_of_kpoints", self.number_of_kpoints),
            ("number_of_wannier_functions", self.number_of_wannier_functions),
        ):
            if isinstance(value, bool) or not isinstance(value, int) or value < 1:
                raise ValueError(f"{name} must be a positive integer")
        tensor = tuple(
            tuple(tuple(complex(value) for value in row) for row in point)
            for point in self.projections_by_kpoint
        )
        if len(tensor) != self.number_of_kpoints or any(
            len(point) != self.number_of_bands for point in tensor
        ) or any(
            len(row) != self.number_of_wannier_functions
            for point in tensor for row in point
        ):
            raise ValueError("AMN projection tensor dimensions do not match its declared shape")
        if any(
            not isfinite(value.real) or not isfinite(value.imag)
            for point in tensor for row in point for value in row
        ):
            raise ValueError("AMN projection values must be finite")
        object.__setattr__(self, "projections_by_kpoint", tensor)


def parse_wannier_amn(text: str) -> QEWannierProjectionData:
    """Parse .amn records: band, Wannier projection, k-point, real, imaginary."""
    if not isinstance(text, str):
        raise TypeError("AMN input must be text")
    lines = text.splitlines()
    if len(lines) < 2:
        raise QEWannierParseError("AMN file is missing its comment or dimensions line")
    comment = lines[0].strip()
    dimensions_line = 1
    while dimensions_line < len(lines) and not lines[dimensions_line].strip():
        dimensions_line += 1
    if dimensions_line >= len(lines):
        raise QEWannierParseError("AMN file is missing its dimensions line")
    fields = lines[dimensions_line].split()
    if len(fields) != 3:
        raise QEWannierParseError("AMN dimensions line must contain three integers")
    try:
        number_of_bands, number_of_kpoints, number_of_wann = (
            int(value) for value in fields
        )
    except ValueError as exc:
        raise QEWannierParseError("AMN dimensions must be integers") from exc
    if min(number_of_bands, number_of_kpoints, number_of_wann) < 1:
        raise QEWannierParseError("AMN dimensions must all be positive")

    tensor = [
        [[None] * number_of_wann for _ in range(number_of_bands)]
        for _ in range(number_of_kpoints)
    ]
    for line_number, line in enumerate(lines[dimensions_line + 1:], start=dimensions_line + 2):
        if not line.strip():
            continue
        record = line.split()
        if len(record) != 5:
            raise QEWannierParseError(
                f"AMN line {line_number} must contain three indices and two real values"
            )
        try:
            band, wannier, kpoint = (int(value) for value in record[:3])
            real, imaginary = (_float_token(value) for value in record[3:])
        except ValueError as exc:
            raise QEWannierParseError(
                f"AMN line {line_number} contains an invalid numeric field"
            ) from exc
        if not (1 <= band <= number_of_bands
                and 1 <= wannier <= number_of_wann
                and 1 <= kpoint <= number_of_kpoints):
            raise QEWannierParseError(
                f"AMN line {line_number} contains an out-of-range one-based index"
            )
        if not isfinite(real) or not isfinite(imaginary):
            raise QEWannierParseError(f"AMN line {line_number} values must be finite")
        slot = tensor[kpoint - 1][band - 1]
        if slot[wannier - 1] is not None:
            raise QEWannierParseError(
                f"AMN line {line_number} duplicates band {band}, Wannier {wannier}, k-point {kpoint}"
            )
        slot[wannier - 1] = complex(real, imaginary)

    missing = [
        (band + 1, wannier + 1, kpoint + 1)
        for kpoint, point in enumerate(tensor)
        for band, row in enumerate(point)
        for wannier, value in enumerate(row) if value is None
    ]
    if missing:
        raise QEWannierParseError(
            f"AMN file is incomplete; missing band/Wannier/k-point records {missing[:5]}"
        )
    return QEWannierProjectionData(
        number_of_bands, number_of_kpoints, number_of_wann,
        tuple(tuple(tuple(value for value in row) for row in point) for point in tensor),
        comment,
    )


def read_wannier_amn(path: str | Path) -> QEWannierProjectionData:
    """Read and parse a Wannier90 .amn file."""
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError as exc:
        raise QEWannierParseError(f"Could not read AMN file {path}: {exc}") from exc
    return parse_wannier_amn(text)


def validate_wannier_projection_definitions(
    projections: Sequence[QEWannierProjection],
    projection_data: QEWannierProjectionData,
) -> None:
    """Check that explicit .nnkp projection definitions match .amn num_wann."""
    if isinstance(projections, (str, bytes)) or not projections:
        raise QEWannierParseError("explicit projections cannot be empty")
    if any(not isinstance(item, QEWannierProjection) for item in projections):
        raise QEWannierParseError(
            "projections must contain QEWannierProjection records"
        )
    if not isinstance(projection_data, QEWannierProjectionData):
        raise QEWannierParseError(
            "projection_data must be QEWannierProjectionData"
        )
    if len(projections) != projection_data.number_of_wannier_functions:
        raise QEWannierParseError(
            f".nnkp/.amn projection-count mismatch: .nnkp defines {len(projections)}, "
            f".amn contains {projection_data.number_of_wannier_functions}"
        )


def validate_wannier_dataset_compatibility(
    eigenvalues: QEBandEigenvalueData,
    overlaps: QEBlochOverlapData,
    projections: QEWannierProjectionData | None = None,
) -> None:
    """Ensure .eig/.mmn and optional .amn datasets have compatible dimensions."""
    if not isinstance(eigenvalues, QEBandEigenvalueData):
        raise QEWannierParseError("eigenvalues must be QEBandEigenvalueData")
    if not isinstance(overlaps, QEBlochOverlapData):
        raise QEWannierParseError("overlaps must be QEBlochOverlapData")
    if eigenvalues.number_of_bands != overlaps.number_of_bands:
        raise QEWannierParseError(
            f"EIG/MMN band-count mismatch: EIG has {eigenvalues.number_of_bands}, "
            f"MMN has {overlaps.number_of_bands}"
        )
    if eigenvalues.number_of_kpoints != overlaps.number_of_kpoints:
        raise QEWannierParseError(
            f"EIG/MMN k-point-count mismatch: EIG has {eigenvalues.number_of_kpoints}, "
            f"MMN has {overlaps.number_of_kpoints}"
        )
    if projections is not None:
        if not isinstance(projections, QEWannierProjectionData):
            raise QEWannierParseError("projections must be QEWannierProjectionData or None")
        if projections.number_of_bands != eigenvalues.number_of_bands:
            raise QEWannierParseError(
                f"AMN/EIG band-count mismatch: AMN has {projections.number_of_bands}, "
                f"EIG has {eigenvalues.number_of_bands}"
            )
        if projections.number_of_kpoints != eigenvalues.number_of_kpoints:
            raise QEWannierParseError(
                f"AMN/EIG k-point-count mismatch: AMN has {projections.number_of_kpoints}, "
                f"EIG has {eigenvalues.number_of_kpoints}"
            )
        if projections.number_of_wannier_functions > projections.number_of_bands:
            raise QEWannierParseError(
                "AMN Wannier-function count cannot exceed its band count"
            )


def analyze_degenerate_band_path_from_data(
    eigenvalues: QEBandEigenvalueData,
    overlaps: QEBlochOverlapData,
    path_neighbor_links: Sequence[QEKPointNeighbor],
    *,
    tolerance_ev: float,
) -> QEDegenerateBandPathAnalysis:
    """Run degeneracy-aware path analysis directly from parsed .eig/.mmn data.

    The helper validates dataset dimensions, selects exact MMN edge blocks by
    (source, target, reciprocal G), derives the matching EIG rows from those
    ordered path indices, and delegates to analyze_degenerate_band_path().
    """
    validate_wannier_dataset_compatibility(eigenvalues, overlaps)
    selected_blocks = extract_path_overlap_blocks(overlaps, path_neighbor_links)
    first = path_neighbor_links[0]
    path_indices = (first.source_kpoint_index,) + tuple(
        link.neighbor_kpoint_index for link in path_neighbor_links
    )
    path_energies = eigenvalues.path_energies(path_indices)
    return analyze_degenerate_band_path(
        selected_blocks, path_energies, tolerance_ev=tolerance_ev,
    )


def parse_wannier_mmn(text: str) -> QEBlochOverlapData:
    """Parse a Wannier90 .mmn file produced by QE pw2wannier90.x.

    The format stores one header block per (k-point, neighbor) pair, followed
    by num_bands squared real/imaginary pairs. The first matrix index varies
    fastest in the file, so values are read with m as the inner loop.
    """
    if not isinstance(text, str):
        raise TypeError("MMN input must be text")
    lines = text.splitlines()
    if len(lines) < 2:
        raise QEWannierParseError("MMN file is missing its comment or dimensions line")
    comment = lines[0].strip()
    dimensions = lines[1].split()
    if len(dimensions) != 3:
        raise QEWannierParseError("MMN dimensions line must contain three integers")
    try:
        number_of_bands, number_of_kpoints, neighbors_per_kpoint = (
            int(value) for value in dimensions
        )
    except ValueError as exc:
        raise QEWannierParseError("MMN dimensions must be integers") from exc
    if min(number_of_bands, number_of_kpoints, neighbors_per_kpoint) < 1:
        raise QEWannierParseError("MMN dimensions must all be positive")

    cursor = 2

    def next_fields(expected: int, description: str) -> list[str]:
        nonlocal cursor
        while cursor < len(lines) and not lines[cursor].strip():
            cursor += 1
        if cursor >= len(lines):
            raise QEWannierParseError(f"MMN ended before {description}")
        fields = lines[cursor].split()
        cursor += 1
        if len(fields) != expected:
            raise QEWannierParseError(
                f"{description} must contain {expected} fields"
            )
        return fields

    blocks: list[QEBlochOverlapBlock] = []
    for kpoint_index in range(number_of_kpoints):
        for neighbor_ordinal in range(neighbors_per_kpoint):
            header = next_fields(5, "overlap block header")
            try:
                source_k, target_k, gx, gy, gz = (int(value) for value in header)
            except ValueError as exc:
                raise QEWannierParseError("MMN overlap block header must contain integers") from exc
            if not 1 <= source_k <= number_of_kpoints:
                raise QEWannierParseError("MMN source k-point index is out of range")
            if not 1 <= target_k <= number_of_kpoints:
                raise QEWannierParseError("MMN neighbor k-point index is out of range")
            if source_k - 1 != kpoint_index:
                raise QEWannierParseError(
                    "MMN overlap blocks are not grouped by source k-point in declared order"
                )

            matrix = [[0j] * number_of_bands for _ in range(number_of_bands)]
            for n in range(number_of_bands):
                for m in range(number_of_bands):
                    values = next_fields(2, "overlap matrix element")
                    try:
                        real, imaginary = (_float_token(value) for value in values)
                    except ValueError as exc:
                        raise QEWannierParseError(
                            "MMN matrix elements must be real/imaginary numeric pairs"
                        ) from exc
                    if not isfinite(real) or not isfinite(imaginary):
                        raise QEWannierParseError("MMN matrix elements must be finite")
                    matrix[m][n] = complex(real, imaginary)

            blocks.append(QEBlochOverlapBlock(
                kpoint_index=source_k - 1,
                neighbor_kpoint_index=target_k - 1,
                reciprocal_shift=(gx, gy, gz),
                neighbor_ordinal=neighbor_ordinal,
                matrix=tuple(tuple(row) for row in matrix),
            ))

    while cursor < len(lines) and not lines[cursor].strip():
        cursor += 1
    if cursor != len(lines):
        raise QEWannierParseError("MMN contains unexpected trailing data")

    try:
        return QEBlochOverlapData(
            number_of_bands=number_of_bands,
            number_of_kpoints=number_of_kpoints,
            neighbors_per_kpoint=neighbors_per_kpoint,
            blocks=tuple(blocks),
            comment=comment,
        )
    except ValueError as exc:
        raise QEWannierParseError(str(exc)) from exc


def read_wannier_mmn(path: str | Path) -> QEBlochOverlapData:
    """Read and parse a Wannier90 .mmn file."""
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError as exc:
        raise QEWannierParseError(f"Could not read MMN file {path}: {exc}") from exc
    return parse_wannier_mmn(text)


class QEXMLParseError(ValueError):
    """Raised when QE data-file-schema.xml lacks valid lattice/k-point data."""


@dataclass(frozen=True, slots=True)
class QESavedKPointData:
    """Ordered k-point and cell data extracted from a QE save XML file.

    Raw k-points retain QE's Cartesian 2*pi/alat coordinates. Crystal
    coordinates are derived using the cell and alat from the same XML file.
    Direct lattice vectors are Cartesian rows in Bohr.
    """

    number_of_kpoints: int
    alat_bohr: float
    direct_lattice_vectors_bohr: tuple[tuple[float, float, float], ...]
    raw_kpoints_2pi_over_alat: tuple[tuple[float, float, float], ...]
    crystal_kpoints: tuple[tuple[float, float, float], ...]
    kpoint_weights: tuple[float | None, ...]

    def __post_init__(self) -> None:
        if (
            isinstance(self.number_of_kpoints, bool)
            or not isinstance(self.number_of_kpoints, int)
            or self.number_of_kpoints < 1
        ):
            raise ValueError("number_of_kpoints must be a positive integer")
        if (
            isinstance(self.alat_bohr, bool)
            or not isinstance(self.alat_bohr, (int, float))
            or not isfinite(float(self.alat_bohr))
            or self.alat_bohr <= 0.0
        ):
            raise ValueError("alat_bohr must be a finite positive number")
        lattice = tuple(tuple(float(v) for v in row) for row in self.direct_lattice_vectors_bohr)
        raw = tuple(tuple(float(v) for v in point) for point in self.raw_kpoints_2pi_over_alat)
        crystal = tuple(tuple(float(v) for v in point) for point in self.crystal_kpoints)
        weights = tuple(self.kpoint_weights)
        if len(lattice) != 3 or any(len(row) != 3 for row in lattice):
            raise ValueError("direct lattice must contain three Cartesian 3-vectors")
        if len(raw) != self.number_of_kpoints or len(crystal) != self.number_of_kpoints:
            raise ValueError("k-point coordinate counts must match number_of_kpoints")
        if len(weights) != self.number_of_kpoints:
            raise ValueError("k-point weight count must match number_of_kpoints")
        if any(not isfinite(v) for row in lattice for v in row):
            raise ValueError("direct lattice values must be finite")
        if any(not isfinite(v) for point in raw + crystal for v in point):
            raise ValueError("k-point coordinates must be finite")
        if any(weight is not None and (
            isinstance(weight, bool) or not isinstance(weight, (int, float))
            or not isfinite(float(weight))
        ) for weight in weights):
            raise ValueError("k-point weights must be finite numbers or None")
        object.__setattr__(self, "direct_lattice_vectors_bohr", lattice)
        object.__setattr__(self, "raw_kpoints_2pi_over_alat", raw)
        object.__setattr__(self, "crystal_kpoints", crystal)
        object.__setattr__(self, "kpoint_weights", weights)


def _xml_local_name(element: ET.Element) -> str:
    return element.tag.rsplit("}", 1)[-1]


def _xml_children(parent: ET.Element, name: str) -> list[ET.Element]:
    return [child for child in parent if _xml_local_name(child) == name]


def _xml_one_child(parent: ET.Element, name: str, description: str) -> ET.Element:
    matches = _xml_children(parent, name)
    if len(matches) != 1:
        raise QEXMLParseError(
            f"QE XML must contain exactly one {description}; found {len(matches)}"
        )
    return matches[0]


def _xml_float_values(element: ET.Element, count: int, description: str) -> tuple[float, ...]:
    tokens = (element.text or "").split()
    if len(tokens) != count:
        raise QEXMLParseError(
            f"QE XML {description} must contain exactly {count} numeric values"
        )
    try:
        values = tuple(_float_token(token) for token in tokens)
    except ValueError as exc:
        raise QEXMLParseError(f"QE XML {description} contains a non-numeric value") from exc
    if any(not isfinite(value) for value in values):
        raise QEXMLParseError(f"QE XML {description} values must be finite")
    return values


def parse_qe_data_file_schema(text: str) -> QESavedKPointData:
    """Parse ordered k-points and cell vectors from QE data-file-schema.xml.

    The current QE writer stores atomic_structure/@alat and cell/a1..a3 in
    Bohr, while band_structure/ks_energies/k_point contains Cartesian
    coordinates in units of 2*pi/alat. The returned crystal coordinates are
    converted using the lattice and alat extracted from this same document.
    XML namespaces are ignored by matching local tag names.
    """
    if not isinstance(text, str):
        raise TypeError("QE XML input must be text")
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        raise QEXMLParseError(f"QE XML is not well-formed: {exc}") from exc

    output_nodes = [
        element for element in root.iter() if _xml_local_name(element) == "output"
    ]
    if len(output_nodes) != 1:
        raise QEXMLParseError(
            f"QE XML must contain exactly one output element; found {len(output_nodes)}"
        )
    output = output_nodes[0]
    atomic_structure = _xml_one_child(output, "atomic_structure", "output/atomic_structure")
    band_structure = _xml_one_child(output, "band_structure", "output/band_structure")

    alat_token = atomic_structure.get("alat")
    if alat_token is None:
        raise QEXMLParseError("QE XML atomic_structure is missing its alat attribute")
    try:
        alat_bohr = _float_token(alat_token)
    except ValueError as exc:
        raise QEXMLParseError("QE XML alat attribute must be numeric") from exc
    if not isfinite(alat_bohr) or alat_bohr <= 0.0:
        raise QEXMLParseError("QE XML alat attribute must be finite and positive")

    cell = _xml_one_child(atomic_structure, "cell", "atomic_structure/cell")
    lattice = tuple(
        _xml_float_values(
            _xml_one_child(cell, name, f"cell/{name}"), 3, f"cell/{name}"
        )
        for name in ("a1", "a2", "a3")
    )

    nks_element = _xml_one_child(band_structure, "nks", "band_structure/nks")
    nks_text = (nks_element.text or "").strip()
    try:
        number_of_kpoints = int(nks_text)
    except ValueError as exc:
        raise QEXMLParseError("QE XML band_structure/nks must be an integer") from exc
    if number_of_kpoints < 1:
        raise QEXMLParseError("QE XML band_structure/nks must be positive")

    ks_records = _xml_children(band_structure, "ks_energies")
    if len(ks_records) != number_of_kpoints:
        raise QEXMLParseError(
            f"QE XML declares {number_of_kpoints} k-points but contains "
            f"{len(ks_records)} ks_energies records"
        )

    raw_kpoints = []
    weights = []
    for index, record in enumerate(ks_records):
        kpoint = _xml_one_child(record, "k_point", f"ks_energies[{index}]/k_point")
        raw_kpoints.append(
            _xml_float_values(kpoint, 3, f"ks_energies[{index}]/k_point")
        )
        weight_token = kpoint.get("weight")
        if weight_token is None:
            weights.append(None)
        else:
            try:
                weight = _float_token(weight_token)
            except ValueError as exc:
                raise QEXMLParseError(
                    f"QE XML k-point {index} weight must be numeric"
                ) from exc
            if not isfinite(weight):
                raise QEXMLParseError(f"QE XML k-point {index} weight must be finite")
            weights.append(weight)

    try:
        crystal_kpoints = qe_kpoints_2pi_over_alat_to_crystal(
            raw_kpoints, lattice, alat_bohr=alat_bohr
        )
        return QESavedKPointData(
            number_of_kpoints=number_of_kpoints,
            alat_bohr=alat_bohr,
            direct_lattice_vectors_bohr=lattice,
            raw_kpoints_2pi_over_alat=tuple(raw_kpoints),
            crystal_kpoints=crystal_kpoints,
            kpoint_weights=tuple(weights),
        )
    except (QEWannierMeshError, ValueError) as exc:
        raise QEXMLParseError(f"QE XML lattice/k-point data is invalid: {exc}") from exc



def map_qe_saved_kpoints_to_regular_mesh(
    saved_kpoints: QESavedKPointData,
    path_kpoints: Sequence[Sequence[float]],
    *,
    tolerance: float = 1e-8,
) -> tuple[int, ...]:
    """Map path points using crystal coordinates parsed from QE XML.

    Returned indices refer to the exact order stored in the QE XML file.
    No sorting or reindexing is performed.
    """
    if not isinstance(saved_kpoints, QESavedKPointData):
        raise TypeError("saved_kpoints must be QESavedKPointData from the QE XML parser")
    return map_path_kpoints_to_regular_mesh(
        saved_kpoints.crystal_kpoints, path_kpoints, tolerance=tolerance
    )


def validate_wannier_kpoint_order(
    saved_kpoints: QESavedKPointData,
    wannier_kpoints: Sequence[Sequence[float]],
    *,
    tolerance: float = 1e-8,
) -> None:
    """Verify Wannier input k-points against the ordered QE XML list.

    Both coordinate lists must use fractional crystal reciprocal coordinates.
    The QE list is authoritative: points are compared at the same ordinal and
    are never sorted or silently reindexed. Coordinates differing by an
    integer reciprocal-lattice vector are considered equivalent.
    """
    if not isinstance(saved_kpoints, QESavedKPointData):
        raise TypeError("saved_kpoints must be QESavedKPointData from the QE XML parser")
    if isinstance(wannier_kpoints, (str, bytes)):
        raise QEWannierMeshError("wannier_kpoints must be a sequence of coordinates")
    try:
        supplied_count = len(wannier_kpoints)
    except TypeError as exc:
        raise QEWannierMeshError("wannier_kpoints must be a sequence of coordinates") from exc
    if supplied_count != saved_kpoints.number_of_kpoints:
        raise QEWannierMeshError(
            f"Wannier k-point count {supplied_count} does not match QE XML count "
            f"{saved_kpoints.number_of_kpoints}; regenerate the Wannier list from "
            "the same QE saved k-point sequence"
        )
    if isinstance(tolerance, bool) or not isinstance(tolerance, (int, float)):
        raise QEWannierMeshError("tolerance must be a finite positive number below 0.5")
    tolerance = float(tolerance)
    if not isfinite(tolerance) or not 0.0 < tolerance < 0.5:
        raise QEWannierMeshError("tolerance must be a finite positive number below 0.5")

    for index, (qe_point, input_point) in enumerate(
        zip(saved_kpoints.crystal_kpoints, wannier_kpoints)
    ):
        wannier_point = _fractional_kpoint(input_point, f"Wannier k-point {index}")
        differences = tuple(
            _periodic_coordinate_distance(qe_coordinate, wannier_coordinate)
            for qe_coordinate, wannier_coordinate in zip(qe_point, wannier_point)
        )
        if any(distance > tolerance for distance in differences):
            raise QEWannierMeshError(
                f"Wannier k-point order mismatch at position {index + 1} "
                f"(QE XML index {index + 1}): expected {qe_point}, "
                f"got {wannier_point}; do not reorder automatically"
            )



def validate_wannier_win_kpoint_order(
    saved_kpoints: QESavedKPointData,
    win_text: str,
    *,
    tolerance: float = 1e-8,
) -> None:
    """Parse a .win kpoints block and validate it directly against QE XML order."""
    win_kpoints = parse_wannier_win_kpoints(win_text)
    validate_wannier_kpoint_order(
        saved_kpoints, win_kpoints, tolerance=tolerance
    )



def render_wannier_win_kpoints(saved_kpoints: QESavedKPointData) -> str:
    """Render the QE XML k-point sequence as an explicit Wannier90 .win block."""
    if not isinstance(saved_kpoints, QESavedKPointData):
        raise TypeError("saved_kpoints must be QESavedKPointData from the QE XML parser")
    lines = ["begin kpoints"]
    lines.extend(
        "  " + "  ".join(f"{coordinate:.16g}" for coordinate in point)
        for point in saved_kpoints.crystal_kpoints
    )
    lines.append("end kpoints")
    return "\n".join(lines) + "\n"


def read_qe_data_file_schema(path: str | Path) -> QESavedKPointData:
    """Read QE data-file-schema.xml and extract ordered reciprocal k-points."""
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError as exc:
        raise QEXMLParseError(f"Could not read QE XML file {path}: {exc}") from exc
    return parse_qe_data_file_schema(text)
