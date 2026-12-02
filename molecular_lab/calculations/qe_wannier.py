"""Parsers for QE/Wannier90 Bloch-state overlap files."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from pathlib import Path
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
