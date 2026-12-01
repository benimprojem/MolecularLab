"""Parsers for QE/Wannier90 Bloch-state overlap files."""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite
from pathlib import Path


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
