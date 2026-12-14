"""Adapter for GPAW PAW-corrected neighboring-k-point overlaps."""
from __future__ import annotations

from math import isfinite


def calculate_gpaw_neighbor_overlap_magnitudes(
    calculator, *, source_kpoint: int, target_kpoint: int,
    reciprocal_shift: tuple[int, int, int] = (0, 0, 0),
    spin: int = 0, band_count: int | None = None,
) -> tuple[tuple[float, ...], ...]:
    """Return absolute PAW-corrected overlaps for one directed k-point edge.

    Indices use GPAW IBZ ordering. GPAW reciprocal convention:
    G_c = k_target - k_source - reciprocal_shift.
    For a forward regular-mesh edge crossing the upper boundary,
    reciprocal_shift is -1 along that axis; otherwise it is zero.

    Delegates to GPAW get_wannier_integrals(), which adds PAW augmentation
    corrections to the pseudo-wavefunction integral. GPAW documents that
    correction as approximate when the phase varies inside an augmentation
    sphere. GPAW k-point parallelization must be disabled for this routine.
    """
    for name, value in (("source_kpoint", source_kpoint),
                        ("target_kpoint", target_kpoint), ("spin", spin)):
        if isinstance(value, bool) or not isinstance(value, int) or value < 0:
            raise ValueError(f"{name} must be a non-negative integer")
    if band_count is not None and (
        isinstance(band_count, bool) or not isinstance(band_count, int)
        or band_count < 1
    ):
        raise ValueError("band_count must be a positive integer or None")
    shift = tuple(reciprocal_shift)
    if len(shift) != 3 or any(
        isinstance(value, bool) or not isinstance(value, int) for value in shift
    ):
        raise ValueError("reciprocal_shift must contain three integers")

    get_kpoints = getattr(calculator, "get_ibz_k_points", None)
    # GPAW exposes IBZ coordinates on the calculator, but the PAW-corrected
    # integral routine belongs to its WaveFunctions (wfs) object.
    wavefunctions = getattr(calculator, "wfs", None)
    get_integrals = getattr(wavefunctions, "get_wannier_integrals", None)
    if not callable(get_integrals):
        # Keep the direct form for lightweight adapters and compatible GPAW APIs.
        get_integrals = getattr(calculator, "get_wannier_integrals", None)
    if not callable(get_kpoints) or not callable(get_integrals):
        raise TypeError("calculator must expose GPAW IBZ points and wavefunctions.get_wannier_integrals()")
    kpoints = tuple(tuple(float(x) for x in point) for point in get_kpoints())
    if any(len(point) != 3 or any(not isfinite(x) for x in point)
           for point in kpoints):
        raise ValueError("GPAW returned malformed IBZ k-point coordinates")
    if source_kpoint >= len(kpoints) or target_kpoint >= len(kpoints):
        raise IndexError("k-point index is outside GPAW IBZ list")
    g_c = tuple(kpoints[target_kpoint][axis] - kpoints[source_kpoint][axis] - shift[axis]
                for axis in range(3))
    if band_count is None:
        raw = get_integrals(spin, source_kpoint, target_kpoint, g_c)
    else:
        raw = get_integrals(spin, source_kpoint, target_kpoint, g_c, nbands=band_count)
    try:
        matrix = tuple(tuple(complex(value) for value in row) for row in raw)
    except (TypeError, ValueError) as error:
        raise ValueError("GPAW overlap result must be a rectangular matrix") from error
    size = len(matrix)
    if size == 0 or any(len(row) != size for row in matrix):
        raise ValueError("GPAW overlap result must be a non-empty square matrix")
    result = []
    for row in matrix:
        magnitudes = []
        for value in row:
            if not isfinite(value.real) or not isfinite(value.imag):
                raise ValueError("GPAW overlap matrix contains non-finite values")
            magnitude = abs(value)
            if magnitude > 1.0 + 1e-6:
                raise ValueError("GPAW overlap magnitude exceeds normalized-state bound")
            magnitudes.append(min(1.0, magnitude))
        result.append(tuple(magnitudes))
    return tuple(result)
