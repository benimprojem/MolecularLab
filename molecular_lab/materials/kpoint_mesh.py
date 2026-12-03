'''Explicit regular reciprocal-space mesh contract for periodic band data.

A high-symmetry path is not a 3-D sampling mesh. This record keeps those
sampling modes distinct and fixes the mesh flattening/coordinate conventions.
'''
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite

from molecular_lab.materials.electronic_structure import BandChannelData


@dataclass(frozen=True, slots=True)
class BandStructureMesh:
    '''Band energies on a full regular 3-D reciprocal mesh.

    grid_shape is (n1, n2, n3). Points are generated in fractional
    reciprocal coordinates as ((i+s1)/n1, (j+s2)/n2, (k+s3)/n3), wrapped
    modulo one. The flattened point index is ((i*n2)+j)*n3+k (k varies
    fastest). reciprocal_lattice_vectors_inv_angstrom stores Cartesian
    reciprocal basis vectors as rows, without an implicit 2*pi factor:
    callers must supply physical vectors in inverse Angstrom.

    Weights are preserved as supplied (not silently normalized). This
    contract describes a full periodic mesh, not a high-symmetry path.
    '''

    grid_shape: tuple[int, int, int]
    channels: tuple[BandChannelData, ...]
    reciprocal_lattice_vectors_inv_angstrom: tuple[
        tuple[float, float, float], tuple[float, float, float], tuple[float, float, float]
    ]
    weights: tuple[float, ...]
    shift: tuple[float, float, float] = (0.0, 0.0, 0.0)
    periodic_axes: tuple[bool, bool, bool] = (True, True, True)
    method: str = ""
    backend: str = ""
    backend_version: str = ""
    notes: tuple[str, ...] = ()

    def __post_init__(self) -> None:
        shape = tuple(self.grid_shape)
        if len(shape) != 3 or any(
            isinstance(value, bool) or not isinstance(value, int) or value < 1
            for value in shape
        ):
            raise ValueError("grid_shape must contain three positive integers")
        count = shape[0] * shape[1] * shape[2]
        channels = tuple(self.channels)
        if not channels:
            raise ValueError("mesh requires at least one band channel")
        if len({channel.spin_channel for channel in channels}) != len(channels):
            raise ValueError("mesh spin channel names must be unique")
        if any(channel.kpoint_count != count for channel in channels):
            raise ValueError("each band channel must contain exactly grid_shape product k-points")

        reciprocal = tuple(tuple(float(value) for value in row)
                           for row in self.reciprocal_lattice_vectors_inv_angstrom)
        if len(reciprocal) != 3 or any(len(row) != 3 for row in reciprocal):
            raise ValueError("reciprocal lattice must contain three Cartesian 3-vectors")
        if any(not isfinite(value) for row in reciprocal for value in row):
            raise ValueError("reciprocal lattice values must be finite")
        determinant = (
            reciprocal[0][0] * (reciprocal[1][1] * reciprocal[2][2] - reciprocal[1][2] * reciprocal[2][1])
            - reciprocal[0][1] * (reciprocal[1][0] * reciprocal[2][2] - reciprocal[1][2] * reciprocal[2][0])
            + reciprocal[0][2] * (reciprocal[1][0] * reciprocal[2][1] - reciprocal[1][1] * reciprocal[2][0])
        )
        if abs(determinant) <= 1e-12:
            raise ValueError("reciprocal lattice vectors must be linearly independent")

        if any(isinstance(value, bool) for value in self.weights):
            raise ValueError("mesh weights must be numeric values, not booleans")
        weights = tuple(float(value) for value in self.weights)
        if len(weights) != count:
            raise ValueError("weights length must equal grid_shape product")
        if any(not isfinite(value) or value <= 0.0 for value in weights):
            raise ValueError("mesh weights must be finite and positive")

        if any(isinstance(value, bool) for value in self.shift):
            raise ValueError("shift coordinates must be numeric values, not booleans")
        shift = tuple(float(value) for value in self.shift)
        if len(shift) != 3 or any(not isfinite(value) or not 0.0 <= value < 1.0 for value in shift):
            raise ValueError("shift must contain three finite values in [0, 1)")
        periodic = tuple(self.periodic_axes)
        if len(periodic) != 3 or any(not isinstance(value, bool) for value in periodic):
            raise ValueError("periodic_axes must contain three booleans")
        if not all(periodic):
            raise ValueError("a 3-D reciprocal mesh currently requires all three axes periodic")

        object.__setattr__(self, "grid_shape", shape)
        object.__setattr__(self, "channels", channels)
        object.__setattr__(self, "reciprocal_lattice_vectors_inv_angstrom", reciprocal)
        object.__setattr__(self, "weights", weights)
        object.__setattr__(self, "shift", shift)
        object.__setattr__(self, "periodic_axes", periodic)
        object.__setattr__(self, "notes", tuple(self.notes))

    @property
    def number_of_kpoints(self) -> int:
        return len(self.weights)

    def flat_index(self, i: int, j: int, k: int) -> int:
        '''Return the documented flattened index; indices are zero-based.'''
        indices = (i, j, k)
        if any(isinstance(value, bool) or not isinstance(value, int)
               for value in indices):
            raise TypeError("mesh indices must be integers")
        if not (0 <= i < self.grid_shape[0]
                and 0 <= j < self.grid_shape[1]
                and 0 <= k < self.grid_shape[2]):
            raise IndexError("mesh index is outside grid_shape")
        return (i * self.grid_shape[1] + j) * self.grid_shape[2] + k

    def fractional_kpoint(self, i: int, j: int, k: int) -> tuple[float, float, float]:
        '''Return one mesh coordinate in fractional reciprocal coordinates.'''
        self.flat_index(i, j, k)
        return tuple(
            ((index + offset) / size) % 1.0
            for index, offset, size in zip((i, j, k), self.shift, self.grid_shape)
        )



def interpolate_band_energy(
    mesh: BandStructureMesh,
    fractional_kpoint: tuple[float, float, float],
    *,
    spin_channel: str,
    band_index: int,
) -> float:
    '''Evaluate one band using periodic trilinear interpolation.

    The query is wrapped into the first reciprocal cell. Interpolation uses
    the eight surrounding mesh vertices and the same shift/flattening
    convention as BandStructureMesh. This is a continuous piecewise-trilinear
    estimate, not a plane-wave or Wannier interpolation.
    '''
    if not isinstance(mesh, BandStructureMesh):
        raise TypeError("mesh must be BandStructureMesh")
    if any(isinstance(value, bool) for value in fractional_kpoint):
        raise ValueError("fractional_kpoint coordinates must be numeric, not booleans")
    point = tuple(float(value) for value in fractional_kpoint)
    if len(point) != 3 or any(not isfinite(value) for value in point):
        raise ValueError("fractional_kpoint must contain three finite coordinates")
    channel = next((item for item in mesh.channels if item.spin_channel == spin_channel), None)
    if channel is None:
        raise ValueError(f"spin channel {spin_channel!r} is not present")
    if isinstance(band_index, bool) or not isinstance(band_index, int) or not 1 <= band_index <= channel.band_count:
        raise ValueError("band_index must identify an existing one-based band")

    axis_data = []
    for coordinate, shift, size in zip(point, mesh.shift, mesh.grid_shape):
        position = (coordinate % 1.0) * size - shift
        lower = int(position // 1)
        fraction = position - lower
        axis_data.append((lower % size, (lower + 1) % size, fraction))

    energies = channel.energies_ev[band_index - 1]
    result = 0.0
    for mask in range(8):
        indices = []
        weight = 1.0
        for axis in range(3):
            lower, upper, fraction = axis_data[axis]
            if mask & (1 << axis):
                indices.append(upper)
                weight *= fraction
            else:
                indices.append(lower)
                weight *= 1.0 - fraction
        result += weight * energies[mesh.flat_index(*indices)]
    return result
