'''Finite-difference effective-mass tensors on explicit regular 3-D meshes.'''
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, sqrt

from molecular_lab.materials.kpoint_mesh import BandStructureMesh


_HBAR2_OVER_ME_EV_ANGSTROM2 = 7.619964231


@dataclass(frozen=True, slots=True)
class EffectiveMassResult:
    '''Principal and Cartesian effective masses; masses are in units of m_e.'''

    spin_channel: str
    band_index: int
    extremum: str
    kpoint_index: int
    energy_ev: float
    curvature_eigenvalues_ev_angstrom2: tuple[float, float, float]
    principal_masses_me: tuple[float, float, float]
    mass_tensor_me: tuple[tuple[float, float, float], ...]
    method: str = "periodic central finite differences on a regular 3-D mesh"
    notes: tuple[str, ...] = ()


def _inverse3(matrix):
    a, b, c = matrix
    determinant = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0])
    )
    if abs(determinant) < 1e-15:
        raise ValueError("reciprocal lattice matrix is singular")
    cofactors = (
        (b[1] * c[2] - b[2] * c[1], a[2] * c[1] - a[1] * c[2], a[1] * b[2] - a[2] * b[1]),
        (b[2] * c[0] - b[0] * c[2], a[0] * c[2] - a[2] * c[0], a[2] * b[0] - a[0] * b[2]),
        (b[0] * c[1] - b[1] * c[0], a[1] * c[0] - a[0] * c[1], a[0] * b[1] - a[1] * b[0]),
    )
    return tuple(tuple(value / determinant for value in row) for row in cofactors)


def _matmul(left, right):
    return tuple(
        tuple(sum(left[i][k] * right[k][j] for k in range(3)) for j in range(3))
        for i in range(3)
    )


def _transpose(matrix):
    return tuple(tuple(matrix[j][i] for j in range(3)) for i in range(3))


def _symmetric_eigen(matrix):
    '''Jacobi diagonalization for a real symmetric 3x3 matrix.'''
    a = [list(row) for row in matrix]
    vectors = [[1.0 if i == j else 0.0 for j in range(3)] for i in range(3)]
    for _ in range(64):
        p, q = max(((0, 1), (0, 2), (1, 2)), key=lambda pair: abs(a[pair[0]][pair[1]]))
        if abs(a[p][q]) < 1e-13:
            break
        tau = (a[q][q] - a[p][p]) / (2.0 * a[p][q])
        t = (1.0 if tau >= 0 else -1.0) / (abs(tau) + sqrt(1.0 + tau * tau))
        cosine = 1.0 / sqrt(1.0 + t * t)
        sine = t * cosine
        app, aqq, apq = a[p][p], a[q][q], a[p][q]
        a[p][p] = app - t * apq
        a[q][q] = aqq + t * apq
        a[p][q] = a[q][p] = 0.0
        for r in range(3):
            if r not in (p, q):
                arp, arq = a[r][p], a[r][q]
                a[r][p] = a[p][r] = cosine * arp - sine * arq
                a[r][q] = a[q][r] = sine * arp + cosine * arq
            vrp, vrq = vectors[r][p], vectors[r][q]
            vectors[r][p] = cosine * vrp - sine * vrq
            vectors[r][q] = sine * vrp + cosine * vrq
    return tuple(a[i][i] for i in range(3)), tuple(tuple(row) for row in vectors)


def calculate_effective_mass(
    mesh: BandStructureMesh,
    *,
    spin_channel: str,
    band_index: int,
    mesh_index: tuple[int, int, int],
    extremum: str = "minimum",
    extremum_tolerance_ev: float = 1e-8,
    curvature_tolerance_ev_angstrom2: float = 1e-8,
) -> EffectiveMassResult:
    '''Calculate a local effective-mass tensor at a sampled band extremum.

    The Hessian is obtained by periodic central differences in fractional
    reciprocal coordinates and transformed to Cartesian k (Å⁻¹) using the
    explicit reciprocal basis. This is a local mesh estimate, not a fitted
    interpolant; mesh-convergence and real-solver checks remain necessary.
    '''
    if not isinstance(mesh, BandStructureMesh):
        raise TypeError("mesh must be BandStructureMesh")
    if extremum not in {"minimum", "maximum"}:
        raise ValueError("extremum must be 'minimum' or 'maximum'")
    for name, value in (
        ("extremum_tolerance_ev", extremum_tolerance_ev),
        ("curvature_tolerance_ev_angstrom2", curvature_tolerance_ev_angstrom2),
    ):
        if (isinstance(value, bool) or not isinstance(value, (int, float))
                or not isfinite(value) or value < 0):
            raise ValueError(f"{name} must be finite and non-negative")
    if isinstance(band_index, bool) or not isinstance(band_index, int) or band_index < 1:
        raise ValueError("band_index is one-based and must be a positive integer")
    if len(mesh_index) != 3:
        raise ValueError("mesh_index must contain three zero-based indices")
    i, j, k = mesh_index
    center_flat = mesh.flat_index(i, j, k)
    if any(size < 3 for size in mesh.grid_shape):
        raise ValueError("effective mass requires at least three samples along every mesh axis")
    channel = next((item for item in mesh.channels if item.spin_channel == spin_channel), None)
    if channel is None:
        raise ValueError(f"spin channel {spin_channel!r} is not present")
    if band_index > channel.band_count:
        raise ValueError("band_index exceeds the channel band count")

    energies = channel.energies_ev[band_index - 1]
    center = energies[center_flat]
    shape = mesh.grid_shape

    def energy_at(offsets):
        indices = tuple((index + offset) % size
                        for index, offset, size in zip(mesh_index, offsets, shape))
        flat = mesh.flat_index(*indices)
        return energies[flat]

    neighbors = [
        energy_at((di, dj, dk))
        for di in (-1, 0, 1)
        for dj in (-1, 0, 1)
        for dk in (-1, 0, 1)
        if (di, dj, dk) != (0, 0, 0)
    ]
    if extremum == "minimum":
        is_extremum = all(center <= value + extremum_tolerance_ev for value in neighbors)
        sign = 1.0
    else:
        is_extremum = all(center >= value - extremum_tolerance_ev for value in neighbors)
        sign = -1.0
    if not is_extremum:
        raise ValueError(f"selected point is not a sampled local {extremum}")

    steps = tuple(1.0 / size for size in shape)
    hessian_fractional = [[0.0] * 3 for _ in range(3)]
    for axis in range(3):
        plus = [0, 0, 0]
        minus = [0, 0, 0]
        plus[axis], minus[axis] = 1, -1
        hessian_fractional[axis][axis] = (
            energy_at(plus) - 2.0 * center + energy_at(minus)
        ) / (steps[axis] ** 2)
    for first in range(3):
        for second in range(first + 1, 3):
            values = []
            for first_sign, second_sign in ((1, 1), (1, -1), (-1, 1), (-1, -1)):
                offsets = [0, 0, 0]
                offsets[first] = first_sign
                offsets[second] = second_sign
                values.append(energy_at(offsets))
            mixed = (values[0] - values[1] - values[2] + values[3]) / (
                4.0 * steps[first] * steps[second]
            )
            hessian_fractional[first][second] = mixed
            hessian_fractional[second][first] = mixed

    hessian_fractional = tuple(
        tuple(sign * value for value in row) for row in hessian_fractional
    )
    reciprocal = mesh.reciprocal_lattice_vectors_inv_angstrom
    inverse_reciprocal = _inverse3(reciprocal)
    hessian_cartesian = _matmul(
        _matmul(inverse_reciprocal, hessian_fractional),
        _transpose(inverse_reciprocal),
    )
    curvatures, eigenvectors = _symmetric_eigen(hessian_cartesian)
    if any(value <= curvature_tolerance_ev_angstrom2 for value in curvatures):
        raise ValueError("local curvature is non-positive or unresolved; no finite positive mass tensor")

    masses = tuple(_HBAR2_OVER_ME_EV_ANGSTROM2 / value for value in curvatures)
    mass_tensor = tuple(
        tuple(sum(eigenvectors[row][axis] * masses[axis] * eigenvectors[column][axis]
                  for axis in range(3)) for column in range(3))
        for row in range(3)
    )
    return EffectiveMassResult(
        spin_channel=spin_channel,
        band_index=band_index,
        extremum=extremum,
        kpoint_index=center_flat,
        energy_ev=center,
        curvature_eigenvalues_ev_angstrom2=tuple(curvatures),
        principal_masses_me=masses,
        mass_tensor_me=mass_tensor,
        notes=(
            "Periodic central finite differences; no interpolation or smoothing is applied.",
            "The estimate is local to the selected sampled extremum and must be checked for mesh convergence.",
            "Maximum-energy extrema use the hole-curvature sign convention and return positive hole masses.",
        ),
    )
